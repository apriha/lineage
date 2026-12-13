"""Group relatives for autosomal reconstruction."""

from __future__ import annotations

from collections import Counter
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass
from graphlib import TopologicalSorter
from heapq import heappop, heappush
from types import MappingProxyType
from typing import Literal, NamedTuple, TypeAlias

from lineage.reconstruction._validation import _integer
from lineage.reconstruction.pedigree import Pedigree, _tested_names, _topological_order
from lineage.types import Sex

_Kind: TypeAlias = Literal[
    "person", "upper", "lower", "missing-mother", "missing-father"
]
NodeId: TypeAlias = tuple[_Kind, str]
_Parents: TypeAlias = tuple[NodeId | None, NodeId | None]
_Graph: TypeAlias = dict[NodeId, _Parents]
_Region: TypeAlias = Literal["autosome"]
_GraphKey: TypeAlias = tuple[tuple[str, str], ...]


class _RankedGroup(NamedTuple):
    negative_states: int
    component_order: int
    graph_key: _GraphKey
    component_id: str
    graph: _Graph


@dataclass(frozen=True, eq=False, slots=True)
class Unit:
    """A connected group of relatives analyzed together on the autosomes."""

    id: str
    component: str
    region: _Region
    people: tuple[NodeId, ...]
    parents: Mapping[NodeId, _Parents]
    original: Mapping[NodeId, str | None]
    sexes: Mapping[NodeId, Sex]
    founders: tuple[NodeId, ...]
    tested: tuple[str, ...]
    states: int


@dataclass(frozen=True, eq=False, slots=True)
class UnitPlan:
    """Units, their original components, and the cuts used to form them."""

    units: tuple[Unit, ...]
    components: Mapping[str, tuple[str, ...]]
    requested_cuts: tuple[str, ...]
    automatic_cuts: tuple[str, ...]
    no_tested_descendant: tuple[str, ...]


def _check_autosomal_region(region: object) -> None:
    if region != "autosome":
        raise ValueError(f"Unknown autosomal unit region {region!r}")


def count_states(
    parents: Mapping[NodeId, _Parents],
    sexes: Mapping[NodeId, Sex],
    *,
    region: _Region = "autosome",
) -> int:
    """Count distinct ways parental copies can pass through the unit."""
    _check_autosomal_region(region)
    return _autosomal_state_count(parents)


def _transmission_counts(parents: Mapping[NodeId, _Parents]) -> Counter[NodeId]:
    return Counter(
        parent for slots in parents.values() for parent in slots if parent is not None
    )


def _autosomal_state_count(parents: Mapping[NodeId, _Parents]) -> int:
    counts = _transmission_counts(parents)
    # Each transmitting founder's first child fixes the founder's copy labels.
    transmitting_founders = sum(parents[node] == (None, None) for node in counts)
    return 1 << (counts.total() - transmitting_founders)


def _node_key(node: NodeId) -> tuple[str, str]:
    return node[1], node[0]


def _graph_key(graph: _Graph) -> _GraphKey:
    return tuple(sorted(map(_node_key, graph)))


def _components(graph: _Graph) -> list[_Graph]:
    """Find groups connected by family links in either direction."""
    neighbors: dict[NodeId, list[NodeId]] = {node: [] for node in graph}
    for node, slots in graph.items():
        for parent in slots:
            if parent is not None:
                neighbors[node].append(parent)
                neighbors[parent].append(node)
    remaining = set(graph)
    components = []
    for first in sorted(graph, key=_node_key):
        if first not in remaining:
            continue
        pending = [first]
        remaining.remove(first)
        component = {}
        while pending:
            node = pending.pop()
            component[node] = graph[node]
            for neighbor in neighbors[node]:
                if neighbor in remaining:
                    pending.append(neighbor)
                    remaining.remove(neighbor)
        components.append(component)
    return components


def _tested_ancestry(
    pedigree: Pedigree, tested: set[str]
) -> tuple[_Graph, dict[NodeId, Sex], set[str]]:
    """Keep tested people and ancestors, adding a founder for each unlisted co-parent."""
    retained = set(tested)
    graph: _Graph = {}
    sexes: dict[NodeId, Sex] = {}
    for name in reversed(pedigree.order):
        if name not in retained:
            continue
        node: NodeId = ("person", name)
        person = pedigree[name]
        mother: NodeId | None = None
        father: NodeId | None = None
        if person.mother is not None:
            retained.add(person.mother)
            mother = ("person", person.mother)
        if person.father is not None:
            retained.add(person.father)
            father = ("person", person.father)
        if mother is None and father is not None:
            missing_mother: NodeId = ("missing-mother", name)
            graph[missing_mother] = (None, None)
            sexes[missing_mother] = Sex.FEMALE
            mother = missing_mother
        if father is None and mother is not None:
            missing_father: NodeId = ("missing-father", name)
            graph[missing_father] = (None, None)
            sexes[missing_father] = Sex.MALE
            father = missing_father
        graph[node] = (mother, father)
        sexes[node] = person.sex
    return graph, sexes, retained


class _IllegalCut(ValueError):
    """A requested person cannot separate this group's branches."""


def _split_at(graph: _Graph, name: str) -> list[_Graph]:
    """Split at one person and check that the family branches are separate."""
    node: NodeId = ("person", name)
    ancestor_side: NodeId = ("upper", name)
    descendant_side: NodeId = ("lower", name)
    parents = graph[node]
    if parents == (None, None):
        raise _IllegalCut(f"Cannot cut {name!r}: no incoming edge")
    if not any(node in slots for slots in graph.values()):
        raise _IllegalCut(
            f"Cannot cut {name!r}: no outgoing edge in the tested closure"
        )
    split_graph: _Graph = {ancestor_side: parents, descendant_side: (None, None)}
    for child, (mother, father) in graph.items():
        if child != node:
            split_graph[child] = (
                descendant_side if mother == node else mother,
                descendant_side if father == node else father,
            )
    pieces = _components(split_graph)
    if any(ancestor_side in piece and descendant_side in piece for piece in pieces):
        raise _IllegalCut(
            f"Cannot cut {name!r}: a path reconnects the split occurrences"
        )
    return pieces


def _parents_before_children(graph: _Graph) -> tuple[NodeId, ...]:
    """Place parents before children, sorting each ready group by name and kind."""
    sorter: TopologicalSorter[NodeId] = TopologicalSorter()
    for node, slots in graph.items():
        sorter.add(node, *(parent for parent in slots if parent is not None))
    return _topological_order(sorter, key=_node_key)


def _make_unit(
    number: int,
    component: str,
    graph: _Graph,
    sexes: Mapping[NodeId, Sex],
    tested: set[str],
    states: int,
) -> Unit:
    people = _parents_before_children(graph)
    original = {
        node: None if node[0] in ("missing-mother", "missing-father") else node[1]
        for node in people
    }
    return Unit(
        id=f"unit-{number}",
        component=component,
        region="autosome",
        people=people,
        parents=MappingProxyType({node: graph[node] for node in people}),
        original=MappingProxyType(original),
        sexes=MappingProxyType(
            {
                node: sexes[node]
                if original[node] is None
                else sexes[("person", node[1])]
                for node in people
            }
        ),
        founders=tuple(node for node in people if graph[node] == (None, None)),
        tested=tuple(sorted(tested.intersection(original.values()))),
        states=states,
    )


def _best_cut(
    graph: _Graph, tested: set[str], states: int
) -> tuple[str, list[tuple[_Graph, int]]] | None:
    """Find the tested cut that most reduces the largest state count."""
    best = None
    best_largest_states = states
    candidates = (
        name
        for kind, name in _transmission_counts(graph)
        if kind == "person" and name in tested
    )
    for name in sorted(candidates):
        try:
            pieces = _split_at(graph, name)
        except _IllegalCut:
            continue
        groups_with_counts = [
            (piece, _autosomal_state_count(piece)) for piece in pieces
        ]
        largest = max(count for _, count in groups_with_counts)
        if largest < best_largest_states:
            best = name, groups_with_counts
            best_largest_states = largest
    return best


def plan_units(
    pedigree: Pedigree,
    tested: Collection[str],
    *,
    max_states: int,
    cut_at: Sequence[str] = (),
    region: _Region = "autosome",
) -> UnitPlan:
    """Group tested people and their ancestors into autosomal solver units.

    Apply requested cuts in order, then split oversized units at tested people
    while a legal cut reduces the largest piece. Units may still exceed ``max_states``.

    Raises
    ------
    TypeError
        If `max_states` is not an integer or `tested` or `cut_at` has the wrong type.
    ValueError
        If the region or state limit is unsupported, a tested name is unknown or
        repeated, or a requested cut is invalid.
    """
    _check_autosomal_region(region)
    limit = _integer(max_states, "max_states", 1)
    tested_names = _tested_names(pedigree, tested)
    if isinstance(cut_at, str) or not isinstance(cut_at, Sequence):
        raise TypeError("cut_at must be a sequence of names; use (name,) for one cut")
    requested = tuple(cut_at)
    for name in requested:
        if not isinstance(name, str):
            raise TypeError(f"cut_at must contain str names, got {name!r}")

    graph, sexes, retained = _tested_ancestry(pedigree, tested_names)
    components: dict[str, tuple[str, ...]] = {}
    pieces: list[tuple[str, _Graph]] = []
    for number, piece in enumerate(_components(graph), 1):
        component = f"component-{number}"
        components[component] = tuple(
            sorted(name for kind, name in piece if kind == "person")
        )
        pieces.append((component, piece))
    component_order = {component: i for i, component in enumerate(components)}

    seen: set[str] = set()
    for name in requested:
        if name in seen:
            raise ValueError(f"Cannot cut {name!r}: duplicate requested cut")
        if name not in pedigree:
            raise ValueError(f"Cannot cut {name!r}: unknown person")
        if name not in tested_names:
            raise ValueError(f"Cannot cut {name!r}: person is untested")
        seen.add(name)
        node: NodeId = ("person", name)
        for i, (component, piece) in enumerate(pieces):
            if node in piece:
                pieces[i : i + 1] = [
                    (component, part) for part in _split_at(piece, name)
                ]
                break

    automatic = []
    over_limit: list[_RankedGroup] = []
    final_groups: list[_RankedGroup] = []

    def add_group(component: str, piece: _Graph, states: int) -> None:
        group = _RankedGroup(
            negative_states=-states,
            component_order=component_order[component],
            graph_key=_graph_key(piece),
            component_id=component,
            graph=piece,
        )
        if states > limit:
            heappush(over_limit, group)
        else:
            final_groups.append(group)

    for component, piece in pieces:
        add_group(component, piece, _autosomal_state_count(piece))
    while over_limit:
        group = heappop(over_limit)
        cut = _best_cut(group.graph, tested_names, -group.negative_states)
        if cut is None:
            final_groups.append(group)
        else:
            name, parts = cut
            automatic.append(name)
            for part, count in parts:
                add_group(group.component_id, part, count)
    final_groups.sort(key=lambda group: (group.component_order, group.graph_key))
    units = tuple(
        _make_unit(
            number,
            group.component_id,
            group.graph,
            sexes,
            tested_names,
            -group.negative_states,
        )
        for number, group in enumerate(final_groups, 1)
    )
    return UnitPlan(
        units=units,
        components=MappingProxyType(components),
        requested_cuts=requested,
        automatic_cuts=tuple(automatic),
        no_tested_descendant=tuple(sorted(set(pedigree.names) - retained)),
    )
