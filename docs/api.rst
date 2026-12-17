API Reference
=============

This section documents the complete API for the ``lineage`` library.

Core Classes
------------

Lineage
~~~~~~~

The main class for analyzing genetic relationships and shared DNA.

.. automodule:: lineage
   :members:
   :undoc-members:
   :show-inheritance:

Individual
~~~~~~~~~~

Represents an individual with genetic data for analysis.

.. automodule:: lineage.individual
   :members:
   :undoc-members:
   :show-inheritance:

Data Generation
---------------

lineage.generator
~~~~~~~~~~~~~~~~~

Utilities for generating synthetic genetic data for related individuals.

.. automodule:: lineage.generator
   :members:
   :undoc-members:
   :show-inheritance:

Data Resources
--------------

lineage.resources
~~~~~~~~~~~~~~~~~

By default, ``Resources()`` stores downloads in the directory returned by
``pooch.os_cache("lineage")``. Use ``Resources(cache_dir=...)`` to choose a
different directory. The provider checks the SHA-256 digest of each genetic
map and the hg19 cytoband table.

UCSC updates its hg19 gene tables at the same URLs. The provider checks
the table formats and transcript IDs without requiring a fixed checksum.
It reuses cached files offline. To reproduce an analysis, keep
``knownGene_hg19.txt.gz`` and ``kgXref_hg19.txt.gz`` together.

For the latest annotations, or if the cached tables are incompatible,
load both tables with a new provider and an empty cache directory.
Different downloads may give different gene annotations.

.. automodule:: lineage.resources
   :members:
   :undoc-members:
   :show-inheritance:

Visualization
-------------

lineage.visualization
~~~~~~~~~~~~~~~~~~~~~

Functions for visualizing shared DNA segments.

.. automodule:: lineage.visualization
   :members:
   :undoc-members:
   :show-inheritance:
