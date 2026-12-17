# Algorithms and references

| Technique | Basis and decision |
| --- | --- |
| Sweep joins | Sorted starts, an active set ordered by start, and a min-heap ordered by end. Reading and expiring B records costs logarithmic work per retained item. Enumerating a query costs an ordered range lookup plus visited hits. Memory is proportional to the peak active set, including records read ahead for an earlier long A interval. |
| Implicit trees | Heng Li's [bedtk](https://doi.org/10.1093/bioinformatics/btaa827) describes implicit interval trees in a contiguous layout. Here median nodes store maximum nonempty ends and prune by both endpoints. Construction sorts in O(n log n), with linear auxiliary storage. Query cost is proportional to examined nodes and can be linear. |
| Endpoint counts | Layer et al., [Binary Interval Search, 2013](https://doi.org/10.1093/bioinformatics/bts652). Per-contig independent start/end arrays permit two O(log n) partitions for ordinary nonempty counts. The count path intentionally avoids reporting matches. Filtering by strand, fraction or blocks requires record-level decisions. |
| AIList and NCList | Feng et al., [AIList, 2019](https://doi.org/10.1093/bioinformatics/btz407), describes end augmentation plus decomposition to reduce scans behind long intervals. Alekseyenko and Lee, [NCList, 2007](https://doi.org/10.1093/bioinformatics/btl647), exploits nesting in sublists and reports O(log n + k) query work under its model. Both are candidates for comparison on heavily nested and skewed datasets. |
| Cache-oblivious trees | [COITrees](https://github.com/dcjones/coitrees) reorders tree nodes to improve locality. The current implementation uses median augmentation over sorted arrays. Retaining another layout requires equivalent-workload performance data. |
| Learned and endpoint layouts | [PGM-index](https://doi.org/10.14778/3389133.3389135) addresses ordered-key position search with error bounds. It cannot determine arbitrary overlaps without end information. Eytzinger and learned layouts remain potential replacements for individual ordered endpoint searches. |
| Nearest neighbors | End-ordered predecessor and start-ordered successor search both sides once overlaps are ruled out. Signed direction and distance bounds select eligible cursors. Strand partitions preserve source ordinals. Enumeration stops after the requested number of ranks, retaining ties. |
| Coverage | Sparse signed events and a prefix sum yield run-length segments, with O(n log n) event sorting and no whole-genome array. Adjacent equal-depth runs are coalesced. |
| External sorting | Stable in-memory runs plus bounded-fan-in multiway merge. Peak open run files are bounded by merge fan-in. The implementation uses comparison sorting. Radix sorting, parallel run production and asynchronous I/O are unmeasured candidates. |

The reference implementation for the CLI is [BEDTools](https://doi.org/10.1093/bioinformatics/btq033),
pinned to v2.31.1. Other relevant implementations include
[BEDOPS](https://doi.org/10.1093/bioinformatics/bts277),
[granges](https://github.com/vsbuffalo/granges),
[bedrs](https://github.com/noamteyssier/bedrs),
[gtars](https://github.com/databio/gtars),
[Bioframe (2024)](https://doi.org/10.1093/bioinformatics/btae088) and
[PyRanges v1 (2025 preprint)](https://doi.org/10.64898/2025.12.11.693639).
[The 2025 gtars preprint](https://arxiv.org/abs/2511.01555) discusses BITS and
AIList under tokenization workloads. Repository implementations and published
packages can have different licenses. The referenced algorithms are used as
design descriptions. The only linked KIRA implementations are identified in
[KIRA integration](KIRA_INTEGRATION.md).
