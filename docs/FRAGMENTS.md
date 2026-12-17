# Fragment grouping

Use `--unit fragment` on alignment inputs to count the union of paired
primary alignments once per reference, read group, and QNAME. The first
mate determines strand when present. A filtered or missing mate leaves a
one-sided fragment, and repeated primary first or last mates in a group
are rejected. Unpaired alignments are individual units.

| `--fragment-order` | Input contract | Grouping state |
| --- | --- | --- |
| `arbitrary` (default) | Any order | All unresolved templates in memory |
| `queryname` | Use natural order for @HD SS:queryname:natural and bytewise order otherwise | Current sort group |
| `natural` | Numeric runs compared as numbers (samtools sort -n) | Current sort group |
| `lexicographical` | Compare QNAME by bytes (samtools sort -N) | Current QNAME group |
| `external` | Any order | Bounded sorted runs, merged from disk when needed |
| `coordinate` | Accepted records have nondecreasing starts within each contiguous reference | Bounded sorted runs, merged from disk when needed |

For bytewise queryname ordering use `samtools sort -N`. Natural ordering
(`samtools sort -n`) can order names such as r2 and r10 differently.
Natural ties such as r2 and r02 stay in one batch but retain distinct template keys.
Coordinate grouping accepts the reference order encountered in the input.
An accepted record on a previously closed reference is an error. Neither
coordinate nor external grouping imposes a distance limit on mates.

For external and coordinate grouping, `--tmp-dir` selects the temporary
directory. Disk space must accommodate sorted runs. The grouping workspace
and the caller's retained structures share the managed memory limit.
Indexed coverage retains the resulting features in its index, while multicov
updates its count matrix as each fragment arrives. Use indexed coverage
without `-sorted` for fragment units.
