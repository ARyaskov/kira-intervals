# Migration from BEDTools

Start with equivalent BED arguments and test on representative data before
switching production pipelines.

```sh
kira-intervals intersect -a reads.bed -b genes.bed -wa -wb
kira-intervals merge -i regions.sorted.bed
kira-intervals subtract -a regions.bed -b blacklist.bed
kira-intervals closest -a variants.bed -b genes.bed -d
kira-intervals multicov -bed exons.bed -bams reads.bam
```

The final example needs an alignment-enabled build. That build also supports
`coverage -a exons.bed -b reads.bam` and `genomecov -ibam reads.bam -bg`.
Confirm feature-count and covered-base-count semantics for split reads.

Use `-sorted` for the streaming intersection engine, and `-g GENOME` for
custom contig order. Exact output ordering, formatting and covered flags
are described in [compatibility](COMPATIBILITY.md). See the executable
[reference inventory](../scripts/compatibility.py) for the exact differential
cases.
