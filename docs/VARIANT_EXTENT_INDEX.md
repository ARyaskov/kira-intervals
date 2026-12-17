# Indexed regional access for structural variants

The native VCF.gz and BCF backend can use a KIRA extent directory alongside
the existing CSI or TBI index. Build the directory once, then reuse it for
regional queries.

```sh
kira-intervals fetch -i calls.vcf.gz --build-variant-index calls.kve
kira-intervals fetch -i calls.vcf.gz --variant-index calls.kve \
  --region chr1:10000-11000 --coordinates hts --project
```

The builder computes each record's complete interval, including REF, SVLEN,
legacy END and sample LEN. It stores minimum starts, maximum ends and BGZF
virtual offsets for blocks of records. A regional fetch reads candidate blocks
in file order and projects only records that overlap the requested intervals.
An interval that starts before the requested window remains discoverable.

The extent directory is local to an unchanged source file. On Unix it is bound
to the source device, inode, size, modification time and change time. On other
hosts it checks the compressed bytes. Its checksum detects accidental damage.
Use sidecars produced by the native build command. A missing, invalid, stale,
or over-budget sidecar falls back to normal fetch behavior. Native fetch
retains its full scan when the conventional index cannot safely establish
structural-variant overlap. Building the directory creates a new file and
refuses to overwrite an existing path.
