# Seeds and interval placement

`shuffle`, `random`, and `sample` use seed zero by default. Use
`--seed N` (or `-seed N`) for a specific unsigned 64-bit seed.
`--seed auto` selects a seed through the system-seeded Rust random
hasher. `--seed MASTER --replicate INDEX` derives a reproducible seed
from a master seed and an unsigned 64-bit replicate index. Indices
start at zero. Each index derives a distinct seed for a given master.
Automatic and replicate modes print the effective decimal seed as a
tab-separated `seed` row on stderr, unless `--quiet` is set. The reported
seed can be replayed directly using `--seed N`.

For each interval, `shuffle` samples uniformly from all valid start
coordinates, respecting the exclusion intervals. `-chrom` limits this
draw to the input chromosome. `-chromFirst` first chooses uniformly from
chromosomes with a valid placement and then samples uniformly from valid
starts on the chosen chromosome. The placement of one input does not
remove it from the set of possible placements for subsequent inputs.

The shuffle implementation reuses cumulative distributions for recurring
lengths. The cache holds up to 64 distributions and bounds their cumulative
arrays by the lesser of 8 MiB and one eighth of the managed memory limit.
Large distributions use a bounded scan, with the same draw order and
coordinates as the cached mode.
