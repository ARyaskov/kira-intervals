# Thresholds and numeric output

Overlap thresholds of zero and one are compared exactly. Decimal
thresholds, including scientific notation, use rational comparisons
when their normalized numerator and denominator fit in unsigned
128-bit integers. Longer decimals use the floating point threshold.
BEDTools compatibility mode in multicov keeps its single-precision
comparison and split-specific strict inequality.

Sum and mean compensate for rounding error and rescale by a power of
two when needed to keep an intermediate sum finite. A finite mean can
therefore be computed even when the corresponding sum overflows.
Inputs and outputs are binary64 floating point values. Results that
overflow this representation produce an error.

Use `--high-precision` with coverage, genomecov or jaccard to print
ratios directly from the integer counts. The fractional part is
truncated at 20 significant digits, and the integer part is always
printed in full. The default formatting stays compatible with
BEDTools. Count and per-base output modes contain no ratio columns.
