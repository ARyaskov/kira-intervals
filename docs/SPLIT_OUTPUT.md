# Split intersection output

Use intersect -split --intersection-output blocks for one BED3 line per common block, or bed12 for one BED12 line per matching pair. Each pair preserves its multiplicity. BED12 retains the BED query name and query strand where available, sets the score to zero and marks no coding region. Its span starts at the first common base and ends after the last one. Adjacent blocks retain their boundaries.

The default envelope mode clips outer spans and can include uncovered gaps. Reporting modes such as -wo, -wa and -c already define their own output and reject explicit shape overrides. Fraction thresholds and -wo use the sum of shared block lengths.
