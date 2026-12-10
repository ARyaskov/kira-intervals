nextflow.enable.dsl = 2

process INTERSECT_COUNTS {
    input:
    path reads
    path features

    output:
    path 'overlap_counts.tsv'

    script:
    """
    kira-intervals intersect -a "${reads}" -b "${features}" -c > overlap_counts.tsv
    """
}
