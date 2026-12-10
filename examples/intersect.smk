rule intersect_counts:
    input:
        reads="reads.bed",
        features="features.bed",
    output:
        "overlap_counts.tsv",
    shell:
        "kira-intervals intersect -a {input.reads:q} -b {input.features:q} -c > {output:q}"
