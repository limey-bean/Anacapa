// Taxonomy tables per marker and a run-wide read tracking table.

process SUMMARIZE {
    tag "${marker}"
    label 'process_single'

    input:
    tuple val(marker), path(asv_tables), path(blca_out), path(blca_details)

    output:
    path "${marker}_taxonomy_tables", emit: tables

    script:
    def blca = blca_out instanceof List ? blca_out : [blca_out]
    def det = blca_details instanceof List ? blca_details : [blca_details]
    """
    anacapa_summarize.py --marker ${marker} --asv-tables ${asv_tables} \\
        ${blca ? '--blca ' + blca.join(' ') : ''} ${det ? '--details ' + det.join(' ') : ''} \\
        --cutoffs ${params.confidence_cutoffs} --truncate ${params.truncate} ${params.legacy ? '--legacy-format' : ''} \\
        --outdir ${marker}_taxonomy_tables
    """
}

process READ_TRACKING {
    label 'process_single'

    input:
    path qc_counts
    path dada2_tracking

    output:
    path 'read_tracking_qc.tsv'
    path 'read_tracking_dada2.tsv'

    script:
    """
    awk 'FNR > 1 || NR == 1' ${qc_counts} > read_tracking_qc.tsv
    python3 - ${dada2_tracking} <<'EOF'
import csv, os, sys
cols = ["marker", "read_type", "sample", "input", "filtered", "denoised", "merged", "merged_nochim",
        "unmerged_kept", "nochim"]
with open("read_tracking_dada2.tsv", "w") as out:
    out.write("\\t".join(cols) + "\\n")
    for path in sorted(sys.argv[1:]):
        marker, read_type = os.path.basename(path)[:-len("_read_tracking.tsv")].rsplit("_", 1)
        for row in csv.DictReader(open(path), delimiter="\\t"):
            row.update(marker=marker, read_type=read_type)
            out.write("\\t".join(str(row.get(c) or "") for c in cols) + "\\n")
EOF
    """
}
