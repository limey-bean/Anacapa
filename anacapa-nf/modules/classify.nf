// Taxonomic assignment: bowtie2 (end-to-end, then local for what did not align)
// against the CRUX reference library, then Bowtie2-BLCA.

process BOWTIE2 {
    tag "${marker} ${read_type}"
    label 'process_medium'

    input:
    tuple val(marker), val(read_type), path(asv_table), path(fasta), path(index_dir)

    output:
    tuple val(marker), val(read_type), path("${marker}_${read_type}.sam"), path(fasta), emit: sam
    path "${marker}_${read_type}_bowtie2.log", emit: log

    script:
    def index = "${index_dir}/${marker}_bowtie2_index"
    def common = "-x ${index} -f --no-hd --no-sq --very-sensitive --no-unal -p ${task.cpus} -k ${params.bowtie2_k}"
    if (read_type == 'unmerged') {
        def (f, r) = fasta
        // legacy: Anacapa 1.x flags (default 500 bp maximum fragment; local mode without --no-mixed)
        def pair = params.legacy ? '--fr --rf --no-mixed --no-discordant'
                                 : "--fr --no-mixed --no-discordant -I 0 -X ${params.bowtie2_max_insert}"
        def pair_local = params.legacy ? '--no-discordant' : pair
        """
        bowtie2 ${common} --end-to-end ${pair} -1 ${f} -2 ${r} -S e2e.sam --un-conc rest.fa 2> ${marker}_${read_type}_bowtie2.log
        touch rest.1.fa rest.2.fa
        if [ -s rest.1.fa ]; then
            bowtie2 ${common} --local ${pair_local} -1 rest.1.fa -2 rest.2.fa -S local.sam 2>> ${marker}_${read_type}_bowtie2.log
        fi
        cat e2e.sam \$( [ -f local.sam ] && echo local.sam ) > ${marker}_${read_type}.sam
        """
    } else {
        """
        bowtie2 ${common} --end-to-end -U ${fasta} -S e2e.sam --un rest.fa 2> ${marker}_${read_type}_bowtie2.log
        if [ -s rest.fa ]; then
            bowtie2 ${common} --local -U rest.fa -S local.sam 2>> ${marker}_${read_type}_bowtie2.log
        fi
        cat e2e.sam \$( [ -f local.sam ] && echo local.sam ) > ${marker}_${read_type}.sam
        """
    }
}

process BLCA {
    tag "${marker} ${read_type}"
    label 'process_low'

    input:
    tuple val(marker), val(read_type), path(sam), path(fasta), path(taxonomy), path(reference)

    output:
    tuple val(marker), path("${marker}_${read_type}.blca.out"), path("${marker}_${read_type}.blca_details.tsv"), emit: results

    script:
    def queries = read_type == 'unmerged' ? fasta[0] : fasta
    def ref = params.blca_aligner == 'muscle' ? "--reference ${reference}" : ''
    if (params.legacy) {
        // Anacapa 1.x classifier; its -f ("mismatch") was applied to gaps and -g ("gap") to substitutions
        """
        anacapa_blca_legacy.py -i ${sam} -r ${taxonomy} -q ${reference} -p muscle \
            --filter-version ${params.legacy} -b ${params.min_identity} -l ${params.legacy_min_length_ratio} \
            -n ${params.bootstraps} -m ${params.match_score} -f ${params.gap_score} -g ${params.substitution_score} \
            --seed ${params.seed} -o ${marker}_${read_type}.blca.out > ${marker}_${read_type}.blca.log
        printf 'query\\tread_type\\tstatus\\n' > ${marker}_${read_type}.blca_details.tsv
        """
    } else {
    """
    anacapa_blca.py -i ${sam} -r ${taxonomy} --queries ${queries} ${ref} \\
        -o ${marker}_${read_type}.blca.out --details ${marker}_${read_type}.blca_details.tsv \\
        --min-identity ${params.min_identity} --identity-metric ${params.identity_metric} \\
        --min-coverage ${params.min_coverage} --region ${params.blca_region} --aligner ${params.blca_aligner} \\
        --nboot ${params.bootstraps} --match ${params.match_score} --substitution ${params.substitution_score} \\
        --gap ${params.gap_score} --lineage ${params.lineage} --seed ${params.seed}
    """
    }
}
