// DADA2 denoising per marker. Paired reads give merged ASVs and (optionally)
// unmerged pairs; singleton reads give forward-only and reverse-only ASVs.

process DADA2 {
    tag "${marker} ${read_type}"
    label 'process_high'

    input:
    tuple val(marker), val(read_type), path(reads), val(min_length)

    output:
    tuple val(marker), val('merged'), path("nochim_merged${marker}.txt"), path("nochim_merged${marker}.fasta"), emit: merged, optional: true
    tuple val(marker), val('unmerged'), path("nochim_unmerged${marker}.txt"), path("nochim_unmerged${marker}{F,R}.fasta"), emit: unmerged, optional: true
    tuple val(marker), val(read_type), path("nochim_${read_type}${marker}.txt"), path("nochim_${read_type}${marker}.fasta"), emit: single, optional: true
    path "${marker}_${read_type}_read_tracking.tsv", emit: tracking

    script:
    def unmerged = params.read_types.tokenize(',')*.trim().contains('unmerged')
    """
    anacapa_dada2.R --marker ${marker} --type ${read_type} --min-length ${min_length} \\
        --min-abundance ${params.min_asv_abundance} --threads ${task.cpus} --seed ${params.seed} \\
        --unmerged ${unmerged} --min-overlap ${params.min_overlap} --max-mismatch ${params.max_mismatch} \\
        --max-ee ${params.max_ee} --legacy ${params.legacy ? true : false} ${reads}
    rm -rf filtered
    """
}
