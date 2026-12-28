// Sequence QC: adapter and read-through trimming, 3' quality trimming,
// primer sorting, and splitting each marker into read pairs and singletons.

process PREP_PRIMERS {
    tag "${params.adapter}"
    label 'process_single'

    input:
    path forward_primers
    path reverse_primers

    output:
    path 'primers', emit: primers
    path 'primers/markers.txt', emit: markers

    script:
    def anchor = params.primers_anchored ? '' : '--unanchored'
    """
    anacapa_primers.py --forward ${forward_primers} --reverse ${reverse_primers} \\
        --adapter ${params.adapter} --outdir primers ${anchor}
    """
}

process QC {
    tag "${sample}"
    label 'process_medium'

    input:
    tuple val(sample), path(reads)
    path primers

    output:
    path '*__*.fastq.gz', emit: reads, optional: true
    path "${sample}_qc_counts.tsv", emit: counts
    path "${sample}_cutadapt*.log", emit: logs

    script:
    def (r1, r2) = reads
    def miseq = params.platform.toString().toLowerCase() == 'miseq'
    def trim_f = params.trim_f != null ? params.trim_f : (miseq ? 20 : 10)
    def trim_r = params.trim_r != null ? params.trim_r : (miseq ? 50 : 25)
    def cut_f = trim_f as int > 0 ? "-u -${trim_f}" : ''
    def cut_r = trim_r as int > 0 ? "-u -${trim_r}" : ''
    // fastx: Anacapa's fastq_quality_trimmer behaviour; cutadapt: cutadapt's BWA-style trimming (stricter)
    def qtrim1 = params.quality_trim == 'cutadapt'
        ? "cutadapt -j ${task.cpus} -q ${params.min_quality} -m ${params.min_length} -o - a_1.fastq.gz 2> ${sample}_cutadapt_quality_R1.log"
        : "anacapa_quality_trim.py a_1.fastq.gz -t ${params.min_quality} -l ${params.min_length}"
    def qtrim2 = params.quality_trim == 'cutadapt'
        ? "cutadapt -j ${task.cpus} -q ${params.min_quality} -m ${params.min_length} -o - a_2.fastq.gz 2> ${sample}_cutadapt_quality_R2.log"
        : "anacapa_quality_trim.py a_2.fastq.gz -t ${params.min_quality} -l ${params.min_length}"
    """
    # 1. remove 5' sequencing adapters and 3' primer + adapter read-through (pairs stay in sync)
    cutadapt -j ${task.cpus} -e ${params.qc_error} --minimum-length 1 \\
        -g file:${primers}/fwd_adapter.fa -a file:${primers}/r1_readthrough.fa \\
        -G file:${primers}/rev_adapter.fa -A file:${primers}/r2_readthrough.fa \\
        -o a_1.fastq.gz -p a_2.fastq.gz ${r1} ${r2} > ${sample}_cutadapt_adapters.log

    # 2. per read: 3' quality trimming and minimum length, then sort by primer,
    #    remove the primer and cut a fixed number of bases from the 3' end
    mkdir -p demux
    ${qtrim1} | cutadapt -j ${task.cpus} -e ${params.primer_error} -g file:${primers}/fwd_primers.fa ${cut_f} \\
        --discard-untrimmed -o 'demux/{name}_R1.fastq.gz' - > ${sample}_cutadapt_primers_R1.log
    ${qtrim2} | cutadapt -j ${task.cpus} -e ${params.primer_error} -g file:${primers}/rev_primers.fa ${cut_r} \\
        --discard-untrimmed -o 'demux/{name}_R2.fastq.gz' - > ${sample}_cutadapt_primers_R2.log

    # 3. split each marker into read pairs and singletons
    anacapa_sort_pairs.py --sample ${sample} --demux-dir demux --markers ${primers}/markers.txt
    rm -f a_1.fastq.gz a_2.fastq.gz
    """
}
