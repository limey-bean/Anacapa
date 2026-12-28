#!/usr/bin/env nextflow
/*
 * Anacapa Toolkit 2 -- Nextflow pipeline for eDNA metabarcoding
 *   QC (cutadapt) -> DADA2 ASVs -> bowtie2 + BLCA taxonomy -> taxonomy tables
 *
 * Curd et al. 2019, Methods in Ecology and Evolution, doi:10.1111/2041-210X.13214
 */
include { PREP_PRIMERS; QC }          from './modules/qc'
include { DADA2 }                     from './modules/dada2'
include { BOWTIE2; BLCA }             from './modules/classify'
include { SUMMARIZE; READ_TRACKING }  from './modules/summary'

// LENGTH_12S="196" lines, as in Anacapa_db/metabarcode_loci_min_merge_length.txt
def readMergeLengths(path) {
    def lengths = [:]
    file(path).eachLine { line ->
        def m = line =~ /^\s*LENGTH_([A-Za-z0-9_\-]+)\s*=\s*"?(\d+)"?/
        if (m) lengths[m[0][1]] = m[0][2] as int
    }
    return lengths
}

// Anacapa replaced '_' with '-' in sample names; '__' separates fields in file names here
def cleanName(name) {
    return name.toString().replaceAll(/[^A-Za-z0-9.\-]+/, '-')
}

def mergeLength(lengths, marker) {
    if (!lengths.containsKey(marker)) error "No LENGTH_${marker} in ${params.merge_lengths}"
    return lengths[marker]
}

def helpMessage() {
    log.info """
    Anacapa Toolkit 2 (Nextflow)

    Usage:
      nextflow run main.nf -profile docker --input reads/ --db Anacapa_db/ \\
          --forward_primers forward.txt --reverse_primers reverse.txt --merge_lengths lengths.txt

    Required:
      --input             folder with paired fastq.gz files (see --reads_glob), or a CSV samplesheet
                          with columns sample,fastq_1,fastq_2
      --db                reference folder laid out like Anacapa_db: <db>/<marker>/<marker>_bowtie2_database,
                          <db>/<marker>/<marker>_fasta_and_taxonomy
      --forward_primers   FASTA of forward primers; headers are marker names
      --reverse_primers   FASTA of reverse primers; same marker names
      --merge_lengths     file of LENGTH_<marker>="<bp>" lines

    Common options (defaults in nextflow.config):
      --adapter nextera|truseq|NEBnext   --platform MiSeq|HiSeq   --read_types merged,unmerged,forward,reverse
      --min_identity 0.8   --min_coverage 0.8   --blca_region shared|query   --blca_aligner sam|muscle
      --legacy 2019|2018|fixed           reproduce Anacapa 1.x results (or -profile legacy for 2019)
      --outdir results     --max_cpus N   --max_memory '8.GB'
    See README.md for every parameter.
    """.stripIndent()
}

workflow {
    main:
    if (params.help) {
        helpMessage()
        exit(0)
    }
    ['input', 'db', 'forward_primers', 'reverse_primers', 'merge_lengths'].each { p ->
        if (!params[p]) error "Missing required parameter --${p}. Run with --help for usage."
    }
    def readTypes = params.read_types.tokenize(',')*.trim()
    def unknown = readTypes - ['merged', 'unmerged', 'forward', 'reverse']
    if (unknown) error "Unknown --read_types: ${unknown.join(', ')}"
    def mergeLengths = readMergeLengths(params.merge_lengths)
    if (params.legacy) {
        if (!(params.legacy.toString() in ['2019', '2018', 'fixed'])) error "--legacy must be 2019, 2018 or fixed"
        log.warn "Legacy mode (${params.legacy}): reproducing Anacapa 1.x classification, including its known problems. " +
                 "--min_coverage, --identity_metric, --blca_region, --blca_aligner and --lineage are ignored."
    }

    def reads_ch
    if (params.input.toString().endsWith('.csv')) {
        reads_ch = channel.fromPath(params.input, checkIfExists: true)
            .splitCsv(header: true)
            .map { row -> tuple(cleanName(row.sample), [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]) }
    } else {
        reads_ch = channel.fromFilePairs("${params.input}/${params.reads_glob}", checkIfExists: true)
            .map { id, files -> tuple(cleanName(id), files) }
    }

    PREP_PRIMERS(file(params.forward_primers, checkIfExists: true), file(params.reverse_primers, checkIfExists: true))
    QC(reads_ch, PREP_PRIMERS.out.primers)

    // <marker>__<sample>__<kind>.fastq.gz
    def sorted_reads = QC.out.reads.flatten().map { f ->
        def parts = f.name.replaceAll(/\.fastq\.gz$/, '').split('__')
        tuple(parts[0], parts[2], f)
    }
    // one DADA2 job per marker and read type: paired (merged + unmerged), forward, reverse
    def kinds = []
    if (readTypes.any { t -> t in ['merged', 'unmerged'] }) kinds << ['paired', 'paired']
    if ('forward' in readTypes) kinds << ['single_F', 'forward']
    if ('reverse' in readTypes) kinds << ['single_R', 'reverse']
    def dada_in = sorted_reads
        .map { m, kind, f -> tuple(m, kind.startsWith('paired') ? 'paired' : kind, f) }
        .filter { _m, kind, _f -> kinds.any { k -> k[0] == kind } }
        .map { m, kind, f -> tuple(tuple(m, kind), f) }
        .groupTuple()
        .map { key, fs ->
            def (m, kind) = key
            def read_type = kinds.find { k -> k[0] == kind }[1]
            tuple(m, read_type, fs.sort { f -> f.name }, mergeLength(mergeLengths, m))
        }
    DADA2(dada_in)

    def asvs = channel.empty()
    if ('merged' in readTypes) asvs = asvs.mix(DADA2.out.merged)
    if ('unmerged' in readTypes) asvs = asvs.mix(DADA2.out.unmerged)
    asvs = asvs.mix(DADA2.out.single)
    // drop read types that produced no ASVs
    asvs = asvs.filter { _m, _t, table, _fasta -> table.size() > 0 }

    // markers without a reference library are reported but not classified
    def db = file(params.db, checkIfExists: true)
    def to_classify = asvs.filter { m, _t, _table, _fasta ->
        def ok = file("${db}/${m}/${m}_bowtie2_database").exists()
        if (!ok) log.warn "No reference library for ${m} in ${db}; ${m} ASVs will be left unclassified"
        ok
    }
    BOWTIE2(to_classify.map { m, t, table, fasta -> tuple(m, t, table, fasta, file("${db}/${m}/${m}_bowtie2_database")) })
    BLCA(BOWTIE2.out.sam.map { m, t, sam, fasta ->
        def tax = file("${db}/${m}/${m}_fasta_and_taxonomy/${m}_taxonomy.txt", checkIfExists: true)
        def ref = file("${db}/${m}/${m}_fasta_and_taxonomy/${m}_.fasta")
        tuple(m, t, sam, fasta, tax, ref)
    })

    def tables_by_marker = asvs.map { m, _t, table, _fasta -> tuple(m, table) }.groupTuple()
    def blca_by_marker = BLCA.out.results.groupTuple()
    SUMMARIZE(
        tables_by_marker.join(blca_by_marker, remainder: true)
            // a marker with no BLCA results (no reference library) arrives as [marker, tables, null]
            .map { row -> tuple(row[0], row[1], row.size() > 2 && row[2] ? row[2] : [], row.size() > 3 && row[3] ? row[3] : []) })

    READ_TRACKING(QC.out.counts.collect(), DADA2.out.tracking.collect())

    onComplete:
    log.info(workflow.success
        ? "\nDone. Results are in ${params.outdir}\n"
        : "\nThe pipeline stopped with an error; see the message above and .nextflow.log\n")
}
