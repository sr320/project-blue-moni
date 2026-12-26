// One library deposited as several runs (`whale fetch-samplesheet --library-key`): its
// gzipped FASTQ joined per mate, in sheet order, before any other step. Concatenated
// gzip members are a valid gzip stream, so nothing is decompressed.
//
// `files` holds every run's read 1 files, then (paired-end) every run's read 2 files,
// in the same run order, so the mates stay in step. Each file is staged in its own
// folder (names may repeat across runs). `order` (the file names as listed) is in the
// task hash: Nextflow's hash does not see the order of a list of input files, and a
// swap_mates change must not resume from the unswapped join.
process CONCAT_RUNS {
    tag "${sample_id}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(sample_id), val(mates), val(order), path(files, stageAs: 'run??/*')

    output:
    tuple val(sample_id), path("${sample_id}*.fastq.gz"), emit: reads

    script:
    def per_mate = files.size().intdiv(mates)
    def out = mates == 1 ? ["${sample_id}.fastq.gz"] : ["${sample_id}_1.fastq.gz", "${sample_id}_2.fastq.gz"]
    def cmds = (0..<mates).collect { m -> "cat ${files[(m * per_mate)..<((m + 1) * per_mate)].join(' ')} > ${out[m]}" }
    """
    # ${order}
    ${cmds.join('\n    ')}
    """

    stub:
    def per_mate = files.size().intdiv(mates)
    def out = mates == 1 ? ["${sample_id}.fastq.gz"] : ["${sample_id}_1.fastq.gz", "${sample_id}_2.fastq.gz"]
    def cmds = (0..<mates).collect { m -> "cat ${files[(m * per_mate)..<((m + 1) * per_mate)].join(' ')} > ${out[m]}" }
    """
    ${cmds.join('\n    ')}
    """
}

// A sample-sheet row's FASTQ: fastq_1 and fastq_2 may each list several files
// separated by `;` (one per run, in the same run order). Returns [r1: [files],
// r2: [files]] (r2 empty for single-end), each resolved with `resolver`.
def sheetReads(row, resolver) {
    def r1 = (row.fastq_1 ?: '').tokenize(';')
    def r2 = (row.fastq_2 ?: '').tokenize(';')
    if (!r1) error "no FASTQ for sample ${row.sample_id}"
    if (r2 && r2.size() != r1.size()) {
        error "sample ${row.sample_id}: fastq_1 lists ${r1.size()} file(s) but fastq_2 lists ${r2.size()}"
    }
    def bad = (r1 + r2).findAll { !(it ==~ /.*\.f(ast)?q\.gz$/) }
    if (r1.size() > 1 && bad) error "sample ${row.sample_id}: only gzipped FASTQ can be joined across runs: ${bad}"
    return [r1: r1.collect { p -> resolver.call(p) }, r2: r2.collect { p -> resolver.call(p) }]
}
