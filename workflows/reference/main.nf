#!/usr/bin/env nextflow
/*
 * Blue Moni :: reference tracks that need tools (PLAN.md §5.1, §4.3, Phase 2).
 *
 * For one assembly whose bundle `whale fetch-reference` has already made:
 *
 *   SPLIT_GENOME -> REPEATMASKER (per chunk) -> MERGE_REPEATMASKER
 *       <reference_dir>/<ASSEMBLY>/repeatmasker/<ASSEMBLY>.rm.out.gz
 *   CONVERT_GENOME (C->T and G->A copies) -> GENMAP
 *       <reference_dir>/<ASSEMBLY>/mappability/<ASSEMBLY>.bs_mappability.bedgraph.gz
 *
 * then, on the same machine, turn them into tracks recorded in the bundle's provenance:
 *
 *   whale add-repeats     --assembly <ACC> --rm-out <...>.rm.out.gz --library <name and version>
 *   whale add-mappability --assembly <ACC> --bedgraph <...>.bedgraph.gz --kmer 100 --errors 2
 *
 *   nextflow run workflows/reference -profile klone --genome_assembly <ACC> --rm_library <salmonid library.fa>
 *   nextflow run workflows/reference -profile test -stub --genome_assembly TEST
 *
 * One repeat library for every species (params.rm_library), so TE families carry the same
 * names across genomes (PLAN.md §5.2). Rainbow trout and pike also have NCBI's own
 * RepeatMasker output; it is not used, for the same reason.
 */

nextflow.enable.dsl = 2

include { SPLIT_GENOME; REPEATMASKER; MERGE_REPEATMASKER; CONVERT_GENOME; GENMAP } from '../../modules/reference/reference.nf'
include { oneAssembly } from '../../modules/common/species.nf'
include { flag } from '../../modules/common/flags.nf'

def gitCommit() {
    try {
        def proc = ['git', '-C', projectDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : null
    } catch (Exception ignored) {
        return null
    }
}

workflow {
    main:
    def asm = oneAssembly('A reference track')
    def genome = file("${params.reference_dir}/${asm}/genomic.fna", checkIfExists: true)
    def common = [genome_assembly: asm, nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
                  commit: workflow.commitId ?: gitCommit(), profile: workflow.profile]

    if (flag('run_repeats')) {
        if (!params.rm_library && !params.rm_species && !workflow.stubRun)
            error "name the repeat library: --rm_library <FASTA> (preferred: one library for every species) or --rm_species <Dfam clade>"
        def library = params.rm_library ? file(params.rm_library, checkIfExists: true) : file("${projectDir}/NO_LIBRARY")
        SPLIT_GENOME(asm, genome)
        REPEATMASKER(SPLIT_GENOME.out.chunks.flatten(), library)
        def rm_params = groovy.json.JsonOutput.toJson(common + [
            library: params.rm_library ? (params.rm_library_name ?: library.name) : null,
            species: params.rm_library ? null : params.rm_species,
            chunk_bp: params.rm_chunk_bp, extra_args: params.rm_args,
            options: '-e rmblast -xsmall -nolow -no_is -gff'])
        MERGE_REPEATMASKER(asm, REPEATMASKER.out.out.collect(), REPEATMASKER.out.versions.first(), rm_params)
    }
    if (flag('run_mappability')) {
        CONVERT_GENOME(asm, genome)
        def map_params = groovy.json.JsonOutput.toJson(common + [
            kmer: params.genmap_kmer, errors: params.genmap_errors, extra_args: params.genmap_args,
            genome: 'C->T and G->A copies of every sequence, indexed together (<seq>_CT, <seq>_GA)'])
        GENMAP(asm, CONVERT_GENOME.out.fasta, map_params)
    }
}
