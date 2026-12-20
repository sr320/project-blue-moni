#!/usr/bin/env nextflow
/*
 * Blue Moni :: the ortholog table between the lead annotations (PLAN.md §5.2, Phase 2).
 *
 *   whale fetch-reference --assembly <ACC> --proteins      # every annotated lead, and pike
 *   whale prepare-proteomes                                # -> $WHALE_REFERENCE/orthologs/{proteomes/,species_tree.nwk}
 *   nextflow run workflows/orthologs -profile klone        # OrthoFinder -> <orthologs_outdir>/orthofinder/
 *   whale build-orthologs --results <orthologs_outdir>/orthofinder   # commit data/reference/orthologs/
 *
 *   nextflow run workflows/orthologs -profile test -stub
 */

nextflow.enable.dsl = 2

include { ORTHOFINDER } from '../../modules/orthologs/orthofinder.nf'

workflow {
    main:
    def base = "${params.reference_dir}/orthologs"
    def proteomes = files("${params.proteomes ?: "${base}/proteomes"}/*.faa", checkIfExists: true)
    if (proteomes.size() < 3) error "OrthoFinder needs at least three proteomes; run `whale prepare-proteomes` first"
    def tree = file(params.species_tree ?: "${base}/species_tree.nwk", checkIfExists: true)
    ORTHOFINDER(proteomes, tree)
}
