/*
 * The assemblies a run is aligned to (PLAN.md §4.1), for every workflow.
 *
 * config/species.yaml lists the resource's species, each with its own
 * assemblies, lead first. A run is for one study, so for one species:
 * params.species names it (its key, set in the study's config by
 * `whale start-study`). The run aligns to every assembly of that species
 * unless params.genome_assembly names one (or several, comma-separated): a
 * study may be run on the lead assembly alone and on another later. Outputs
 * are published per assembly, under <outdir>/<STUDY_ID>/<ASSEMBLY>/, and
 * never mixed.
 */

def speciesConfig() {
    def f = file("${projectDir}/../../config/species.yaml")
    if (!f.exists()) error "${f} is missing; it names the species and their assemblies."
    return new org.yaml.snakeyaml.Yaml().load(f.text)
}

// The entry of the run's species: params.species, or the only species there is.
def speciesEntry() {
    def all = speciesConfig().species
    def named = params.species
    if (!named) {
        if (all.size() == 1) return all[0]
        error "config/species.yaml lists ${all.size()} species: set params.species to one of ${all.collect { it.key }}"
    }
    def found = all.find { it.key == named.toString() || it.species == named.toString() }
    if (!found) error "params.species '${named}' is not in config/species.yaml: ${all.collect { it.key }}"
    return found
}

// Every assembly of the run's species, lead first.
def speciesAssemblies() {
    return speciesEntry().assemblies.collect { it.toString() }
}

// The assemblies this run aligns to, in the order they are recorded: lead first.
def runAssemblies() {
    def named = params.genome_assembly
    def out = named ? named.toString().split(',').collect { it.trim() }.findAll { it } : speciesAssemblies()
    if (!out) error "no assembly to align to: set params.genome_assembly, or params.species with assemblies in config/species.yaml"
    if (out.unique(false).size() != out.size()) error "params.genome_assembly names an assembly twice: ${out}"
    return out
}

// Exactly one assembly, for workflows that build one thing per assembly (the SNP mask).
def oneAssembly(String what) {
    def out = runAssemblies()
    if (out.size() != 1) {
        error "${what} is built for one assembly at a time; pass --genome_assembly, one of ${out}"
    }
    return out[0]
}

// <outdir>/<STUDY_ID>[/parts/<PART>]/<ASSEMBLY>: one assembly's results for a study.
def assemblyOutdir(String assembly) {
    return "${params.outdir}/${params.study_id}${params.part ? '/parts/' + params.part : ''}/${assembly}"
}
