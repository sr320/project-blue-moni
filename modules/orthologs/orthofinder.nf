// OrthoFinder on one protein per gene of every annotated lead assembly and the outgroup, with the
// species tree fixed (config/species_tree.nwk, pruned by `whale prepare-proteomes`), so the
// hierarchical orthogroups are cut at the salmonid ancestor and at the root (src/whale/orthologs.py).
process ORTHOFINDER {
    tag "orthofinder"
    label 'process_high'
    container 'quay.io/biocontainers/orthofinder:3.1.5--hdfd78af_0'
    publishDir path: { params.orthologs_outdir ?: "${params.reference_dir}/orthologs" }, mode: 'copy'

    input:
    path proteomes, stageAs: 'proteomes/*'
    path tree

    output:
    path 'orthofinder', emit: results
    path 'versions.yml', emit: versions

    script:
    """
    orthofinder -f proteomes -s ${tree} -t ${task.cpus} -a ${Math.max(1, (task.cpus / 4) as int)} -o orthofinder ${params.orthofinder_args}
    printf 'ORTHOFINDER:\\n  orthofinder: "%s"\\n' "\$(orthofinder -h 2>&1 | grep -Eo 'version [0-9.]+' | head -1 | cut -d' ' -f2)" > versions.yml
    """

    // The layout OrthoFinder 3 writes and the table builder reads, with every gene its own HOG
    // at each node: no root HOG file (N0.tsv), and Orthogroups/Orthogroups.tsv.
    stub:
    """
    python3 - <<'EOF_PY'
    import pathlib, re
    tree = pathlib.Path("${tree}").read_text().strip().rstrip(";")
    n = 0
    def label(m):
        global n
        out = f"){'N' + str(n)}"
        n += 1
        return out
    # label internal nodes in post-order, then rename so the root is N0, as OrthoFinder does
    labelled = re.sub(r"\\)", label, tree)
    total = n
    labelled = re.sub(r"N(\\d+)", lambda m: f"N{total - 1 - int(m.group(1))}", labelled)
    res = pathlib.Path("orthofinder/Results_stub")
    (res / "Species_Tree").mkdir(parents=True)
    (res / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt").write_text(labelled + ";\\n")
    species = sorted(p.stem for p in pathlib.Path("proteomes").glob("*.faa"))
    genes = {sp: [l[1:].split()[0] for l in open(f"proteomes/{sp}.faa") if l.startswith(">")] for sp in species}
    hog = res / "Phylogenetic_Hierarchical_Orthogroups"
    hog.mkdir()
    for k in range(1, total):
        rows = ["\\t".join(["HOG", "OG", "Gene Tree Parent Clade"] + species)]
        i = 0
        for sp in species:
            for g in genes[sp]:
                rows.append("\\t".join([f"N{k}.HOG{i:07d}", f"OG{i:07d}", "n0"] + [g if s == sp else "" for s in species]))
                i += 1
        (hog / f"N{k}.tsv").write_text("\\n".join(rows) + "\\n")
    (res / "Orthogroups").mkdir()
    rows = ["\\t".join(["Orthogroup"] + species)]
    i = 0
    for sp in species:
        for g in genes[sp]:
            rows.append("\\t".join([f"OG{i:07d}"] + [g if s == sp else "" for s in species]))
            i += 1
    (res / "Orthogroups" / "Orthogroups.tsv").write_text("\\n".join(rows) + "\\n")
    EOF_PY
    printf 'ORTHOFINDER:\\n  orthofinder: "stub"\\n' > versions.yml
    """
}
