// Tracks of a reference bundle that need tools run on the genome (PLAN.md §5.1, §4.3):
// RepeatMasker for repeats.bed and transposons.bed, GenMap for tile_mappability.tsv.
// Their outputs are turned into tracks by `whale add-repeats` and `whale add-mappability`.

// Pieces of at most params.rm_chunk_bp, so each RepeatMasker task fits klone's 4.5 h checkpoint
// window: short sequences are grouped, long ones cut into pieces named <seq>__<offset>, which
// MERGE_REPEATMASKER puts back. A repeat lying across a cut is reported as two hits.
process SPLIT_GENOME {
    tag "${asm}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    val asm
    path genome, stageAs: 'genome.fa'

    output:
    path 'chunk_*.fa', emit: chunks

    script:
    """
    python3 - <<'EOF_PY'
    max_bp = ${params.rm_chunk_bp}
    state = {"n": 0, "size": 0, "fh": None}

    def emit(name, seq):
        for off in range(0, max(len(seq), 1), max_bp):
            piece = seq[off:off + max_bp]
            if state["fh"] is None or state["size"] + len(piece) > max_bp and state["size"] > 0:
                if state["fh"]:
                    state["fh"].close()
                state["n"] += 1
                state["size"] = 0
                state["fh"] = open(f"chunk_{state['n']:04d}.fa", "w")
            label = name if len(seq) <= max_bp else f"{name}__{off}"
            state["fh"].write(f">{label}\\n")
            for i in range(0, len(piece), 80):
                state["fh"].write(piece[i:i + 80] + "\\n")
            state["size"] += len(piece)

    name, parts = None, []
    with open("genome.fa") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    emit(name, "".join(parts))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        emit(name, "".join(parts))
    state["fh"].close()
    EOF_PY
    """

    stub:
    """
    cp genome.fa chunk_0001.fa
    """
}

process REPEATMASKER {
    tag "${chunk.simpleName}"
    label 'process_high'
    container 'quay.io/biocontainers/repeatmasker:4.2.4--pl5321hdfd78af_0'

    input:
    path chunk
    path library

    output:
    path "${chunk}.out", emit: out
    path 'versions.yml', emit: versions

    script:
    def lib = library.name != 'NO_LIBRARY' ? "-lib ${library}" : "-species '${params.rm_species}'"
    """
    RepeatMasker -pa ${Math.max(1, (task.cpus / 4) as int)} ${lib} -e rmblast -xsmall -nolow -no_is \\
        -gff -dir . ${params.rm_args} ${chunk}
    [ -s ${chunk}.out ] || printf '   SW   perc perc perc  query\\n\\n' > ${chunk}.out
    printf 'REPEATMASKER:\\n  repeatmasker: "%s"\\n' "\$(RepeatMasker -v 2>&1 | grep -Eo '[0-9]+\\.[0-9.]+' | head -1)" > versions.yml
    """

    stub:
    """
    printf '   SW   perc perc perc  query\\n\\n' > ${chunk}.out
    printf 'REPEATMASKER:\\n  repeatmasker: "stub"\\n' > versions.yml
    """
}

// One .out per assembly: the first chunk's three header lines, then every chunk's hits.
process MERGE_REPEATMASKER {
    tag "${asm}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'
    publishDir path: { "${params.reference_outdir ?: params.reference_dir}/${asm}/repeatmasker" }, mode: 'copy'

    input:
    val asm
    path outs, stageAs: 'outs/*'
    path versions
    val run_params

    output:
    path "${asm}.rm.out.gz", emit: out
    path 'repeatmasker_run.json', emit: manifest

    script:
    """
    set -o pipefail
    first=\$(ls outs/*.out | sort | head -1)
    { head -3 "\$first"
      for f in \$(ls outs/*.out | sort); do
          awk 'NR > 3 && NF >= 11 { if (match(\$5, /__[0-9]+\$/)) { off = substr(\$5, RSTART + 2) + 0
                                     \$5 = substr(\$5, 1, RSTART - 1); \$6 += off; \$7 += off } print }' "\$f"
      done; } | gzip -n > ${asm}.rm.out.gz
    cat <<'EOF_PARAMS' > repeatmasker_run.json
    ${run_params}
    EOF_PARAMS
    """
}

// Bismark aligns to the C->T and the G->A conversion of the genome, so mappability is counted on
// both, indexed together: a k-mer of one copy that also occurs in the other is not unique.
process CONVERT_GENOME {
    tag "${asm}"
    label 'process_low'
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    val asm
    path genome, stageAs: 'genome.fa'

    output:
    path 'converted.fa', emit: fasta

    script:
    """
    set -o pipefail
    awk '/^>/ { print \$1 "_CT"; next } { s = toupper(\$0); gsub(/C/, "T", s); print s }' genome.fa >  converted.fa
    awk '/^>/ { print \$1 "_GA"; next } { s = toupper(\$0); gsub(/G/, "A", s); print s }' genome.fa >> converted.fa
    """
}

process GENMAP {
    tag "${asm}"
    label 'process_high'
    container 'quay.io/biocontainers/genmap:1.3.0--h9948957_4'
    publishDir path: { "${params.reference_outdir ?: params.reference_dir}/${asm}/mappability" }, mode: 'copy',
               pattern: '*.{bedgraph.gz,json}'

    input:
    val asm
    path fasta
    val run_params

    output:
    path "${asm}.bs_mappability.bedgraph.gz", emit: bedgraph
    path 'mappability_run.json', emit: manifest

    script:
    """
    set -o pipefail
    genmap index -F ${fasta} -I index
    genmap map -K ${params.genmap_kmer} -E ${params.genmap_errors} -I index -O mappability -bg -T ${task.cpus} ${params.genmap_args}
    gzip -n -c mappability.bedgraph > ${asm}.bs_mappability.bedgraph.gz
    rm -rf index mappability.bedgraph
    cat <<'EOF_PARAMS' > mappability_run.json
    ${run_params}
    EOF_PARAMS
    """

    stub:
    """
    awk '/^>/ { if (n) print n "\\t0\\t" l "\\t1"; n = substr(\$1, 2); l = 0; next } { l += length(\$0) }
         END { print n "\\t0\\t" l "\\t1" }' ${fasta} | gzip -n > ${asm}.bs_mappability.bedgraph.gz
    cat <<'EOF_PARAMS' > mappability_run.json
    ${run_params}
    EOF_PARAMS
    """
}
