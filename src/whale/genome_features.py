"""Feature tracks derived from the genome sequence and from tools run on it (PLAN.md §5.1, §4.3).

Everything here works on an assembly's reference bundle (src/whale/reference.py)
and writes BED files into its ``features/`` folder:

* ``cpg_islands.bed``  islands called from the sequence (Takai & Jones 2002)
* ``cpg_shores.bed``   2 kb either side of each island, minus islands
* ``tiles.bed``        1 kb tiles over every sequence
* ``repeats.bed``      every RepeatMasker hit, with class/family and divergence
* ``transposons.bed``  the transposable-element subset of repeats.bed
* ``tile_mappability.tsv``  bisulfite mappability per tile, from GenMap

The first three need only ``genomic.fna``, so every assembly has them, the
unannotated grayling genome included. Repeats come from a RepeatMasker ``.out``
file and mappability from GenMap bedGraphs, both made by workflows/reference.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

# Takai & Jones (2002, PNAS 99:3740): 200 bp windows with GC >= 55 % and CpG o/e >= 0.65,
# merged, kept when the merged island is >= 500 bp and passes both thresholds itself.
CGI_WINDOW = 200
CGI_MIN_GC = 0.55
CGI_MIN_OE = 0.65
CGI_MIN_LENGTH = 500
SHORE = 2000
TILE = 1000

# RepeatMasker classes counted as transposable elements; the rest (Simple_repeat,
# Low_complexity, Satellite, rRNA, tRNA, snRNA, scRNA, srpRNA, Unknown...) stay in repeats.bed only.
TE_CLASSES = ("DNA", "LINE", "SINE", "LTR", "RC", "Retroposon", "PLE")

GENOME_FEATURE_RULES = {
    "cpg_islands": (f"Takai & Jones 2002: {CGI_WINDOW} bp windows, step 1 bp, GC >= {CGI_MIN_GC} and CpG "
                    f"o/e >= {CGI_MIN_OE}, no N; passing windows merged; island kept when >= {CGI_MIN_LENGTH} bp "
                    "and passing both thresholds over its whole length; soft-masking ignored"),
    "cpg_shores": f"{SHORE} bp either side of each CpG island, clipped to the sequence, islands removed",
    "tiles": f"{TILE} bp tiles from the start of every sequence; the last tile of a sequence is shorter",
}
REPEAT_RULES = {
    "repeats": "every RepeatMasker hit; name = repeat, score column = class/family, column 7 = % divergence",
    "transposons": f"repeats whose class is one of {', '.join(TE_CLASSES)}",
}


def _open(path: Path):
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def read_sequences(fasta: Path):
    """(name, upper-case bytes) per FASTA record, one record in memory at a time."""
    name, parts = None, []
    with _open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper().encode()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts).upper().encode()


def _window_sums(flags: np.ndarray, w: int) -> np.ndarray:
    """Sum of flags over every window of w positions (len(flags) - w + 1 values)."""
    c = np.concatenate(([0], np.cumsum(flags, dtype=np.int32)))
    return c[w:] - c[:-w]


def _passes(c: int, g: int, cg: int, n: int) -> bool:
    return n > 0 and (c + g) / n >= CGI_MIN_GC and c > 0 and g > 0 and cg * n / (c * g) >= CGI_MIN_OE


def cpg_islands(seq: bytes) -> list[tuple[int, int]]:
    """0-based half-open CpG islands of one sequence (upper case)."""
    n = len(seq)
    if n < CGI_MIN_LENGTH:
        return []
    a = np.frombuffer(seq, dtype=np.uint8)
    is_c, is_g = a == ord("C"), a == ord("G")
    is_n = ~np.isin(a, np.frombuffer(b"ACGT", dtype=np.uint8))
    is_cg = np.zeros(n, dtype=bool)
    is_cg[:-1] = is_c[:-1] & is_g[1:]
    w = CGI_WINDOW
    c, g, nn = _window_sums(is_c, w), _window_sums(is_g, w), _window_sums(is_n, w)
    cg = _window_sums(is_cg[:-1], w - 1)            # CpGs starting inside the window, both bases inside
    cg = cg[: len(c)]
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = (nn == 0) & ((c + g) >= CGI_MIN_GC * w) & (c > 0) & (g > 0) & (cg * w >= CGI_MIN_OE * c * g)
    starts = np.flatnonzero(ok)
    if not len(starts):
        return []
    # runs of passing window starts -> merged regions [first start, last start + w)
    breaks = np.flatnonzero(np.diff(starts) > w) + 1        # windows that overlap or touch are merged
    regions = []
    for run in np.split(starts, breaks):
        s, e = int(run[0]), int(run[-1]) + w
        if e - s < CGI_MIN_LENGTH:
            continue
        cc, gg = int(is_c[s:e].sum()), int(is_g[s:e].sum())
        k = int(is_cg[s:e - 1].sum())
        if _passes(cc, gg, k, e - s - int(is_n[s:e].sum())):
            regions.append((s, e))
    return regions


def shores(islands: list[tuple[int, int]], length: int, width: int = SHORE) -> list[tuple[int, int]]:
    """Flanks of width bp either side of each island, clipped, with every island removed."""
    flanks = []
    for s, e in islands:
        flanks += [(max(0, s - width), s), (e, min(length, e + width))]
    merged: list[list[int]] = []
    for s, e in sorted(f for f in flanks if f[1] > f[0]):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    out, isl = [], sorted(islands)
    for s, e in merged:          # subtract islands
        pos = s
        for i_s, i_e in isl:
            if i_e <= pos or i_s >= e:
                continue
            if i_s > pos:
                out.append((pos, i_s))
            pos = max(pos, i_e)
        if pos < e:
            out.append((pos, e))
    return out


def tiles(sizes: list[tuple[str, int]], width: int = TILE) -> list[tuple]:
    return [(chrom, s, min(s + width, n), f"{chrom}:{s}", ".", ".")
            for chrom, n in sizes for s in range(0, n, width)]


def build_genome_features(fasta: Path, sizes: list[tuple[str, int]]) -> dict[str, list[tuple]]:
    """BED6 rows per sequence-derived class, in FASTA order: cpg_islands, cpg_shores, tiles."""
    length = dict(sizes)
    islands, shore_rows = [], []
    for name, seq in read_sequences(fasta):
        isl = cpg_islands(seq)
        islands += [(name, s, e, f"CGI:{name}:{s}", ".", ".") for s, e in isl]
        shore_rows += [(name, s, e, "shore", ".", ".") for s, e in shores(isl, length[name])]
    return {"cpg_islands": islands, "cpg_shores": shore_rows, "tiles": tiles(sizes)}


# --- RepeatMasker ------------------------------------------------------------------

def parse_rm_out(path: Path, sizes: dict[str, int] | None = None) -> list[tuple]:
    """RepeatMasker .out -> rows (chrom, start0, end, repeat, class/family, strand, %div).

    Header lines and the `*` overlap marker are skipped; `C` (complement) becomes `-`.
    With sizes, a hit on a sequence missing from the genome is an error."""
    rows, unknown = [], set()
    with _open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            chrom = f[4]
            if sizes is not None and chrom not in sizes:
                unknown.add(chrom)
                continue
            rows.append((chrom, int(f[5]) - 1, int(f[6]), f[9], f[10], "-" if f[8] == "C" else "+", float(f[1])))
    if unknown:
        raise ValueError(f"RepeatMasker output names sequences absent from the genome: {sorted(unknown)[:5]}")
    return rows


def te_class(class_family: str) -> str:
    return class_family.split("/", 1)[0].rstrip("?")


def build_repeat_features(rm_out: Path, sizes: list[tuple[str, int]]) -> dict[str, list[tuple]]:
    order = {c: i for i, (c, _) in enumerate(sizes)}
    rows = sorted(parse_rm_out(rm_out, dict(sizes)), key=lambda r: (order[r[0]], r[1], r[2], r[3]))
    return {"repeats": rows, "transposons": [r for r in rows if te_class(r[4]) in TE_CLASSES]}


def repeat_summary(rows: list[tuple]) -> dict[str, dict]:
    """class -> hits and bp, for the provenance record."""
    out: dict[str, dict] = {}
    for r in rows:
        k = te_class(r[4])
        d = out.setdefault(k, {"hits": 0, "bp": 0})
        d["hits"] += 1
        d["bp"] += r[2] - r[1]
    return dict(sorted(out.items()))


# --- bisulfite mappability ----------------------------------------------------------

def convert_genome(fasta: Path, out: Path) -> list[str]:
    """Write the C->T and G->A conversions of every sequence (named <seq>_CT, <seq>_GA), as Bismark
    aligns to both; GenMap is then run on the pair. Returns the sequence names."""
    names = []
    ct, ga = bytes.maketrans(b"C", b"T"), bytes.maketrans(b"G", b"A")
    with open(out, "w") as fh:
        for name, seq in read_sequences(fasta):
            names.append(name)
            for suffix, table in (("CT", ct), ("GA", ga)):
                s = seq.translate(table).decode()
                fh.write(f">{name}_{suffix}\n")
                for i in range(0, len(s), 80):
                    fh.write(s[i:i + 80] + "\n")
    return names


def read_bedgraph(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """chrom -> (starts, ends, values), in file order."""
    data: dict[str, tuple[list, list, list]] = {}
    with _open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 4 or f[0] in ("track", "browser"):
                continue
            s, e, v = data.setdefault(f[0], ([], [], []))
            s.append(int(f[1]))
            e.append(int(f[2]))
            v.append(float(f[3]))
    return {k: (np.array(s, dtype=np.int64), np.array(e, dtype=np.int64), np.array(v, dtype=np.float64))
            for k, (s, e, v) in data.items()}


def tile_means(starts: np.ndarray, ends: np.ndarray, values: np.ndarray, length: int,
               width: int = TILE) -> np.ndarray:
    """Mean of a bedGraph over each tile of one sequence; positions the bedGraph does not cover
    count as 0."""
    bounds = np.unique(np.minimum(np.arange(0, length + width, width), length))
    if not len(starts):
        return np.zeros(len(bounds) - 1)
    order = np.argsort(starts)
    starts, ends, values = starts[order], ends[order], values[order]
    cum = np.concatenate(([0.0], np.cumsum((ends - starts) * values)))     # integral up to each interval end

    def integral(x: np.ndarray) -> np.ndarray:
        i = np.searchsorted(starts, x, side="right") - 1                    # interval starting at or before x
        inside = np.where(i >= 0, np.minimum(x, ends[np.maximum(i, 0)]) - starts[np.maximum(i, 0)], 0)
        return np.where(i >= 0, cum[np.maximum(i, 0)] + np.maximum(inside, 0) * values[np.maximum(i, 0)], 0.0)

    f = integral(bounds)
    return np.diff(f) / np.diff(bounds)


def tile_mappability(bedgraph: Path, sizes: list[tuple[str, int]], width: int = TILE) -> list[tuple]:
    """Rows (chrom, start, end, mappability_ct, mappability_ga, mappability) per tile, from GenMap
    run on convert_genome()'s output: the mean of 1/occurrences over the tile on each converted
    copy, and the lower of the two."""
    bg = read_bedgraph(bedgraph)
    rows = []
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
    for chrom, n in sizes:
        ct = tile_means(*bg.get(f"{chrom}_CT", empty), n, width)
        ga = tile_means(*bg.get(f"{chrom}_GA", empty), n, width)
        for k, s in enumerate(range(0, n, width)):
            rows.append((chrom, s, min(s + width, n), round(float(ct[k]), 4), round(float(ga[k]), 4),
                         round(float(min(ct[k], ga[k])), 4)))
    return rows


def write_rows(rows: list[tuple], path: Path, header: list[str] | None = None) -> None:
    with open(path, "w") as fh:
        if header:
            fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
