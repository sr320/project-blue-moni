"""The ortholog table between the lead annotations, with northern pike as outgroup (PLAN.md §5.2).

Salmonids share a whole-genome duplication (Ss4R) that pike does not have, so
a pike gene usually stands for one or two salmonid genes. The table is built
from an OrthoFinder run (workflows/orthologs) on one protein per gene of every
annotated lead assembly and of pike, given the species tree in
``config/species_tree.nwk``:

* hierarchical orthogroups (HOGs) at the **salmonid ancestor** each descend
  from one gene of that ancestor, which lived after the duplication: each is
  one copy;
* HOGs at the **root** (pike + salmonids) gather the copies of one pre-duplication
  gene. OrthoFinder 3 writes no root HOG file (``N0.tsv``); there the root group
  of a salmonid HOG is the orthogroup it came from (its ``OG`` column), and the
  pike genes are that orthogroup's, from ``Orthogroups/Orthogroups.tsv``. A root group holding two salmonid HOGs is a retained duplicate pair
  (copies ``a`` and ``b``, the same copy in every species); one HOG is a gene
  kept as a single copy, or duplicates the gene tree could not separate
  (regions that returned to disomy late, Robertson et al. 2017).

Within a salmonid HOG a species with exactly one gene is one-to-one; more than
one is a lineage-specific duplicate or an unresolved pair.

``whale build-orthologs`` writes ``data/reference/orthologs/orthologs.tsv.gz``
(one row per gene) and ``orthologs_summary.json`` (how many genes each
comparison can speak for). Both are committed. Gene IDs are NCBI GeneIDs.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import re
from itertools import combinations
from pathlib import Path

from whale.reference import _attrs, read_fasta

TREE_PATH = Path("config") / "species_tree.nwk"
TABLE_DIR = Path("data") / "reference" / "orthologs"
COLUMNS = ["gene_id", "species", "salmonid_hog", "root_group", "group_type", "copy",
           "genes_of_species_in_hog", "pike_genes"]


class OrthologError(RuntimeError):
    pass


# --- species tree ------------------------------------------------------------------

def parse_newick(text: str):
    """Nested (children, label) tuples; a leaf is ((), name)."""
    s = re.sub(r"\s+", "", text.strip().rstrip(";"))
    pos = 0

    def node():
        nonlocal pos
        children = []
        if s[pos] == "(":
            pos += 1
            children.append(node())
            while s[pos] == ",":
                pos += 1
                children.append(node())
            if s[pos] != ")":
                raise OrthologError(f"bad newick near {s[pos:pos + 20]!r}")
            pos += 1
        m = re.match(r"[^,():;]*", s[pos:])
        label = m.group(0)
        pos += len(label)
        if s[pos:pos + 1] == ":":                       # drop branch lengths
            m = re.match(r":[0-9.eE+-]+", s[pos:])
            pos += len(m.group(0))
        return (tuple(children), label)

    try:
        tree = node()
    except (IndexError, AttributeError):
        raise OrthologError(f"bad newick: {text.strip()[:60]!r}") from None
    if pos != len(s):
        raise OrthologError(f"trailing text in newick: {s[pos:pos + 20]!r}")
    return tree


def leaves(tree) -> list[str]:
    children, label = tree
    return [label] if not children else [x for c in children for x in leaves(c)]


def prune(tree, keep: set[str]):
    """The tree on the leaves in keep, with single-child nodes collapsed; None if nothing is kept."""
    children, label = tree
    if not children:
        return tree if label in keep else None
    kept = [p for p in (prune(c, keep) for c in children) if p is not None]
    if not kept:
        return None
    return kept[0] if len(kept) == 1 else (tuple(kept), label)


def to_newick(tree) -> str:
    def rec(t):
        children, label = t
        return f"({','.join(rec(c) for c in children)}){label}" if children else label
    return rec(tree) + ";"


def mrca_label(tree, names: set[str]) -> str:
    """Label of the smallest node holding every name."""
    best = None

    def rec(t):
        nonlocal best
        below = set(leaves(t))
        if names <= below:
            best = t[1]
            for c in t[0]:
                rec(c)
    rec(tree)
    if best is None:
        raise OrthologError(f"no node holds all of {sorted(names)}")
    return best


def load_tree(repo: Path):
    path = Path(repo) / TREE_PATH
    if not path.exists():
        raise OrthologError(f"{path} is missing")
    return parse_newick(path.read_text())


# --- proteomes -----------------------------------------------------------------------

def protein_to_gene(gtf: Path) -> dict[str, str]:
    """protein_id -> NCBI GeneID, from the GTF's CDS lines."""
    out = {}
    with open(gtf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(f) < 9 or f[2] != "CDS":
                continue
            a = _attrs(f[8])
            if a.get("protein_id") and a.get("GeneID"):
                out[a["protein_id"]] = a["GeneID"]
    return out


def longest_per_gene(protein_faa: Path, prot2gene: dict[str, str]) -> dict[str, str]:
    """GeneID -> its longest protein sequence (ties: the first protein_id in sort order)."""
    best: dict[str, tuple[int, str, str]] = {}
    for pid, seq in read_fasta(protein_faa):
        gene = prot2gene.get(pid)
        if gene is None:
            continue
        seq = seq.rstrip("*")
        cand = (-len(seq), pid, seq)
        if gene not in best or cand < best[gene]:
            best[gene] = cand
    return {g: v[2] for g, v in sorted(best.items())}


def write_proteome(genes: dict[str, str], path: Path) -> None:
    with open(path, "w") as fh:
        for gene, seq in genes.items():
            fh.write(f">{gene}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# --- OrthoFinder output ----------------------------------------------------------------

def _results_dir(path: Path) -> Path:
    """The OrthoFinder results folder: path itself, or its one Results_* subfolder."""
    path = Path(path)
    if (path / "Phylogenetic_Hierarchical_Orthogroups").is_dir():
        return path
    found = sorted(p for p in path.glob("**/Results_*") if (p / "Phylogenetic_Hierarchical_Orthogroups").is_dir())
    if len(found) != 1:
        raise OrthologError(f"expected one OrthoFinder Results_* folder under {path}, found {len(found)}")
    return found[0]


def read_hogs(path: Path) -> tuple[list[str], list[dict]]:
    """(species columns, rows) of a Phylogenetic_Hierarchical_Orthogroups/N*.tsv; each row maps
    'HOG' to its id and each species to its list of genes."""
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        species_cols = header[3:]
        rows = []
        for f in reader:
            row = {"HOG": f[0], "OG": f[1] if len(f) > 1 else ""}
            for sp, cell in zip(species_cols, f[3:], strict=False):
                row[sp] = [g.strip() for g in cell.split(",") if g.strip()]
            rows.append(row)
    return species_cols, rows


def read_orthogroups(path: Path, species: str) -> dict[str, list[str]]:
    """Orthogroup id -> that species' genes, from Orthogroups/Orthogroups.tsv."""
    with open(path) as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        if species not in header:
            raise OrthologError(f"{path.name} has no column for {species}")
        col = header.index(species)
        return {f[0]: [g.strip() for g in f[col].split(",") if g.strip()] if col < len(f) else []
                for f in reader}


def build_table(results: Path, outgroup: str) -> tuple[list[dict], dict]:
    """Rows (COLUMNS) per salmonid gene and the summary, from an OrthoFinder results folder."""
    res = _results_dir(results)
    tree = parse_newick((res / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt").read_text())
    names = leaves(tree)
    if outgroup not in names:
        raise OrthologError(f"the OrthoFinder species tree has no {outgroup}: {names}")
    salmonids = sorted(n for n in names if n != outgroup)
    root, node = tree[1], mrca_label(tree, set(salmonids))
    if node == root:
        raise OrthologError(f"{outgroup} is not outside the salmonids in the OrthoFinder tree")
    hog_dir = res / "Phylogenetic_Hierarchical_Orthogroups"
    _, sal_rows = read_hogs(hog_dir / f"{node}.tsv")

    gene_root, root_pike = {}, {}
    if (hog_dir / f"{root}.tsv").exists():                 # OrthoFinder 2.5: root HOGs
        root_source = f"{root}.tsv"
        _, root_rows = read_hogs(hog_dir / f"{root}.tsv")
        for r in root_rows:
            root_pike[r["HOG"]] = r.get(outgroup, [])
            for sp in salmonids:
                for g in r.get(sp, []):
                    gene_root[g] = r["HOG"]
    else:                                                  # OrthoFinder 3: each HOG's orthogroup
        og_file = res / "Orthogroups" / "Orthogroups.tsv"
        if not og_file.exists():
            raise OrthologError(f"{res.name} has neither {root}.tsv nor Orthogroups/Orthogroups.tsv")
        root_source = "Orthogroups/Orthogroups.tsv"
        root_pike = read_orthogroups(og_file, outgroup)

    by_group: dict[str, list[dict]] = {}
    for r in sal_rows:
        genes = [g for sp in salmonids for g in r.get(sp, [])]
        if not genes:
            continue
        group = gene_root.get(genes[0], "") if gene_root else r["OG"]
        by_group.setdefault(group, []).append(r)

    rows, group_types = [], {}
    for group, hogs in sorted(by_group.items()):
        hogs.sort(key=lambda h: h["HOG"])
        kind = {1: "single_copy", 2: "duplicate_pair"}.get(len(hogs), "multi_copy") if group else "no_root_group"
        group_types[group] = kind
        pike = ",".join(root_pike.get(group, []))
        for i, h in enumerate(hogs):
            copy = "ab"[i] if kind == "duplicate_pair" else ""
            for sp in salmonids:
                for g in h.get(sp, []):
                    rows.append({"gene_id": g, "species": sp, "salmonid_hog": h["HOG"], "root_group": group,
                                 "group_type": kind, "copy": copy, "genes_of_species_in_hog": len(h[sp]),
                                 "pike_genes": pike})
    return rows, summarize(rows, salmonids, sal_rows, group_types, orthofinder_results=res.name,
                           root_node=root, salmonid_node=node, root_groups_from=root_source)


def summarize(rows, salmonids, sal_rows, group_types, **context) -> dict:
    one = {sp: set() for sp in salmonids}       # HOGs where the species has exactly one gene
    for r in rows:
        if r["genes_of_species_in_hog"] == 1:
            one[r["species"]].add(r["salmonid_hog"])
    complete = set.intersection(*one.values()) if one else set()
    pair_hogs: dict[str, dict[str, set]] = {}
    for r in rows:
        if r["group_type"] == "duplicate_pair" and r["genes_of_species_in_hog"] == 1:
            pair_hogs.setdefault(r["root_group"], {}).setdefault(r["copy"], set()).add(r["species"])
    full_pairs = sum(1 for c in pair_hogs.values() if c.get("a") == set(salmonids) == c.get("b"))
    types: dict[str, int] = {}
    for t in group_types.values():
        types[t] = types.get(t, 0) + 1
    return {
        **context,
        "salmonid_species": salmonids,
        "genes_assigned": {sp: sum(1 for r in rows if r["species"] == sp) for sp in salmonids},
        "salmonid_hogs": len(sal_rows),
        "root_groups_by_type": dict(sorted(types.items())),
        "one_to_one_in_every_species": len(complete),
        "duplicate_pairs_complete_in_every_species": full_pairs,
        "one_to_one_by_pair": {f"{a}|{b}": len(one[a] & one[b]) for a, b in combinations(salmonids, 2)},
    }


def write_table(rows: list[dict], summary: dict, out_dir: Path) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    table = out_dir / "orthologs.tsv.gz"
    with open(table, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz, \
            io.TextIOWrapper(gz, newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["species"], r["salmonid_hog"], r["gene_id"])):
            w.writerow(r)
    summ = out_dir / "orthologs_summary.json"
    summ.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return table, summ
