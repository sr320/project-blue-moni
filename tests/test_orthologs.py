"""The ortholog table (src/whale/orthologs.py): species tree, proteomes, and OrthoFinder output."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from whale import orthologs as orth
from whale.cli import main

REPO = Path(__file__).resolve().parents[1]


# --- species tree --------------------------------------------------------------------

def test_newick_parse_prune_and_mrca():
    t = orth.parse_newick("(pike:1.0,(core,(thym,((ssal,stru)S,(salp,omyk)))N5)N2)N0;")
    assert orth.leaves(t) == ["pike", "core", "thym", "ssal", "stru", "salp", "omyk"]
    assert orth.mrca_label(t, {"ssal", "stru"}) == "S"
    assert orth.mrca_label(t, {"core", "omyk"}) == "N2"
    assert orth.to_newick(orth.prune(t, {"pike", "core", "ssal", "omyk"})) == "(pike,(core,(ssal,omyk))N2)N0;"
    with pytest.raises(orth.OrthologError):
        orth.parse_newick("(a,b;")


def test_committed_tree_names_every_species_and_the_outgroup():
    tree = orth.load_tree(REPO)
    reg = yaml.safe_load((REPO / "data" / "reference" / "genome_assemblies.yaml").read_text())["assemblies"]
    outgroups = [a for a in reg if a.get("outgroup")]
    assert len(outgroups) == 1 and not outgroups[0].get("default") and not outgroups[0].get("check")
    keys = {e["key"] for e in yaml.safe_load((REPO / "config" / "species.yaml").read_text())["species"]}
    names = orth.leaves(tree)
    assert sorted(names) == sorted(keys | {outgroups[0]["outgroup_key"]})
    assert len(names) == len(set(names))
    assert tree[0][0] == ((), outgroups[0]["outgroup_key"])      # the outgroup is the root's first child


# --- proteomes ------------------------------------------------------------------------

GTF = (
    '#!annotation-source X\n'
    'c1\tGnomon\tCDS\t1\t30\t.\t+\t0\tgene_id "A"; transcript_id "XM_1.1"; db_xref "GeneID:11"; protein_id "XP_1.1";\n'
    'c1\tGnomon\tCDS\t1\t60\t.\t+\t0\tgene_id "A"; transcript_id "XM_2.1"; db_xref "GeneID:11"; protein_id "XP_2.1";\n'
    'c1\tGnomon\tCDS\t100\t130\t.\t-\t0\tgene_id "B"; transcript_id "XM_3.1"; db_xref "GeneID:12"; protein_id "XP_3.1";\n'
    'c1\tGnomon\texon\t100\t130\t.\t-\t.\tgene_id "B"; transcript_id "XM_3.1"; db_xref "GeneID:12";\n'
)
FAA = ">XP_1.1 short\nMKV\n>XP_2.1 long isoform\nMKVLA\nGG*\n>XP_3.1 other\nMA\n>XP_9.1 no gene\nMAAAAAAAA\n"


def test_longest_protein_per_gene(tmp_path):
    (tmp_path / "g.gtf").write_text(GTF)
    (tmp_path / "p.faa").write_text(FAA)
    p2g = orth.protein_to_gene(tmp_path / "g.gtf")
    assert p2g == {"XP_1.1": "11", "XP_2.1": "11", "XP_3.1": "12"}
    genes = orth.longest_per_gene(tmp_path / "p.faa", p2g)
    assert genes == {"11": "MKVLAGG", "12": "MA"}
    orth.write_proteome(genes, tmp_path / "x.faa")
    assert (tmp_path / "x.faa").read_text() == ">11\nMKVLAGG\n>12\nMA\n"


# --- OrthoFinder output -----------------------------------------------------------------

def _hogs(path: Path, species_cols, rows, ogs=None):
    lines = ["\t".join(["HOG", "OG", "Gene Tree Parent Clade"] + species_cols)]
    for hog, cells in rows:
        og = (ogs or {}).get(hog, "OG")
        lines.append("\t".join([hog, og, "n"] + [", ".join(cells.get(s, [])) for s in species_cols]))
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def results(tmp_path):
    """Pike, two salmonids (ssal, omyk). Root group N0.H1: one pike gene, a duplicate pair whose
    copies are in both species. N0.H2: one pike gene, one copy, omyk with two genes in it.
    N0.H3: a salmonid gene with no pike gene."""
    res = tmp_path / "of" / "Results_Dec20"
    (res / "Species_Tree").mkdir(parents=True)
    (res / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt").write_text("(pike,(omyk,ssal)N1)N0;\n")
    hog = res / "Phylogenetic_Hierarchical_Orthogroups"
    hog.mkdir()
    cols = ["omyk", "pike", "ssal"]
    _hogs(hog / "N0.tsv", cols, [
        ("N0.H1", {"pike": ["p1"], "ssal": ["s1", "s2"], "omyk": ["o1", "o2"]}),
        ("N0.H2", {"pike": ["p2"], "ssal": ["s3"], "omyk": ["o3", "o4"]}),
        ("N0.H3", {"ssal": ["s5"]}),
    ])
    _hogs(hog / "N1.tsv", cols, [
        ("N1.H1", {"ssal": ["s1"], "omyk": ["o1"]}),
        ("N1.H2", {"ssal": ["s2"], "omyk": ["o2"]}),
        ("N1.H3", {"ssal": ["s3"], "omyk": ["o3", "o4"]}),
        ("N1.H4", {"ssal": ["s5"]}),
    ])
    return tmp_path / "of"


def test_build_table(results):
    rows, summary = orth.build_table(results, "pike")
    by_gene = {r["gene_id"]: r for r in rows}
    assert set(by_gene) == {"s1", "s2", "o1", "o2", "s3", "o3", "o4", "s5"}
    assert (by_gene["s1"]["copy"], by_gene["o1"]["copy"], by_gene["s2"]["copy"]) == ("a", "a", "b")
    assert by_gene["s1"]["group_type"] == "duplicate_pair" and by_gene["s1"]["pike_genes"] == "p1"
    assert by_gene["o3"]["group_type"] == "single_copy" and by_gene["o3"]["genes_of_species_in_hog"] == 2
    assert by_gene["s5"]["pike_genes"] == ""
    assert summary["root_groups_by_type"] == {"duplicate_pair": 1, "single_copy": 2}
    assert summary["one_to_one_in_every_species"] == 2               # N1.H1 and N1.H2
    assert summary["duplicate_pairs_complete_in_every_species"] == 1
    assert summary["one_to_one_by_pair"] == {"omyk|ssal": 2}
    assert summary["salmonid_node"] == "N1" and summary["orthofinder_results"] == "Results_Dec20"


@pytest.fixture
def results_of3(tmp_path):
    """The same genes as `results`, laid out as OrthoFinder 3 writes them: no N0.tsv; each
    salmonid HOG names its orthogroup, and Orthogroups.tsv holds the pike genes."""
    res = tmp_path / "of3" / "Results_Dec19"
    (res / "Species_Tree").mkdir(parents=True)
    (res / "Species_Tree" / "SpeciesTree_rooted_node_labels.txt").write_text("(pike,(omyk,ssal)N1)N0;\n")
    hog = res / "Phylogenetic_Hierarchical_Orthogroups"
    hog.mkdir()
    cols = ["omyk", "pike", "ssal"]
    _hogs(hog / "N1.tsv", cols, [
        ("N1.H1", {"ssal": ["s1"], "omyk": ["o1"]}),
        ("N1.H2", {"ssal": ["s2"], "omyk": ["o2"]}),
        ("N1.H3", {"ssal": ["s3"], "omyk": ["o3", "o4"]}),
        ("N1.H4", {"ssal": ["s5"]}),
    ], ogs={"N1.H1": "OG1", "N1.H2": "OG1", "N1.H3": "OG2", "N1.H4": "OG3"})
    (res / "Orthogroups").mkdir()
    (res / "Orthogroups" / "Orthogroups.tsv").write_text(
        "Orthogroup\tomyk\tpike\tssal\n"
        "OG1\to1, o2\tp1\ts1, s2\n"
        "OG2\to3, o4\tp2\ts3\n"
        "OG3\t\t\ts5\n")
    return tmp_path / "of3"


def test_build_table_orthofinder3(results, results_of3):
    rows, summary = orth.build_table(results_of3, "pike")
    by_gene = {r["gene_id"]: r for r in rows}
    assert by_gene["s1"]["root_group"] == "OG1" and by_gene["s1"]["pike_genes"] == "p1"
    assert (by_gene["s1"]["copy"], by_gene["o1"]["copy"], by_gene["s2"]["copy"]) == ("a", "a", "b")
    assert by_gene["s5"]["pike_genes"] == ""
    assert summary["root_groups_from"] == "Orthogroups/Orthogroups.tsv"
    # Apart from the group names, the same table as from root HOGs.
    old_rows, old_summary = orth.build_table(results, "pike")
    drop = ("root_group",)
    assert sorted({k: v for k, v in r.items() if k not in drop}.items() for r in rows) == \
        sorted({k: v for k, v in r.items() if k not in drop}.items() for r in old_rows)
    keys = ("root_groups_by_type", "one_to_one_in_every_species", "duplicate_pairs_complete_in_every_species")
    assert {k: summary[k] for k in keys} == {k: old_summary[k] for k in keys}
    assert old_summary["root_groups_from"] == "N0.tsv"


def test_orthofinder3_needs_orthogroups(results_of3):
    (results_of3 / "Results_Dec19" / "Orthogroups" / "Orthogroups.tsv").unlink()
    with pytest.raises(orth.OrthologError, match="neither N0.tsv nor"):
        orth.build_table(results_of3, "pike")


def test_outgroup_must_be_outside(results):
    with pytest.raises(orth.OrthologError, match="has no"):
        orth.build_table(results, "esox")


def test_build_orthologs_cli(results, tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "data" / "reference").mkdir(parents=True)
    (repo / "config").mkdir()
    (repo / "config" / "species.yaml").write_text((REPO / "tests" / "fixtures" / "config" / "species.yaml").read_text())
    (repo / "data" / "reference" / "genome_assemblies.yaml").write_text(
        'version: "0.2.0"\nassemblies:\n  - assembly_id: "Pike"\n    ncbi_assembly_accession: "GCF_1.1"\n'
        '    species: "Esox lucius"\n    ncbi_taxid: 8010\n    annotation_release: "x"\n'
        '    outgroup: true\n    outgroup_key: "pike"\n')
    monkeypatch.setenv("WHALE_REPO", str(repo))
    res = CliRunner().invoke(main, ["build-orthologs", "--results", str(results)])
    assert res.exit_code == 0, res.output
    assert "one-to-one in every species: 2" in res.output
    table = repo / "data" / "reference" / "orthologs" / "orthologs.tsv.gz"
    lines = gzip.decompress(table.read_bytes()).decode().splitlines()
    assert lines[0].split("\t") == orth.COLUMNS and len(lines) == 9
    first = table.read_bytes()
    CliRunner().invoke(main, ["build-orthologs", "--results", str(results)])
    assert table.read_bytes() == first                                  # reproducible: no timestamp in the gzip
    assert json.loads((table.parent / "orthologs_summary.json").read_text())["salmonid_hogs"] == 4
