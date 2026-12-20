"""Sequence-derived tracks, repeats and mappability (src/whale/genome_features.py), and the
genome-only bundle for an assembly NCBI does not annotate."""
from __future__ import annotations

import gzip
import hashlib
import json
import random
import shutil
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

import whale.genome_features as gf
import whale.reference as ref
from whale.cli import main

FIXTURE_CONFIG = Path(__file__).resolve().parent / "fixtures" / "config"


def _at_rich(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("AATTC G".replace(" ", "")) for _ in range(n)).replace("CG", "CA")


def _cg_rich(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(["CG", "GC", "CC", "GG", "CA", "TG"]) for _ in range(n // 2))


# --- CpG islands, shores, tiles ----------------------------------------------------

def test_island_found_where_the_sequence_is_cg_rich():
    seq = (_at_rich(3000, 1) + _cg_rich(1000, 2) + _at_rich(3000, 3)).encode()
    islands = gf.cpg_islands(seq)
    assert len(islands) == 1
    s, e = islands[0]
    assert 2850 <= s <= 3050 and 3950 <= e <= 4150      # the CG-rich kilobase, give or take a window
    sub = seq[s:e].decode()
    c, g, cg = sub.count("C"), sub.count("G"), sub.count("CG")
    assert (c + g) / len(sub) >= gf.CGI_MIN_GC and cg * len(sub) / (c * g) >= gf.CGI_MIN_OE


def test_no_island_in_short_cg_rich_runs_or_without_cpg():
    assert gf.cpg_islands((_at_rich(2000, 4) + _cg_rich(120, 5) + _at_rich(2000, 6)).encode()) == []
    assert gf.cpg_islands(("GC" * 1000).encode().replace(b"CG", b"CC")) == []     # GC-rich, no CpG
    assert gf.cpg_islands(b"CG" * 90) == []                                       # shorter than 200 bp


def test_short_promoter_like_cluster_is_an_island():
    """A ~300 bp CpG cluster, the median size at salmon TSSs, is an island; under Takai & Jones'
    500 bp minimum it was not (PLAN.md decision 14)."""
    seq = (_at_rich(3000, 11) + _cg_rich(300, 12) + _at_rich(3000, 13)).encode()
    islands = gf.cpg_islands(seq)
    assert len(islands) == 1
    s, e = islands[0]
    assert 2800 <= s <= 3050 and 3250 <= e <= 3500 and e - s >= gf.CGI_MIN_LENGTH


def test_windows_with_n_do_not_pass():
    rich = _cg_rich(1000, 7)
    assert gf.cpg_islands(rich.encode())
    assert gf.cpg_islands(("N".join(rich[i:i + 150] for i in range(0, 1000, 150))).encode()) == []


def test_shores_and_tiles():
    assert gf.shores([(3000, 4000)], 10000) == [(1000, 3000), (4000, 6000)]
    # clipped at the ends, and an island inside another island's shore is removed from it
    assert gf.shores([(500, 1000), (2000, 2600)], 3000) == [(0, 500), (1000, 2000), (2600, 3000)]
    assert gf.tiles([("a", 2500), ("b", 1000)]) == [
        ("a", 0, 1000, "a:0", ".", "."), ("a", 1000, 2000, "a:1000", ".", "."),
        ("a", 2000, 2500, "a:2000", ".", "."), ("b", 0, 1000, "b:0", ".", ".")]


# --- RepeatMasker ---------------------------------------------------------------------

RM_OUT = """   SW   perc perc perc  query      position in query           matching       repeat              position in  repeat
score   div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID

  1320   15.6  6.2  0.9  chr1             11      110 (890)    + Tc1-1_SS     DNA/TcMar-Tc1            1   100  (500)      1
   250   25.0  0.0  0.0  chr1            201      260 (740)    C L2-3_Ssa     LINE/L2               (20)   400    340      2
    30    0.0  0.0  0.0  chr1            301      340 (660)    + (CA)n        Simple_repeat            1    40    (0)      3
   400   10.0  0.0  0.0  chr2             51      150 (850)    + HAL1?        LTR?/ERV1                1   100    (0)      4 *
"""


def test_parse_repeatmasker_out(tmp_path):
    path = tmp_path / "x.out"
    path.write_text(RM_OUT)
    tracks = gf.build_repeat_features(path, [("chr1", 1000), ("chr2", 1000)])
    assert tracks["repeats"][0] == ("chr1", 10, 110, "Tc1-1_SS", "DNA/TcMar-Tc1", "+", 15.6)
    assert tracks["repeats"][1][5] == "-"
    assert [r[3] for r in tracks["transposons"]] == ["Tc1-1_SS", "L2-3_Ssa", "HAL1?"]   # no (CA)n
    assert gf.repeat_summary(tracks["repeats"])["Simple_repeat"] == {"hits": 1, "bp": 40}
    with pytest.raises(ValueError, match="absent from the genome"):
        gf.build_repeat_features(path, [("chr1", 1000)])


# --- mappability ---------------------------------------------------------------------

def test_tile_means_integrates_the_bedgraph():
    starts, ends = np.array([0, 500, 1500]), np.array([500, 1500, 2200])
    vals = np.array([1.0, 0.5, 0.25])
    m = gf.tile_means(starts, ends, vals, 2500)
    # tile 0: 500*1 + 500*.5; tile 1: 500*.5 + 500*.25; tile 2: 200*.25 over 500 bp (rest uncovered)
    assert np.allclose(m, [0.75, 0.375, 0.1])


def test_streamed_tile_means_match_tile_means(tmp_path):
    """Intervals inside one tile, across two, across many, past the sequence end, out of
    order, split over read blocks, and a sequence that is not asked for."""
    rng = np.random.default_rng(1)
    lines, expect = [], {}
    for chrom, n in (("a", 25_000), ("b", 3_333)):
        cuts = np.unique(np.concatenate(([0, n], rng.integers(1, n, 300), [12_000, 18_500])))
        starts, ends = cuts[:-1], cuts[1:]
        keep = rng.random(len(starts)) < 0.8                                    # leave gaps
        starts, ends = starts[keep], ends[keep]
        vals = np.round(rng.random(len(starts)), 4)
        expect[chrom] = gf.tile_means(starts, ends, vals, n)
        lines += [f"{chrom}\t{s}\t{e}\t{v}" for s, e, v in zip(starts, ends, vals, strict=True)]
    lines.insert(5, "zzz\t0\t100\t1.0")
    bg = tmp_path / "m.bedgraph.gz"
    with gzip.open(bg, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    got = gf.bedgraph_tile_means(bg, {"a": 25_000, "b": 3_333}, block=37)
    assert set(got) == {"a", "b"}
    for chrom in expect:
        assert np.allclose(got[chrom], expect[chrom])
    # past the end is clipped; a missing sequence is all zeros
    bg2 = tmp_path / "x.bedgraph"
    bg2.write_text("a\t900\t1300\t1.0\n")
    got = gf.bedgraph_tile_means(bg2, {"a": 1100, "c": 10})
    assert np.allclose(got["a"], [0.1, 1.0]) and np.allclose(got["c"], [0.0])


def test_convert_genome_and_tile_mappability(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1 x\nACGTacgt\n>chr2\nCCGG\n")
    out = tmp_path / "conv.fa"
    assert gf.convert_genome(fa, out) == ["chr1", "chr2"]
    assert out.read_text() == ">chr1_CT\nATGTATGT\n>chr1_GA\nACATACAT\n>chr2_CT\nTTGG\n>chr2_GA\nCCAA\n"
    bg = tmp_path / "m.bedgraph"
    bg.write_text("chr1_CT\t0\t1500\t1\nchr1_GA\t0\t1000\t0.5\nchr1_GA\t1000\t1500\t1\n")
    rows = gf.tile_mappability(bg, [("chr1", 1500), ("chr2", 10)])
    assert rows == [("chr1", 0, 1000, 1.0, 0.5, 0.5), ("chr1", 1000, 1500, 1.0, 1.0, 1.0),
                    ("chr2", 0, 10, 0.0, 0.0, 0.0)]


# --- bundles ---------------------------------------------------------------------------

GCA, GCA_FOLDER = "GCA_300000001.1", "GCA_300000001.1_Pter_1.0"
GCA_PARENT = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/300/000/001/"


@pytest.fixture
def repo_root(tmp_path_factory):
    """The fixture registry plus a third species whose only assembly is unannotated (GCA)."""
    repo = tmp_path_factory.mktemp("repo")
    (repo / "config").mkdir()
    (repo / "data" / "reference").mkdir(parents=True)
    sp = (FIXTURE_CONFIG / "species.yaml").read_text() + (
        '  - key: "piscis_tertius"\n    species: "Piscis tertius"\n    common_name: "third fish"\n'
        '    ncbi_taxid: 1003\n    deposited_names:\n      - "Piscis tertius"\n'
        f'    assemblies:\n      - "{GCA}"\n')
    (repo / "config" / "species.yaml").write_text(sp)
    reg = (FIXTURE_CONFIG / "genome_assemblies.yaml").read_text() + (
        f'  - assembly_id: "Pter_1.0"\n    ncbi_assembly_accession: "{GCA}"\n    genbank_accession: null\n'
        '    species: "Piscis tertius"\n    ncbi_taxid: 1003\n    annotation_release: null\n    default: true\n')
    (repo / "data" / "reference" / "genome_assemblies.yaml").write_text(reg)
    return repo


GENOME = ">s1\n" + _at_rich(2000, 8) + _cg_rich(800, 9) + _at_rich(1200, 10) + "\n>s2\n" + _at_rich(1500, 11) + "\n"


class GenomeOnlyNCBI:
    def __init__(self):
        self.files = {f"{GCA_FOLDER}_genomic.fna.gz": gzip.compress(GENOME.encode(), mtime=0)}
        self.md5 = "".join(f"{hashlib.md5(b).hexdigest()}  ./{n}\n" for n, b in self.files.items())

    def get_text(self, url):
        if url == GCA_PARENT:
            return f'<a href="{GCA_FOLDER}/">{GCA_FOLDER}/</a>'
        if url == f"{GCA_PARENT}{GCA_FOLDER}/md5checksums.txt":
            return self.md5
        raise AssertionError(url)

    def download(self, url, dest):
        dest.write_bytes(self.files[url.rsplit("/", 1)[-1]])


def test_genome_only_bundle(repo_root, tmp_path):
    ncbi = GenomeOnlyNCBI()
    with pytest.raises(ref.ReferenceError, match="no NCBI annotation"):
        ref.plan_bundle(repo_root, GCA, rnaseq=True, get_text=ncbi.get_text)
    d = tmp_path / GCA
    prov = ref.fetch_bundle(repo_root, GCA, dest=d, get_text=ncbi.get_text, download=ncbi.download)
    assert prov["annotated"] is False and prov["annotation_release_matches_registry"] is None
    assert not (d / "genomic.gtf").exists()
    assert prov["feature_counts"] == {"cpg_islands": 1, "cpg_shores": 2, "tiles": 6}
    assert set(prov["feature_rules"]) == {"cpg_islands", "cpg_shores", "tiles"}
    assert ref.check_bundle(d) == []


def test_add_repeats_and_mappability_cli(repo_root, tmp_path, monkeypatch):
    ncbi = GenomeOnlyNCBI()
    monkeypatch.setenv("WHALE_REPO", str(repo_root))
    monkeypatch.setenv("WHALE_REFERENCE", str(tmp_path))
    d = tmp_path / GCA
    res = CliRunner().invoke(main, ["add-repeats", "--assembly", GCA, "--rm-out", str(tmp_path / "none.out"),
                                    "--library", "x"])
    assert res.exit_code != 0
    ref.fetch_bundle(repo_root, GCA, dest=d, get_text=ncbi.get_text, download=ncbi.download)

    rm = tmp_path / "pter.out.gz"
    rm.write_bytes(gzip.compress(RM_OUT.replace("chr1", "s1").replace("chr2", "s2").encode()))
    res = CliRunner().invoke(main, ["add-repeats", "--assembly", GCA, "--rm-out", str(rm),
                                    "--library", "salmonid-test-lib v0"])
    assert res.exit_code == 0, res.output
    assert "3 transposon hits" in res.output
    assert len((d / "features" / "transposons.bed").read_text().splitlines()) == 3

    bg = tmp_path / "pter.bedgraph"
    bg.write_text("s1_CT\t0\t4000\t1\ns1_GA\t0\t4000\t0.25\ns2_CT\t0\t1500\t1\ns2_GA\t0\t1500\t1\n")
    res = CliRunner().invoke(main, ["add-mappability", "--assembly", GCA, "--bedgraph", str(bg),
                                    "--kmer", "100", "--errors", "2"])
    assert res.exit_code == 0, res.output
    assert "6 tiles, 4 (66.7%) with mappability below 0.5" in res.output
    lines = (d / "features" / "tile_mappability.tsv").read_text().splitlines()
    assert lines[0].split("\t")[-1] == "mappability" and len(lines) == 7

    prov = json.loads((d / "reference_provenance.json").read_text())
    assert prov["repeats"]["library"] == "salmonid-test-lib v0"
    assert prov["mappability"] == {"source": "pter.bedgraph", "source_sha256": prov["mappability"]["source_sha256"],
                                   "kmer": 100, "errors": 2}
    assert prov["feature_counts"]["transposons"] == 3 and prov["feature_counts"]["tile_mappability"] == 6
    assert ref.check_bundle(d) == []

    # Re-adding replaces rather than duplicates.
    CliRunner().invoke(main, ["add-repeats", "--assembly", GCA, "--rm-out", str(rm), "--library", "v1"])
    prov = json.loads((d / "reference_provenance.json").read_text())
    assert sum(f["file"] == "features/repeats.bed" for f in prov["files"]) == 1

    # Islands recomputed under changed rules: replaced in place, other tracks kept, bundle still checks.
    (d / "features" / "cpg_islands.bed").write_text("s1\t0\t10\tstale\t.\t.\n")
    prov = json.loads((d / "reference_provenance.json").read_text())
    prov["feature_rules"]["cpg_islands"] = "old rule"
    (d / "reference_provenance.json").write_text(json.dumps(prov))
    res = CliRunner().invoke(main, ["refresh-genome-features", "--assembly", GCA])
    assert res.exit_code == 0, res.output
    assert "CpG islands" in res.output
    prov = json.loads((d / "reference_provenance.json").read_text())
    assert prov["feature_rules"]["cpg_islands"] == gf.GENOME_FEATURE_RULES["cpg_islands"]
    assert prov["genome_features_refreshed"]["bundler_version"] == ref.BUNDLER_VERSION
    assert sum(f["file"] == "features/cpg_islands.bed" for f in prov["files"]) == 1
    assert "stale" not in (d / "features" / "cpg_islands.bed").read_text()
    assert prov["mappability"]["kmer"] == 100 and prov["repeats"]["library"] == "v1"
    assert ref.check_bundle(d) == []
    shutil.rmtree(d)
