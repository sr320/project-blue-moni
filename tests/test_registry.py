import csv
import re

import yaml

from whale.claims import STUDY_ID_RE
from whale.registry import build_index, load_backlog
from whale.vocab import load_vocab


def test_backlog_rows_use_known_terms(repo_root):
    # A row from the first survey has no chemistry until Phase 1 confirms it (PLAN.md §2).
    rows = load_backlog(repo_root)
    chem = load_vocab(repo_root, "assay_chemistry")
    profiles = load_vocab(repo_root, "compute_profile")
    accessions = [r["accession"] for r in rows]
    assert len(accessions) == len(set(accessions))
    for r in rows:
        assert re.match(r"^PRJ[NED][AB][0-9]+$", r["accession"]), r
        sid = r["suggested_study_id"]
        assert sid == "(name on claim)" or STUDY_ID_RE.match(sid), r
        assert r["chemistry"] == "" or r["chemistry"] in chem, r
        assert r["suggested_profile"] in profiles, r


def test_vocab_files_have_terms(repo_root):
    for path in (repo_root / "registry/controlled_vocabularies").glob("*.yaml"):
        doc = yaml.safe_load(path.read_text())
        assert doc["terms"], path


def test_stage_order_is_increasing(repo_root):
    stages = load_vocab(repo_root, "pipeline_stage")
    orders = [v["order"] for v in stages.values()]
    assert orders == sorted(orders)
    assert len(set(orders)) == len(orders)


def test_build_index(repo_root, tmp_path, filled_study, monkeypatch):
    out = tmp_path / "index.csv"
    build_index(repo_root, out)
    with out.open() as fh:
        header = next(csv.reader(fh))
    assert header[0] == "study_id"


# --- Phase 1: the registry (PLAN.md §7) -----------------------------------------

def test_backlog_and_registrations_agree(repo_root, real_config):
    """Every registered study is in the backlog under its accession, with the backlog's species;
    every backlog row names a species of config/species.yaml, or `mixed` for a deposit that
    spans species and is still to be split (PLAN.md §4.1)."""
    from whale import species
    from whale.registry import load_studies
    from whale.validate import validate_study

    rows = load_backlog(repo_root)
    assert rows and len({r["accession"] for r in rows}) == len(rows)
    keys = {e["key"] for e in species.entries(repo_root)}
    by_acc = {r["accession"]: r for r in rows}
    for r in rows:
        assert r["species"] in keys | {"mixed"}, r["accession"]
        assert r["runs"].isdigit() and float(r["fastq_gb"]) >= 0, r["accession"]
    for sid, s in load_studies(repo_root).items():
        errors, _ = validate_study(s, repo_root, filename_stem=sid)
        assert errors == [], (sid, errors)
        row = by_acc.get(s["accessions"]["bioproject"])
        assert row is not None, f"{sid} is registered but not in registry/backlog.tsv"
        assert row["suggested_study_id"] in (sid, "(name on claim)"), sid
        assert row["species"] in (species.find(s["species"], repo_root)["key"], "mixed"), sid


def test_chemistry_tiers_and_their_flags(repo_root, filled_study):
    from whale.validate import validate_study

    chem = load_vocab(repo_root, "assay_chemistry")
    assert chem["mbd_bs"]["tier"] == "enriched_base_resolution"
    assert chem["epigbs"]["tier"] == "base_resolution" and chem["epigbs"]["deduplicate"] is False
    assert chem["methylrad"]["tier"] == "enrichment"
    assert {v["tier"] for v in chem.values()} == {"base_resolution", "enriched_base_resolution", "enrichment"}

    def errors(chemistry, flags):
        s = {**filled_study, "chemistry": chemistry, "quality_flags": [*filled_study["quality_flags"], *flags]}
        return validate_study(s, repo_root)[0]

    assert any("mbd_enriched" in e for e in errors("mbd_bs", []))
    assert errors("mbd_bs", ["mbd_enriched"]) == []
    assert any("rrbs_subset" in e for e in errors("epigbs", []))
    assert errors("epigbs", ["rrbs_subset"]) == []
    assert any("enrichment_assay" in e for e in errors("methylrad", []))
