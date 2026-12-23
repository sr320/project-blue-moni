"""config/species.yaml is the one place the species and their assemblies are named (PLAN.md §4.1)."""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml
from conftest import (
    CHECK,
    FIXTURE_CONFIG,
    LEAD,
    OTHER_LEAD,
    OTHER_SPECIES,
    REPO,
    SPECIES,
    SPECIES_NAME,
    TAXID,
)

from whale import species
from whale.reference import load_assemblies, registry_problems

# Where the source projects' species may be named: the plan and the vendoring log.
ALLOWED = {"PLAN.md", "VENDORED_FROM_RED_WHALE.md", "tests/test_species.py"}
# The species, taxids and assemblies of Red Whale and White Whale, the projects this code was
# copied from. Built from pieces so this file passes its own check.
FOREIGN = re.compile("|".join([
    r"\bgi" + r"gas\b", "Maga" + "llana", "GCF_9638" + "53765", "xbMag" + "Giga",
    "virg" + "inica", "Crasso" + "strea", "GCF_0020" + "22765", "GCF_0534" + "77285",
    "oys" + "ter",
]), re.IGNORECASE)
# Their taxids are bare numbers, so they are not looked for in the run outputs under data/studies/,
# whose byte sizes, counts and positions match them by chance (a 6565-byte M-bias file did).
FOREIGN_TAXID = re.compile(r"\b291" + r"59\b|\b65" + r"65\b")


def _files():
    """Tracked and untracked-but-not-ignored text files."""
    out = subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard"], cwd=REPO,
                         capture_output=True, text=True, check=True).stdout.split("\n")
    return [f for f in out if f and f not in ALLOWED and (REPO / f).is_file()]


def _text(path):
    try:
        return path.read_text()
    except UnicodeDecodeError:
        return None


def test_no_literal_of_the_source_species_is_left():
    hits = []
    for f in _files():
        text = _text(REPO / f)
        run_output = f.startswith("data/studies/")
        for i, line in enumerate((text or "").splitlines(), 1):
            if FOREIGN.search(line) or (not run_output and FOREIGN_TAXID.search(line)):
                hits.append(f"{f}:{i}: {line.strip()[:100]}")
    assert not hits, "\n".join(hits)


def test_the_taxids_and_assemblies_are_written_only_in_their_own_files(real_config):
    """Code, workflows, schemas and site read them; only the registries (and the species tree) hold them.
    Tests and docs may quote them."""
    # config/species_tree.nwk names the species by key: their phylogeny, which species.yaml cannot hold.
    holders = {"config/species.yaml", "config/species_tree.nwk", "data/reference/genome_assemblies.yaml",
               "data/reference/snp_masks.yaml"}
    code = [f for f in _files() if f.startswith(("src/", "workflows/", "modules/", "schemas/", "site/", "config/"))
            and f not in holders and not f.startswith("site/data") and not f.startswith("site/genes/")]
    keys = [e["key"] for e in species.entries(REPO)]
    names = [e["species"] for e in species.entries(REPO)]
    # A study's run config (config/<STUDY_ID>.config) names its species by key, as `whale start-study`
    # writes it: that is how the run finds the assemblies. It may hold the key, never an assembly or name.
    studies = {p.stem for p in (REPO / "registry" / "studies").glob("*.yaml")}
    hits = []
    for f in code:
        text = _text(REPO / f) or ""
        run_config = f.startswith("config/") and f.endswith(".config") and Path(f).stem in studies
        needles = (*species.all_assemblies(REPO), *names, *([] if run_config else keys))
        hits += [f"{f}: {needle}" for needle in needles if needle in text]
    assert not hits, "\n".join(hits)


def test_the_resources_own_species_file_and_assembly_registry_agree(real_config):
    entries = species.entries(REPO)
    assert len(entries) > 1 and len({e["key"] for e in entries}) == len(entries)
    assert registry_problems(REPO) == []
    by_acc = {a["ncbi_assembly_accession"]: a for a in load_assemblies(REPO)}
    for e in entries:
        lead = e["assemblies"][0]
        assert species.assembly_role(lead, REPO) == "lead" and by_acc[lead].get("default") is True
        assert by_acc[lead]["species"] == e["species"] and e["species"] in species.deposited_names(REPO)
        assert all(by_acc[a].get("check") is True for a in e["assemblies"][1:])
    # Several species and none selected: nothing falls back to "the first species".
    with pytest.raises(species.SpeciesError, match="does not say which"):
        species.lead_assembly(REPO)
    assert species.lead_assembly(REPO, entries[1]["key"]) == entries[1]["assemblies"][0]


def test_each_species_has_its_own_assemblies():
    assert [e["key"] for e in species.entries()] == [SPECIES, OTHER_SPECIES]
    # WHALE_SPECIES selects the first fixture species (conftest); the other is named.
    assert species.assemblies() == [LEAD, CHECK] and species.check_assemblies() == [CHECK]
    assert species.assemblies(species=OTHER_SPECIES) == [OTHER_LEAD]
    assert species.check_assemblies(species=OTHER_SPECIES) == []
    assert species.all_assemblies() == [LEAD, CHECK, OTHER_LEAD]
    assert [species.assembly_role(a) for a in (LEAD, CHECK, OTHER_LEAD)] == ["lead", "check", "lead"]
    assert species.assembly_role("GCF_000000001.1") is None
    assert species.for_assembly(OTHER_LEAD)["key"] == OTHER_SPECIES and species.for_assembly("GCF_000000001.1") is None


def test_a_species_is_found_by_key_name_deposited_name_or_taxid():
    for value in (SPECIES, SPECIES_NAME, "Piscis primus borealis", TAXID, int(TAXID), "1011"):
        assert species.find(value)["key"] == SPECIES, value
    assert species.find("Piscis tertius") is None
    assert species.taxids() == {TAXID, "1011"} and species.all_taxids() == {TAXID, "1011", "1002"}
    with pytest.raises(species.SpeciesError, match="not a species"):
        species.entry(species="Piscis tertius")


def test_a_studys_species_comes_from_its_registration_then_its_results(tmp_path, monkeypatch):
    reg = tmp_path / "registry" / "studies"
    reg.mkdir(parents=True)
    (reg / "A2020_X_WGBS.yaml").write_text(yaml.safe_dump({"study_id": "A2020_X_WGBS", "species": "Piscis secundus"}))
    assert species.for_study("A2020_X_WGBS", tmp_path)["key"] == OTHER_SPECIES
    assert species.study_lead("A2020_X_WGBS", tmp_path) == OTHER_LEAD
    # Not registered here, but its results are under an assembly of the second species.
    (tmp_path / "data" / "studies" / "B2021_Y_RRBS" / OTHER_LEAD).mkdir(parents=True)
    assert species.for_study("B2021_Y_RRBS", tmp_path)["key"] == OTHER_SPECIES
    # Neither: the selected species, and an error when none is selected.
    assert species.for_study("C2022_Z_WGBS", tmp_path)["key"] == SPECIES
    monkeypatch.delenv(species.ENV)
    with pytest.raises(species.SpeciesError, match="does not say which"):
        species.for_study("C2022_Z_WGBS", tmp_path)
    (reg / "D2023_W_WGBS.yaml").write_text(yaml.safe_dump({"study_id": "D2023_W_WGBS", "species": "Piscis tertius"}))
    with pytest.raises(species.SpeciesError, match="Piscis tertius"):
        species.for_study("D2023_W_WGBS", tmp_path)


def test_a_species_file_that_repeats_itself_is_refused(tmp_path):
    doc = yaml.safe_load((FIXTURE_CONFIG / "species.yaml").read_text())
    for change, message in (
        (lambda d: d["species"][1].update(assemblies=[LEAD]), "assembly"),
        (lambda d: d["species"][1].update(ncbi_taxid=int(TAXID)), "taxid"),
        (lambda d: d["species"][1].update(key=SPECIES), "twice"),
        (lambda d: d["species"][1].pop("assemblies"), "no `assemblies`"),
    ):
        bad = yaml.safe_load(yaml.safe_dump(doc))
        change(bad)
        path = tmp_path / f"{message.split()[0].strip('`')}.yaml"
        path.write_text(yaml.safe_dump(bad))
        with pytest.raises(species.SpeciesError, match=message):
            species._load(path)


def test_a_registry_that_disagrees_is_reported(tmp_path):
    (tmp_path / "data" / "reference").mkdir(parents=True)
    doc = yaml.safe_load((FIXTURE_CONFIG / "genome_assemblies.yaml").read_text())
    shutil.copy2(FIXTURE_CONFIG / "genome_assemblies.yaml", tmp_path / "data" / "reference" / "genome_assemblies.yaml")
    assert registry_problems(tmp_path) == []
    first = [a for a in doc["assemblies"] if a["species"] == SPECIES_NAME]
    for a in first:      # swap the roles within the first species
        a["default"], a["check"] = bool(a.get("check")), bool(a.get("default"))
    doc["assemblies"][-1]["ncbi_taxid"] = int(TAXID)      # and file the second species' lead under the first's taxid
    (tmp_path / "data" / "reference" / "genome_assemblies.yaml").write_text(yaml.safe_dump(doc))
    problems = registry_problems(tmp_path)
    assert any("lead assembly" in p for p in problems) and any("check: true" in p for p in problems)
    assert any(OTHER_LEAD in p and "taxid" in p for p in problems)


def test_the_autopilot_is_not_here_yet():
    """Left out by Red Whale; it comes back from White Whale before the backlog (PLAN.md §8)."""
    assert not (REPO / "src" / "whale" / "autopilot").exists()
    assert not (REPO / "config" / "autopilot.yaml").exists()
    from click.testing import CliRunner

    from whale.cli import main
    res = CliRunner().invoke(main, ["--help"])
    assert "autopilot" not in res.output and "assemblies" in res.output and "--species" in res.output
