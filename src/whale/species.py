"""The species, their assemblies and the resource's own name: config/species.yaml.

Everything species-specific is read from that one file (PLAN.md §4.1), so the
code copied from Red Whale holds no taxid, species name or assembly accession
of its own.

The resource covers several species. Each has its own assemblies, lead first:
the lead is what that species' dashboard rows, atlas and paper replication are
built on, every other one is a second-assembly check. Results are kept per
assembly and never mixed, and no assembly belongs to two species.

Which species a call is about is settled in this order:

1. the species it names (a key, a scientific name, a deposited name or a taxid);
2. for a study, the species in its registration, else the species whose
   assembly its committed results are under;
3. the species in the environment variable WHALE_SPECIES (`whale --species`);
4. the only species, when config/species.yaml lists one.

With none of these the call fails: nothing defaults to "the first species".
"""
from __future__ import annotations

import os
from functools import cache
from pathlib import Path

import yaml

from whale.paths import find_repo

SPECIES_FILE = Path("config/species.yaml")
ENV = "WHALE_SPECIES"


class SpeciesError(RuntimeError):
    """config/species.yaml is missing, does not say what it must, or a call did not say which species."""


@cache
def _load(path: Path) -> dict:
    if not path.exists():
        raise SpeciesError(f"{path} is missing; it names the species and their assemblies.")
    doc = yaml.safe_load(path.read_text()) or {}
    for key in ("resource", "repository", "species"):
        if not doc.get(key):
            raise SpeciesError(f"{path} has no `{key}`.")
    if not isinstance(doc["species"], list):
        raise SpeciesError(f"{path}: `species` must be a list, one entry per species.")
    keys, taxids, accessions = set(), set(), set()
    for e in doc["species"]:
        for key in ("key", "species", "ncbi_taxid", "assemblies"):
            if not e.get(key):
                raise SpeciesError(f"{path}: a species entry has no `{key}`: {e.get('key') or e.get('species')!r}")
        own = [str(e["ncbi_taxid"]), *(str(t) for t in e.get("other_taxids") or [])]
        if e["key"] in keys:
            raise SpeciesError(f"{path} lists the species key {e['key']!r} twice.")
        if taxids & set(own) or len(set(own)) != len(own):
            raise SpeciesError(f"{path}: a taxid of {e['key']} is listed twice.")
        if accessions & set(e["assemblies"]) or len(set(e["assemblies"])) != len(e["assemblies"]):
            raise SpeciesError(f"{path}: an assembly of {e['key']} is listed twice.")
        keys.add(e["key"])
        taxids.update(own)
        accessions.update(e["assemblies"])
    return doc


def load_species(repo: Path | None = None) -> dict:
    return _load((Path(repo) if repo else find_repo()).resolve() / SPECIES_FILE)


# --- which species ---------------------------------------------------------------

def entries(repo: Path | None = None) -> list[dict]:
    """Every species of the resource, in the order of config/species.yaml."""
    return list(load_species(repo)["species"])


def _names(e: dict) -> set[str]:
    return {e["key"], e["species"], *(e.get("deposited_names") or [])}


def _taxids(e: dict) -> list[str]:
    return [str(e["ncbi_taxid"]), *(str(t) for t in e.get("other_taxids") or [])]


def find(value, repo: Path | None = None) -> dict | None:
    """The species a key, scientific name, deposited name or taxid names, or None."""
    value = str(value)
    for e in entries(repo):
        if value in _names(e) or value in _taxids(e):
            return e
    return None


def for_assembly(accession: str, repo: Path | None = None) -> dict | None:
    """The species an assembly belongs to, or None for an assembly this resource does not use."""
    return next((e for e in entries(repo) if accession in e["assemblies"]), None)


def selected(repo: Path | None = None) -> dict | None:
    """The species named in WHALE_SPECIES, else the only species, else None."""
    named = os.environ.get(ENV)
    if named:
        e = find(named, repo)
        if e is None:
            raise SpeciesError(f"{ENV}={named!r} is not a species of config/species.yaml: "
                               f"{[x['key'] for x in entries(repo)]}")
        return e
    all_ = entries(repo)
    return all_[0] if len(all_) == 1 else None


def entry(repo: Path | None = None, species: str | dict | None = None) -> dict:
    """One species: the one named, else the selected one. Fails when neither says which."""
    if isinstance(species, dict):
        return species
    if species is not None:
        e = find(species, repo)
        if e is None:
            raise SpeciesError(f"{species!r} is not a species of config/species.yaml: "
                               f"{[x['key'] for x in entries(repo)]}")
        return e
    e = selected(repo)
    if e is None:
        raise SpeciesError("this resource has several species and the call does not say which: pass "
                           f"`whale --species <key>` or set {ENV}. Keys: {[x['key'] for x in entries(repo)]}")
    return e


def for_study(study_id: str, repo: Path | None = None) -> dict:
    """The species of a study: from its registration, else from the assembly its results are
    under, else the selected species."""
    root = (Path(repo) if repo else find_repo()).resolve()
    reg = root / "registry" / "studies" / f"{study_id}.yaml"
    if reg.exists():
        named = (yaml.safe_load(reg.read_text()) or {}).get("species")
        if named:
            e = find(named, repo)
            if e is None:
                raise SpeciesError(f"{reg}: species {named!r} is not one of {deposited_names(repo)} "
                                   "(config/species.yaml)")
            return e
    results = root / "data" / "studies" / study_id
    owners = {e["key"]: e for d in (sorted(results.iterdir()) if results.is_dir() else [])
              if d.is_dir() and (e := for_assembly(d.name, repo))}
    if len(owners) == 1:
        return next(iter(owners.values()))
    if len(owners) > 1:
        raise SpeciesError(f"{results} holds results on assemblies of several species: {sorted(owners)}")
    return entry(repo)


# --- one species' values ---------------------------------------------------------

def taxid(repo: Path | None = None, species: str | dict | None = None) -> str:
    return str(entry(repo, species)["ncbi_taxid"])


def taxids(repo: Path | None = None, species: str | dict | None = None) -> set[str]:
    """Every taxid a run of this species may be deposited under: its own and its `other_taxids`."""
    return set(_taxids(entry(repo, species)))


def all_taxids(repo: Path | None = None) -> set[str]:
    """Every taxid of every species of the resource."""
    return {t for e in entries(repo) for t in _taxids(e)}


def species_name(repo: Path | None = None, species: str | dict | None = None) -> str:
    return entry(repo, species)["species"]


def common_name(repo: Path | None = None, species: str | dict | None = None) -> str | None:
    return entry(repo, species).get("common_name")


def deposited_names(repo: Path | None = None) -> list[str]:
    """Every name a deposit may carry, over all species (the study schema's `species`)."""
    out: list[str] = []
    for e in entries(repo):
        out.extend(n for n in (e.get("deposited_names") or [e["species"]]) if n not in out)
    return out


def assemblies(repo: Path | None = None, species: str | dict | None = None) -> list[str]:
    """The assemblies a dataset of one species is processed on, lead first."""
    return list(entry(repo, species)["assemblies"])


def all_assemblies(repo: Path | None = None) -> list[str]:
    """Every assembly of every species, in the order of config/species.yaml."""
    return [a for e in entries(repo) for a in e["assemblies"]]


def lead_assembly(repo: Path | None = None, species: str | dict | None = None) -> str:
    return assemblies(repo, species)[0]


def check_assemblies(repo: Path | None = None, species: str | dict | None = None) -> list[str]:
    return assemblies(repo, species)[1:]


def study_lead(study_id: str, repo: Path | None = None) -> str:
    """The lead assembly of a study's species."""
    return for_study(study_id, repo)["assemblies"][0]


def assembly_role(accession: str, repo: Path | None = None) -> str | None:
    """'lead' or 'check' within the assembly's own species, or None for an assembly this
    resource does not use."""
    e = for_assembly(accession, repo)
    if e is None:
        return None
    return "lead" if accession == e["assemblies"][0] else "check"


# --- the resource ----------------------------------------------------------------

def resource_name(repo: Path | None = None) -> str:
    return load_species(repo)["resource"]


def group_name(repo: Path | None = None) -> str:
    """What the species have in common, for headings: the group's common name, else its name."""
    doc = load_species(repo)
    return doc.get("group_common_name") or doc.get("group") or ", ".join(e["species"] for e in doc["species"])


def repository_url(repo: Path | None = None) -> str:
    return f"https://github.com/{load_species(repo)['repository']}"
