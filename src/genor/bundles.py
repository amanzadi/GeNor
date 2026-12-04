# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""``genor setup``: choose which tools and reference data to install, with licences and sizes.

A component groups the backends and datasets one kind of analysis needs. Items shared by
several components (the 1000 Genomes panel, PLINK 2) are downloaded and counted once.
Nothing is installed without ``--yes``.
"""

from __future__ import annotations

import shutil
from typing import Any

from genor import backends, refdata
from genor.config import data_dir
from genor.errors import GenorError

# Setup offers European reference data; other ancestries are installed only when the user asks.
# This only orders what setup offers: a trait's ancestry is never defaulted (see guards.check_ancestry).
DEFAULT_ANCESTRY = "EUR"

# name -> title, what it enables, backends, refdata, ancestry (absent: not ancestry-specific)
COMPONENTS: dict[str, dict[str, Any]] = {
    "ldsc": {"title": "LDSC heritability and genetic correlation (EUR)",
             "enables": ["genor ldsc h2", "genor ldsc rg"],
             "refdata": ["ldsc-ldscores-eur", "ldsc-weights-eur"], "ancestry": "EUR"},
    "ldsc-eas": {"title": "LDSC heritability and genetic correlation (EAS)",
                 "enables": ["genor ldsc h2", "genor ldsc rg"],
                 "refdata": ["ldsc-ldscores-eas", "ldsc-weights-eas"], "ancestry": "EAS"},
    # AFR, AMR and SAS share the Pan-UKB archive (UK Biobank in-sample LD scores): installing one installs all
    **{f"ldsc-{a.lower()}": {
        "title": f"LDSC heritability and genetic correlation ({a}; Pan-UKB UK Biobank {p} LD scores"
                 + (", a proxy for SAS" if a != p else "") + "; one 77 MB archive serves AFR, AMR and SAS)",
        "enables": ["genor ldsc h2", "genor ldsc rg"], "refdata": ["ldsc-panukb"], "ancestry": a}
       for a, p in (("AFR", "AFR"), ("AMR", "AMR"), ("SAS", "CSA"))},
    "ldsc-partitioned": {"title": "Partitioned heritability, S-LDSC baselineLD v2.2 (EUR; with the ldsc weights)",
                         "enables": ["genor ldsc partitioned"],
                         "refdata": ["ldsc-baselineld-eur", "ldsc-frq-eur", "ldsc-weights-eur"], "ancestry": "EUR"},
    "ldsc-cts": {"title": "Cell-type enrichment, LDSC-SEG baseline v1.2 (EUR; cell-type LD scores are supplied by the user)",
                 "enables": ["genor ldsc cts"],
                 "refdata": ["ldsc-baseline-eur", "ldsc-weights-eur"], "ancestry": "EUR"},
    "liftover": {"title": "Liftover between GRCh37 and GRCh38",
                 "enables": ["genor sumstats liftover"],
                 "refdata": ["chain-hg19-to-hg38", "chain-hg38-to-hg19"]},
    "clump-eur": {"title": "LD clumping for European-ancestry GWAS (PLINK 2 + 1000 Genomes EUR)",
                  "enables": ["genor clump run", "genor mr run (LD-clumped instruments)",
                              "genor finemap susie", "genor coloc susie (LD for SuSiE-RSS)"],
                  "backends": ["plink2"], "refdata": ["g1000-eur"], "ancestry": "EUR"},
    "clump-eas": {"title": "LD clumping for East-Asian-ancestry GWAS (PLINK 2 + 1000 Genomes EAS)",
                  "enables": ["genor clump run", "genor mr run (LD-clumped instruments)",
                              "genor finemap susie", "genor coloc susie (LD for SuSiE-RSS)"],
                  "backends": ["plink2"], "refdata": ["g1000-eas"], "ancestry": "EAS"},
    # AFR, AMR and SAS share one archive with all five 1000G populations: installing one installs all
    **{f"clump-{a.lower()}": {
        "title": f"LD clumping for {t}-ancestry GWAS (PLINK 2 + 1000 Genomes {a}, from the MRC IEU "
                 "five-population archive: one 1.5 GB download serves AFR, AMR and SAS)",
        "enables": ["genor clump run", "genor mr run (LD-clumped instruments)",
                              "genor finemap susie", "genor coloc susie (LD for SuSiE-RSS)"],
        "backends": ["plink2"], "refdata": ["g1000-ieu"], "ancestry": a}
       for a, t in (("AFR", "African"), ("AMR", "admixed American"), ("SAS", "South-Asian"))},
    "genes": {"title": "Tissue and cell-type expression of mapped genes (GTEx v8, Human Protein Atlas)",
              "enables": ["genor genes run (tissue and cell-type expression in the report)"],
              "refdata": ["gtex-v8-median-tpm", "hpa-single-cell-type"]},
    "pleio": {"title": "condFDR / conjFDR (pleioFDR, EUR; needs about 12 GB RAM)",
              "enables": ["genor pleio run"],
              "backends": ["pleiofdr"], "refdata": ["pleiofdr-template", "pleiofdr-ref-eur"], "ancestry": "EUR"},
    "cojo": {"title": "COJO and mtCOJO (GCTA; run them with a clump-* panel of the GWAS ancestry, mtCOJO also with ldsc)",
             "enables": ["genor cojo run", "genor cojo mt"], "backends": ["gcta"]},
    "r": {"title": "GeNor's private R with GenomicSEM (micromamba + locked conda-forge R in GeNor's own "
                   "directories; no system R used)",
          "enables": ["genor gsem ldsc", "genor gsem model"], "backends": ["micromamba", "r"]},
    "magma": {"title": "MAGMA gene, gene-set and gene-property analysis",
              "enables": ["genor magma gene", "genor magma sets"],
              "backends": ["magma"]},
}

# Pinned binaries GeNor can download but has no command for yet.
NOT_YET_USABLE = {"smr": "SMR/HEIDI is on hold: see the roadmap"}
# `provides` keys in the registries that no genor command uses yet
NOT_YET_METHODS = {"smr", "ld"}


def _size(n: int | None) -> str:
    return refdata.human_size(n) if n is not None else "unknown"


def _item(kind: str, name: str) -> dict[str, Any]:
    if kind == "refdata":
        e = refdata.entry(name)
        return {"kind": kind, "name": name, "licence": e.get("licence", ""), "installed": refdata.is_installed(name),
                "action": "download", "download_bytes": e["size"], "disk_bytes": e.get("disk", e["size"]),
                "source": e["url"]}
    e = backends.entry(name)
    it: dict[str, Any] = {"kind": kind, "name": name, "licence": e["licence"],
                          "installed": backends.find(name) is not None,
                          "download_bytes": 0, "disk_bytes": 0}
    pe = backends._platform_entry(e) if e["mode"] in ("download", "conda") else None
    if pe:
        it.update(action="download", download_bytes=pe.get("size"), disk_bytes=pe.get("disk"),
                  source=pe.get("url") or f"conda-forge packages in r_env/{pe['lock']}; {e['genomicsem_url']}")
    else:  # the user installs it: licence terms, or no pinned build for this platform
        it.update(action="manual", how=e.get("install") or (
            f"No pinned {name} build for {backends.platform_key()}; install it yourself, then: "
            f"genor backend add {name} <path>"))
    return it


def _sum(items: list[dict[str, Any]], key: str) -> int:
    return sum(i[key] or 0 for i in items)


def _check(names: list[str]) -> None:
    unknown = [n for n in names if n not in COMPONENTS]
    if unknown:
        raise GenorError(f"Unknown component(s): {', '.join(unknown)}", code="unknown_component",
                         hint="Components: " + ", ".join(COMPONENTS))


def plan(selected: list[str] | None = None) -> dict[str, Any]:
    """What each component contains and, for ``selected``, the de-duplicated download and disk totals."""
    selected = list(dict.fromkeys(selected or []))
    _check(selected)
    comps, todo = [], {}
    for name, c in COMPONENTS.items():
        items = [_item("backend", b) for b in c.get("backends", [])] + \
                [_item("refdata", r) for r in c.get("refdata", [])]
        missing = [i for i in items if not i["installed"]]
        anc = c.get("ancestry")
        comps.append({"name": name, "title": c["title"], "enables": c["enables"],
                      "ancestry": anc, "default": anc == DEFAULT_ANCESTRY,
                      "installed": not missing,
                      "download": _size(_sum(missing, "download_bytes")),
                      "disk": _size(_sum(missing, "disk_bytes")),
                      "items": [{**{k: v for k, v in i.items() if not k.endswith("_bytes")},
                                 "download": _size(i["download_bytes"]), "disk": _size(i["disk_bytes"])}
                                for i in items]})
        if name in selected:
            todo.update({(i["kind"], i["name"]): i for i in missing})
    # European first, then ancestry-neutral, then other ancestries (installed only on request)
    comps.sort(key=lambda c: (not c["default"], c["ancestry"] is not None))
    free = shutil.disk_usage(data_dir()).free
    out: dict[str, Any] = {
        "status": "ok", "data_dir": str(data_dir()), "free_disk": _size(free), "components": comps,
        "not_yet_usable": [{"name": n, "why": w} for n, w in NOT_YET_USABLE.items()],
        "note": "Sizes count only what is not installed yet. 'download' is what is fetched, 'disk' is what "
                "stays on disk after unpacking. PLINK 2 and each 1000 Genomes panel are stored once, however "
                "many components use them (clump-afr, clump-amr and clump-sas share one archive). Pick the clump panel that matches the GWAS ancestry.",
    }
    if not selected:
        other: dict[str, list[str]] = {}
        for c in comps:
            if c["ancestry"] not in (None, DEFAULT_ANCESTRY) and not c["installed"]:
                other.setdefault(c["ancestry"], []).append(c["name"])
        out["ask_user"] = [{
            "question": "Which GeNor components should I install?",
            "options": [c["name"] for c in comps
                        if c["ancestry"] in (None, DEFAULT_ANCESTRY) and not c["installed"]],
            "why": "Each one downloads tools or reference data under its own licence. Show the user the "
                   "title, licences and sizes of each, and install only what their analysis needs. "
                   "European (EUR) reference data is the default."}]
        # Other ancestries are listed, not offered: install them only when the user asks for one
        # (or their GWAS is of that ancestry). This never sets a trait's ancestry: that is --ancestry.
        out["on_request"] = {
            "ancestries": dict(sorted(other.items())),
            "note": "Do not offer these unprompted. Install one only when the user asks for that ancestry "
                    "or an analysis stops with no_ld_panel_for_ancestry / no_ldscores_for_ancestry."}
        out["next_steps"] = ["genor setup <component> ...        (shows the total for that choice)",
                             "genor setup <component> ... --yes  (installs it)"]
        return out
    items = list(todo.values())
    auto = [i for i in items if i["action"] == "download"]
    out["selected"] = selected
    out["to_install"] = [{"kind": i["kind"], "name": i["name"], "licence": i["licence"],
                          "download": _size(i["download_bytes"]), "disk": _size(i["disk_bytes"])} for i in auto]
    out["manual_steps"] = [{"name": i["name"], "licence": i["licence"], "how": i["how"]}
                           for i in items if i["action"] == "manual"]
    out["total_download"] = _size(_sum(auto, "download_bytes"))
    out["total_disk"] = _size(_sum(auto, "disk_bytes"))
    # an archive sits next to its unpacked copy until it is deleted
    out["_need"] = _sum(auto, "disk_bytes") + max([i["download_bytes"] or 0 for i in auto], default=0)
    out["_auto"] = auto
    if auto:
        out["ask_user"] = [{
            "question": f"Install {len(auto)} item(s): {out['total_download']} to download, "
                        f"{out['total_disk']} on disk in {data_dir()}?",
            "options": ["yes", "no"],
            "why": "Licences: " + "; ".join(f"{i['name']}: {i['licence']}" for i in auto)}]
        out["next_steps"] = [f"genor setup {' '.join(selected)} --yes"]
    return out


def setup(selected: list[str] | None = None, yes: bool = False) -> dict[str, Any]:
    out = plan(selected)
    need, auto = out.pop("_need", 0), out.pop("_auto", [])
    if not selected or not yes:
        return out
    free = shutil.disk_usage(data_dir()).free
    if need > free:
        raise GenorError(f"Not enough disk space in {data_dir()}: about {_size(need)} needed, {_size(free)} free.",
                         code="insufficient_disk",
                         hint="Free some space, choose fewer components, or set GENOR_DATA_DIR to a larger disk.")
    done, failed = [], []
    for i in auto:
        try:
            r = backends.install(i["name"]) if i["kind"] == "backend" else refdata.fetch(i["name"], yes=True)
            done.append({"kind": i["kind"], "name": i["name"], "path": r["path"]})
        except Exception as e:  # noqa: BLE001  one failed download must not stop the others
            failed.append({"kind": i["kind"], "name": i["name"], "error": getattr(e, "message", None) or str(e)})
    if failed:
        raise GenorError(f"{len(failed)} of {len(auto)} item(s) failed to install.", code="setup_incomplete",
                         hint=f"Rerun: genor setup {' '.join(out['selected'])} --yes  (finished items are skipped)",
                         installed=done, failed=failed)
    out = {**out, "components": plan()["components"], "installed": done}
    out.pop("ask_user", None)
    out.pop("next_steps", None)
    out.pop("to_install", None)
    return out
