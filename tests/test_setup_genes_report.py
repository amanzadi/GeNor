# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""genor setup (component plan and install), genor genes run, and the HTML report."""

import json
import re

import pandas as pd
import pytest

from genor import backends, bundles, refdata
from genor.commands import clump_run, doctor, genes_run, report_build
from genor.errors import GenorError
from genor.lookup import http as H
from genor.mcp_server import to_args

from .test_mcp_and_lookups import _transport

# ---------------------------------------------------------------- setup


def test_setup_plan_counts_shared_items_once(monkeypatch):
    monkeypatch.setattr(backends, "find", lambda *a, **k: None)  # plink2 may be on this machine
    p = bundles.setup(["clump-eur", "clump-eas"])
    names = [i["name"] for i in p["to_install"]]
    assert names == ["plink2", "g1000-eur", "g1000-eas"]          # PLINK 2 once, not per panel
    reg = refdata.registry()
    assert reg["g1000-eur"]["disk"] > 5 * reg["g1000-eur"]["size"]  # the panel unpacks to far more than it downloads
    assert p["total_disk"] == "3.2 GB" and p["ask_user"] and "--yes" in p["next_steps"][0]
    assert "_auto" not in p and "installed" not in p               # a plan installs nothing
    full = bundles.setup()
    assert {c["name"] for c in full["components"]} == set(bundles.COMPONENTS)
    assert full["ask_user"][0]["options"]
    magma = bundles.setup(["magma"])
    assert magma["to_install"] == [] and "cncr.nl" in magma["manual_steps"][0]["how"]
    with pytest.raises(GenorError) as e:
        bundles.setup(["nope"])
    assert e.value.code == "unknown_component"


def test_every_component_names_real_registry_entries():
    for c in bundles.COMPONENTS.values():
        for b in c.get("backends", []):
            backends.entry(b)
        for r in c.get("refdata", []):
            assert refdata.entry(r)["hash"].startswith("sha256:")
    assert set(doctor()["not_yet_usable"]) == {"smr"}
    assert "cojo" in doctor()["blocked_until_setup"]  # gcta is not installed in the test home


def test_setup_installs_only_with_yes(monkeypatch):
    calls = []
    monkeypatch.setattr(refdata, "fetch", lambda n, yes=False, **k: calls.append((n, yes)) or {"path": f"/x/{n}"})
    bundles.setup(["ldsc"])
    assert calls == []
    out = bundles.setup(["ldsc"], yes=True)
    assert calls == [("ldsc-ldscores-eur", True), ("ldsc-weights-eur", True)]
    assert [i["name"] for i in out["installed"]] == ["ldsc-ldscores-eur", "ldsc-weights-eur"]

    def boom(n, yes=False, **k):
        raise ValueError("hash mismatch")

    monkeypatch.setattr(refdata, "fetch", boom)
    with pytest.raises(GenorError) as e:
        bundles.setup(["liftover"], yes=True)
    assert e.value.code == "setup_incomplete" and len(e.value.details["failed"]) == 2


def test_setup_refuses_when_disk_is_short(monkeypatch):
    import shutil
    from collections import namedtuple

    monkeypatch.setattr(shutil, "disk_usage", lambda p: namedtuple("U", "total used free")(10, 9, 1))
    with pytest.raises(GenorError) as e:
        bundles.setup(["ldsc"], yes=True)
    assert e.value.code == "insufficient_disk"


# ---------------------------------------------------------------- genes + report


@pytest.fixture
def gtex(tmp_path, monkeypatch):
    """A three-gene stand-in for the GTEx median TPM table."""
    import gzip

    gct = tmp_path / "gtex.gct.gz"
    with gzip.open(gct, "wt") as f:
        f.write("#1.2\n3\t2\nName\tDescription\tLiver\tWhole Blood\n"
                "ENSG00000169174.10\tPCSK9\t40.5\t0.1\nENSG00000130164.13\tLDLR\t30\t5\n"
                "ENSG00000084674.14\tAPOB\t900\t0\n")
    monkeypatch.setattr(refdata, "is_installed", lambda n: n == "gtex-v8-median-tpm")
    monkeypatch.setattr(refdata, "file_in", lambda n: gct)
    monkeypatch.setattr(refdata, "info_for_manifest", lambda n: {"licence": "test"})


def test_genes_from_symbols_and_report(loaded_pair, gtex, tmp_path, monkeypatch):
    monkeypatch.setattr(H, "TRANSPORT", _transport())
    bmi, _ = loaded_pair
    r = genes_run(tmp_path / "genes", gene=["PCSK9", "LDLR", "APOB"])
    s = r["summary"]
    assert r["status"] == "ok" and s["n_genes"] == 3 and s["network"]["n_edges"] >= 1
    assert s["enrichment"]["n_terms"] >= 1 and s["expression"] == {
        "source": "GTEx v8 median TPM", "n_genes_matched": 3, "n_tissues": 2}
    assert {"enrichment_default_background"} <= {w["code"] for w in r["warnings"]}
    for f in ("genes.tsv", "network.tsv", "enrichment.tsv", "expression.tsv"):
        assert (tmp_path / "genes" / f).exists()
    ann = pd.read_csv(tmp_path / "genes" / "gene_annotations.tsv", sep="\t").set_index("gene")
    assert ann.loc["PCSK9", "name"] == "proprotein convertase subtilisin/kexin type 9"
    assert ann.loc["LDLR", "gene_id"] == "ENSG00000130164" and ann["function"].notna().all()
    assert s["annotations"] == {"n_named": 3, "n_with_function": 3}
    assert "uniprot" in {c["key"] for c in json.loads((tmp_path / "genes" / "manifest.json").read_text())["citations"]}
    assert "PCSK9" in pd.read_csv(tmp_path / "genes" / "enrichment.tsv", sep="\t")["genes"].iloc[0]

    out = report_build([bmi, tmp_path / "genes"], tmp_path / "report.md", title="T </script><b>x")
    page = (tmp_path / "report.html").read_text()
    assert out["n_runs"] == 2 and not re.findall(r"__[A-Z]+__", page)
    for tab in ("overview", "methods", "results", "genes", "network", "pathways", "tissues", "caveats",
                "files", "references"):
        assert f'data-tab="{tab}"' in page and f'id="{tab}"' in page
    assert 'data-viz="network"' in page and 'data-viz="heat"' in page and "Save as PDF" in page
    assert "simulated example data" in page              # the loaded trait is the bundled example
    assert "T </script><b>x" not in page and "T &lt;/script&gt;&lt;b&gt;x" in page
    assert str(tmp_path) not in page                      # no local folder names in a file meant for sharing
    assert str(tmp_path) not in (tmp_path / "report.md").read_text()
    data = json.loads(re.search(r'id="genor-data">(.*?)</script>', page, re.S).group(1))
    g = data["genes"][0]
    assert g["expr"]["genes"] == ["PCSK9", "LDLR", "APOB"] and g["expr"]["tpm"][2] == [900.0, 0.0]
    assert len(g["edges"]) == s["network"]["n_edges"] and g["terms"]
    # the gene table: names, function, top tissues, partners and terms per gene
    genes_tab = page.split('id="genes"')[1].split('id="network"')[0]
    assert "proprotein convertase subtilisin/kexin type 9" in genes_tab and "Liver (40)" in genes_tab
    assert "STRING partners" in genes_tab and "enriched terms" in genes_tab and "not a test of enrichment" in genes_tab
    md = (tmp_path / "report.md").read_text()
    assert "## Findings" in md and "3 user-supplied genes" in md


def test_remote_outage_keeps_the_gene_step(tmp_path, monkeypatch):
    import httpx

    ok = _transport()
    monkeypatch.setattr(H, "TRANSPORT", httpx.MockTransport(
        lambda req: httpx.Response(500) if req.url.host == "biit.cs.ut.ee" else ok.handle_request(req)))
    run = tmp_path / "genes"
    r = genes_run(run, gene=["PCSK9", "LDLR", "APOB"])
    w = {x["code"]: x for x in r["warnings"]}
    assert r["status"] == "ok" and w["enrichment_unavailable"]["severity"] == "serious"
    assert "remote_unavailable" in w["enrichment_unavailable"]["message"] and "network_unavailable" not in w
    assert "enrichment" not in r["summary"] and r["summary"]["network"]["n_edges"] >= 1
    assert not (run / "enrichment.tsv").exists()
    report_build([run], tmp_path / "report.md")                 # the report copes without enrichment.tsv
    assert "No enrichment is available" in (tmp_path / "report.html").read_text()
    monkeypatch.setattr(H, "TRANSPORT", httpx.MockTransport(
        lambda req: httpx.Response(500) if "string-db" in req.url.host else ok.handle_request(req)))
    r = genes_run(tmp_path / "g2", gene=["PCSK9", "LDLR", "APOB"])
    assert r["status"] == "ok" and "network_unavailable" in {x["code"] for x in r["warnings"]} and "network" not in r["summary"]
    report_build([tmp_path / "g2"], tmp_path / "report2.md")
    assert "No network is available" in (tmp_path / "report2.html").read_text()


def test_genes_from_loci_flags_simulated_data(loaded_pair, tmp_path, monkeypatch):
    monkeypatch.setattr(H, "TRANSPORT", _transport())
    bmi, _ = loaded_pair
    clump_run(bmi, tmp_path / "clump", mode="distance")
    r = genes_run(tmp_path / "g", loci=tmp_path / "clump", top=2)
    codes = {w["code"] for w in r["warnings"]}
    assert {"simulated_data", "nearest_gene_mapping", "genes_loci_truncated", "gtex_not_installed"} <= codes
    assert r["summary"]["build"] == "GRCh37" and r["summary"]["n_loci"] == 2
    with pytest.raises(GenorError):
        genes_run(tmp_path / "bad")                       # neither loci nor genes
    assert to_args("genes", {"gene": ["A", "B"], "top": 5}) == ["genes", "run", "--gene", "A", "--gene", "B", "--top", "5"]


def test_report_links_themes_and_cell_types(gtex, tmp_path, monkeypatch):
    from genor.report.html import _cite, gene_url, term_url

    monkeypatch.setattr(H, "TRANSPORT", _transport())
    run = tmp_path / "genes"
    genes_run(run, gene=["PCSK9", "LDLR", "APOB"])
    with (run / "genes.tsv").open("a") as f:
        f.write("\t\n")                                  # a locus with no gene nearby
    # stand-in for the cell-type table another command writes
    (run / "cells.tsv").write_text("gene\tHepatocytes\tT-cells\nPCSK9\t120.5\t0.2\nLDLR\t30\t4\nAPOB\t900\t0\n")
    m = json.loads((run / "manifest.json").read_text())
    m["summary"]["cell_types"] = {"source": "HPA single cell type", "n_genes_matched": 3, "n_cell_types": 2}
    (run / "manifest.json").write_text(json.dumps(m))
    report_build([run], tmp_path / "report.md")
    page = (tmp_path / "report.html").read_text()

    # both themes: favicon, inlined banner recoloured by CSS, a toggle, dark variables kept off the printout
    assert 'rel="icon" href="data:image/svg+xml,' in page and '<svg class="banner"' in page
    assert 'id="theme"' in page and "@media screen{:root[data-theme=dark]" in page and "--bn-nor:#0f766e" in page
    data = json.loads(re.search(r'id="genor-data">(.*?)</script>', page, re.S).group(1))
    g = data["genes"][0]
    assert g["cells"]["cell_types"] == ["Hepatocytes", "T-cells"] and g["cells"]["ntpm"][2] == [900.0, 0.0]
    assert g["expr"]["urls"][0] == "https://gtexportal.org/home/gene/PCSK9"
    assert g["string"].startswith("https://string-db.org/cgi/network?species=9606&identifiers=PCSK9%0dLDLR")
    assert "nan" not in g["string"] and "nan" not in g["links"]
    assert 'data-src="cells"' in page and "not a test of enrichment" in page

    # links are built from escaped values, open in a new tab, and only for ids we recognise
    assert gene_url("PCSK9", "ENSG00000169174.10") == "https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000169174"
    assert gene_url("PCSK9") == "https://www.genenames.org/data/gene-symbol-report/#!/symbol/PCSK9"
    assert gene_url('"><script>') is None and term_url("HPA:0570000") is None
    assert term_url("REAC:R-HSA-174824") == "https://reactome.org/content/detail/R-HSA-174824"
    assert term_url("KEGG:04979") == "https://www.kegg.jp/pathway/hsa04979"
    assert term_url("WP:WP430") == "https://www.wikipathways.org/pathways/WP430.html"
    assert term_url("GO:0042632") == "https://www.ebi.ac.uk/QuickGO/term/GO:0042632"
    cite = _cite("X <b>. Nat Genet 2015. doi:10.1038/ng.3211")
    assert '<a href="https://doi.org/10.1038/ng.3211" target="_blank" rel="noopener">doi:10.1038/ng.3211</a>' in cite
    assert "&lt;b&gt;" in cite and "<b>" not in cite
    # the symbol lookup found the Ensembl ID, so the gene opens its Ensembl page
    assert re.search(r'<td><a href="https://www\.ensembl\.org/[^"]+ENSG00000169174" target="_blank" rel="noopener">PCSK9</a></td>', page)


def test_annotation_outage_keeps_the_gene_step(tmp_path, monkeypatch):
    import httpx

    ok = _transport()
    monkeypatch.setattr(H, "TRANSPORT", httpx.MockTransport(
        lambda req: httpx.Response(500) if "opentargets" in req.url.host else ok.handle_request(req)))
    r = genes_run(tmp_path / "g", gene=["PCSK9", "LDLR", "APOB"])
    w = {x["code"]: x for x in r["warnings"]}
    assert r["status"] == "ok" and w["gene_annotation_unavailable"]["severity"] == "warning"
    assert "Open Targets" in w["gene_annotation_unavailable"]["message"]
    assert r["summary"]["annotations"] == {"n_named": 3, "n_with_function": 0}
    # a run from before gene_annotations.tsv existed still renders
    (tmp_path / "g" / "gene_annotations.tsv").unlink()
    report_build([tmp_path / "g"], tmp_path / "report.md")
    assert "PCSK9" in (tmp_path / "report.html").read_text()
