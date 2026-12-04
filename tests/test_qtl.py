# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""eQTL Catalogue lookups, `qtl fetch` and `genes map`: offline, with a fake pysam.TabixFile and recorded HTTP."""

import json
import re

import httpx
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from genor.commands import coloc_run, genes_map, qtl_fetch, report_build
from genor.errors import GenorError, NeedsUserDecision
from genor.lookup import http as H
from genor.lookup import qtl
from genor.lookup import services as S
from genor.methods.genes import candidates
from genor.runs import Run
from genor.sumstats.load import TraitMeta, open_trait, save_trait

from .test_mcp_and_lookups import FIX, _transport

PCSK9, OTHER = "ENSG00000169174", "ENSG00000162402"


def _line(gene, pos, p, beta, rsid, ref="G", alt="A", chrom="1", se=0.1, ac=60, an=168):
    v = f"chr{chrom}_{pos}_{ref}_{alt}"
    return "\t".join(map(str, [gene, chrom, pos, ref, alt, v, 40, 0.3, p, beta, se, "SNP", ac, an, 0.9, gene, gene, 5.0, rsid]))


class FakeTabix:
    lines: list[str] = []
    opened: list[tuple[str, str]] = []
    contigs = [*map(str, range(1, 23)), "X"]

    def __init__(self, url, index=None):
        if "down" in url:
            raise OSError("could not open")
        FakeTabix.opened.append((url, index))

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def fetch(self, c, s, e):  # tabix: 0-based half-open
        return [x for x in FakeTabix.lines if x.split("\t")[1] == c and s < int(x.split("\t")[2]) <= e]


@pytest.fixture
def online(monkeypatch):
    """Recorded HTTP for every service plus a fake tabix reader. state['ot'] = 500 makes Open Targets fail."""
    state = {"ot": 200, "variants": []}
    base = _transport()

    def handler(req):
        host = req.url.host
        if host == "raw.githubusercontent.com":
            return httpx.Response(200, content=(FIX / "qtl_tabix_paths.tsv").read_bytes())
        if host == "ftp.ebi.ac.uk":
            return httpx.Response(200, content=b"tbi")
        if host == "gtexportal.org":
            if req.url.path.endswith("/reference/gene"):
                return httpx.Response(200, json={"data": [{"gencodeId": "ENSG00000134243.12", "geneSymbol": "SORT1"}]})
            return httpx.Response(200, json={"data": [{"tissueSiteDetailId": "Liver", "snpId": "rs1337247", "variantId":
                                                       "chr1_109160401_C_A_b38", "pos": 109160401, "pValue": 1.6e-5, "nes": 0.45}],
                                             "paging_info": {"totalNumberOfItems": 56}})
        if "opentargets" in host and "variant(" in json.loads(req.content)["query"]:
            vid = json.loads(req.content)["variables"]["id"]
            state["variants"].append(vid)
            if state["ot"] != 200:
                return httpx.Response(state["ot"])
            if not vid.endswith("_G_T"):
                return httpx.Response(200, json={"data": {"variant": None}})
            rows = [{"study": {"id": "GCST1", "traitFromSource": "LDL cholesterol"}, "l2GPredictions": {"rows": [
                {"score": 0.9, "target": {"id": PCSK9, "approvedSymbol": "PCSK9"}},
                {"score": 0.2, "target": {"id": OTHER, "approvedSymbol": "USP24"}}]}},
                {"study": {"id": "GCST2", "traitFromSource": "CAD"}, "l2GPredictions": {"rows": [
                    {"score": 0.5, "target": {"id": PCSK9, "approvedSymbol": "PCSK9"}}]}}]
            return httpx.Response(200, json={"data": {"variant": {"id": vid, "rsIds": [], "credibleSets": {"count": 2, "rows": rows}}}})
        return base.handler(req)

    monkeypatch.setattr(H, "TRANSPORT", httpx.MockTransport(handler))
    monkeypatch.setattr("pysam.TabixFile", FakeTabix)
    FakeTabix.lines, FakeTabix.opened = [], []
    return state


# ---------------------------------------------------------------- dataset table and region queries


def test_datasets_filters_and_cache(online, tmp_path):
    ds = qtl.datasets()
    assert [d["dataset_id"] for d in ds] == ["QTD000001", "QTD000002", "QTD000116"]
    assert ds[0]["url"] == "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000001/QTD000001.all.tsv.gz"
    assert [d["dataset_id"] for d in qtl.datasets(study="gtex")] == ["QTD000116"]
    assert [d["dataset_id"] for d in qtl.datasets(tissue="MACROPHAGE", method="ge")] == ["QTD000001"]
    H.TRANSPORT = httpx.MockTransport(lambda r: httpx.Response(500))  # served from the cache now
    assert len(qtl.datasets()) == 3
    with pytest.raises(GenorError) as e:
        qtl.datasets(refresh=True)
    assert e.value.code == "remote_unavailable"
    with pytest.raises(GenorError) as e:
        qtl.dataset("QTD999999")
    assert e.value.code == "unknown_dataset"


def test_region_columns_gene_filter_and_index_cache(online, tmp_path):
    FakeTabix.lines = [_line(PCSK9, 100, 1e-6, -0.3, "rs1"), _line(OTHER, 100, 0.2, 0.1, "NA", ac=84),
                       _line(PCSK9, 5000, 0.5, 0.0, "rs2"), _line(PCSK9, 90, 0.5, 0.0, "rs0", chrom="X")]
    df = qtl.region("QTD000001", "1", 50, 200)
    assert len(df) == 2 and list(df.columns) == qtl.OUT_COLUMNS
    a = df[df["gene_id"] == PCSK9].iloc[0]
    assert (a["variant_id"], a["effect_allele"], a["other_allele"], a["standard_error"]) == ("rs1", "A", "G", 0.1)
    assert a["effect_allele_frequency"] == pytest.approx(60 / 168) and a["n"] == 84   # ac/an, an/2
    assert df[df["gene_id"] == OTHER].iloc[0]["variant_id"] == "chr1_100_G_A"          # no rsID: the variant string
    assert list(qtl.region("QTD000001", "chr1", 50, 200, gene=PCSK9)["variant_id"]) == ["rs1"]
    assert list(qtl.region("QTD000001", "1", 50, 200, variant="rs1")["gene_id"]) == [PCSK9]
    assert qtl.region("QTD000001", "23", 80, 100)["chromosome"].iloc[0] == "23"      # GeNor codes X as 23
    assert qtl.region("QTD000001", "1", 3000, 4000).empty
    url, idx = FakeTabix.opened[0]
    assert idx.startswith(str(qtl._dir())) and idx.endswith("QTD000001.all.tsv.gz.tbi")  # never the current directory
    assert len(list((qtl._dir() / "tbi").iterdir())) == 1                                # downloaded once


def test_region_errors(online, monkeypatch):
    with pytest.raises(GenorError) as e:
        qtl.region("QTD000001", "1", 1, 2_000_000)
    assert e.value.code == "region_too_large" and "locus" in e.value.hint
    monkeypatch.setattr(qtl, "dataset", lambda i: {"url": "https://ftp.ebi.ac.uk/down/x.gz"})   # the fake reader refuses it
    with pytest.raises(GenorError) as e:
        qtl.region("QTD000001", "1", 1, 100)
    assert e.value.code == "remote_unavailable"


def test_lookup_variant_and_lift(online, monkeypatch):
    FakeTabix.lines = [_line(PCSK9, 55039974, 1e-8, 0.5, "rs11591147", ref="G", alt="T")]
    r = qtl.lookup("QTD000001", variant="rs11591147")                       # rsID -> GRCh38 position from VEP
    assert r["n_rows"] == 1 and r["rows"][0]["gene_id"] == PCSK9 and r["region_grch38"] == "1:55039974-55039974"
    monkeypatch.setattr(qtl, "lift38", lambda c, p: (c, p + 10))
    r = qtl.lookup("QTD000001", region_="1:55039964-55039964", build="GRCh37")
    assert r["n_rows"] == 1 and r["region_grch38"] == "1:55039974-55039974"
    with pytest.raises(NeedsUserDecision):                                  # the build is never assumed
        qtl.lookup("QTD000001", region_="1:55039964-55039964")
    with pytest.raises(GenorError):
        qtl.lookup("QTD000001")


def test_gtex_portal_lookup(online):
    r = S.gtex_eqtls("SORT1")
    assert r["gene_id"] == "ENSG00000134243.12" and r["eqtls"][0]["tissue"] == "Liver" and "first 1 of 56" in r["note"]
    with pytest.raises(GenorError):
        S.gtex_eqtls("SORT1", dataset="gtex_v7")


# ---------------------------------------------------------------- qtl fetch -> coloc


def _gwas(path, pos, build="GRCh38", seed=1):
    rng = np.random.default_rng(seed)
    n = len(pos)
    beta = 0.3 * np.exp(-(((np.arange(n) - n / 2) / 20) ** 2)) + rng.normal(0, 0.01, n)
    z = beta / 0.05
    d = pd.DataFrame({"variant_id": [f"rs{i}" for i in range(n)], "chromosome": "1", "base_pair_location": pos,
                      "effect_allele": "A", "other_allele": "G", "beta": beta, "standard_error": 0.05,
                      "p_value": 2 * stats.norm.sf(abs(z)), "z": z, "n": 50000.0, "effect_allele_frequency": 0.3})
    save_trait(d, TraitMeta(trait="GWAS", build=build, ancestry="EUR", n=50000), path)
    return path


def _eqtl_lines(pos, gene=PCSK9):
    n = len(pos)
    out = []
    for i, p in enumerate(pos):
        beta = 0.8 * np.exp(-(((i - n / 2) / 20) ** 2)) + 0.01 * np.sin(i)
        out.append(_line(gene, p, 2 * stats.norm.sf(abs(beta / 0.1)), beta, f"rs{i}"))
    return out


def test_qtl_fetch_loads_and_runs_through_coloc(online, tmp_path):
    pos = list(range(55_000_000, 55_020_000, 100))
    FakeTabix.lines = _eqtl_lines(pos) + _eqtl_lines(pos, OTHER)
    r = qtl_fetch(tmp_path / "q", dataset="QTD000001", gene=PCSK9, region="1:55000000-55020000", build="GRCh38",
                  ancestry="EUR")
    assert r["status"] == "ok" and r["summary"]["n_variants"] == len(pos) and r["summary"]["gene_id"] == PCSK9
    df, meta = open_trait(tmp_path / "q")
    assert (meta.build, meta.ancestry, meta.trait_type, meta.n) == ("GRCh38", "EUR", "quantitative", 84.0)
    assert set(df["effect_allele"]) == {"A"} and df["variant_id"].str.startswith("rs").all()
    m = json.loads((tmp_path / "q" / "manifest.json").read_text())
    assert "eqtl-catalogue" in {c["key"] for c in m["citations"]} and m["inputs"][0]["path"].endswith("QTD000001.all.tsv.gz")
    gwas = _gwas(tmp_path / "gwas", pos)
    c = coloc_run(gwas, tmp_path / "q", tmp_path / "coloc", region="1:55000000-55020000")
    assert c["status"] == "ok" and c["summary"]["PP.H4"] > 0.8


def test_qtl_fetch_lifts_grch37_and_hints_on_build_mismatch(online, tmp_path, monkeypatch):
    pos = list(range(55_000_000, 55_020_000, 100))
    FakeTabix.lines = _eqtl_lines(pos)
    monkeypatch.setattr(qtl, "lift38", lambda c, p: (c, p + 1000))
    r = qtl_fetch(tmp_path / "q", dataset="QTD000001", gene=PCSK9, region="1:54999000-55019000", build="GRCh37",
                  ancestry="EUR")
    assert r["summary"]["region_grch38"] == "1:55000000-55020000"
    assert "qtl_region_lifted" in {w["code"] for w in r["warnings"]}
    gwas37 = _gwas(tmp_path / "g37", pos, build="GRCh37")
    with pytest.raises(GenorError) as e:
        coloc_run(gwas37, tmp_path / "q", tmp_path / "c", region="1:55000000-55020000")
    assert e.value.code == "build_mismatch" and "genor sumstats liftover" in e.value.hint


def test_qtl_fetch_error_paths(online, tmp_path):
    FakeTabix.lines = _eqtl_lines(list(range(55_000_000, 55_001_000, 100)), OTHER)
    kw = dict(dataset="QTD000001", gene=PCSK9, region="1:55000000-55001000")
    with pytest.raises(NeedsUserDecision) as e:                    # ancestry is not in the table: ask, never guess
        qtl_fetch(tmp_path / "a", build="GRCh38", **kw)
    assert "ancestry" in e.value.question
    with pytest.raises(NeedsUserDecision):                         # nor the build of the region
        qtl_fetch(tmp_path / "b", ancestry="EUR", **kw)
    with pytest.raises(GenorError) as e:
        qtl_fetch(tmp_path / "c", build="GRCh38", ancestry="EUR", **kw)
    assert e.value.code == "qtl_gene_not_in_region"
    r = qtl_fetch(tmp_path / "e", build="GRCh38", ancestry="EUR", **{**kw, "gene": OTHER})
    assert r["status"] == "ok" and "qtl_few_variants" in {w["code"] for w in r["warnings"]}
    extra = _line(OTHER, 55000050, 0.3, 0.1, "rs_x")
    FakeTabix.lines.append("ENST1" + extra[len(OTHER):])                  # a second molecular trait of OTHER
    with pytest.raises(GenorError) as e:
        qtl_fetch(tmp_path / "d", build="GRCh38", ancestry="EUR", **{**kw, "dataset": "QTD000002", "gene": OTHER})
    assert e.value.code == "qtl_not_gene_level"


# ---------------------------------------------------------------- genes map

IDX, NEAR = "rs11591147", 55039974


def _locus(tmp_path, build="GRCh38"):
    """A GWAS trait, a clump run with one index variant (rs11591147, G/T), and helpers to add fine-mapping runs."""
    ids = [IDX, "rsA", "rsB", "rsC"]
    d = pd.DataFrame({"variant_id": ids, "chromosome": "1", "base_pair_location": [NEAR, NEAR + 50, NEAR + 90, NEAR + 200],
                      "effect_allele": "T", "other_allele": "G", "beta": [0.2, 0.1, 0.05, 0.01],
                      "standard_error": 0.02, "p_value": [1e-20, 1e-15, 1e-8, 0.5], "z": 10.0, "n": 1e5,
                      "effect_allele_frequency": 0.3})
    trait = tmp_path / "gwas"
    save_trait(d, TraitMeta(trait="LDL", build=build, ancestry="EUR", n=1e5), trait)
    with Run("clump", tmp_path / "clump", {}) as run:
        run.add_input(trait / "sumstats.parquet", "sumstats")
        d.head(1).to_csv(run.path("index_variants.tsv"), sep="\t", index=False)
    return trait, tmp_path / "clump"


def _finemap(tmp_path, trait, kind):
    with Run(f"finemap.{kind}", tmp_path / kind, {}) as run:
        run.add_input(trait / "sumstats.parquet", "sumstats")
        run.summary = {"region": "1:55000000-55100000", "credible_set_level": 0.95}
        v = pd.DataFrame({"variant_id": [IDX, "rsA", "rsB", "rsC"], "chromosome": "1",
                          "base_pair_location": [NEAR, NEAR + 50, NEAR + 90, NEAR + 200]})
        if kind == "susie":
            v.assign(pip=[0.6, 0.3, 0.01, 0.0], cs=["L1", "L1", None, None]).to_csv(run.path("susie_variants.tsv"), sep="\t", index=False)
        else:
            v.assign(PP=[0.6, 0.3, 0.08, 0.02]).to_csv(run.path("finemap.tsv"), sep="\t", index=False)
    return tmp_path / kind


def test_candidates_susie_abf_or_index_only(tmp_path):
    trait, clump = _locus(tmp_path)
    locus = pd.read_csv(clump / "index_variants.tsv", sep="\t").iloc[0]
    from genor.runs import read_manifest

    susie, abf = _finemap(tmp_path, trait, "susie"), _finemap(tmp_path, trait, "abf")
    runs = lambda *ds: [(d, read_manifest(d)) for d in ds]  # noqa: E731
    c, src = candidates(locus, runs(abf, susie))                  # SuSiE wins over ABF
    assert src == "susie" and list(c["variant_id"]) == [IDX, "rsA"]
    c, src = candidates(locus, runs(abf))                         # smallest set reaching 95%: 0.6 + 0.3 + 0.08
    assert src == "abf" and list(c["variant_id"]) == [IDX, "rsA", "rsB"]
    c, src = candidates(locus, [])
    assert src == "index_variant" and list(c["variant_id"]) == [IDX]
    far = locus.copy()
    far["base_pair_location"] = 9_000_000                         # outside the fine-mapped region
    assert candidates(far, runs(susie, abf))[1] == "index_variant"


def _tabix_for_locus():
    FakeTabix.lines = [_line(PCSK9, NEAR, 1e-8, 0.5, IDX, ref="G", alt="T"), _line(OTHER, NEAR, 0.4, 0.1, IDX, ref="G", alt="T")]


def test_genes_map_merges_evidence(online, tmp_path):
    trait, clump = _locus(tmp_path)
    _tabix_for_locus()
    r = genes_map(tmp_path / "gm", loci=clump, finemap=[_finemap(tmp_path, trait, "susie")], qtl_dataset=["QTD000001"])
    assert r["status"] == "ok"
    t = pd.read_csv(tmp_path / "gm" / "gene_map.tsv", sep="\t")
    p = t[t["gene"] == "PCSK9"].iloc[0]
    assert p["n_evidence"] == 4 and p["nearest"] and p["distance_bp"] == 0
    assert p["coding_consequence"] == "missense_variant" and p["coding_variant"] == IDX
    assert p["l2g_score"] == 0.9 and p["l2g_study"] == "GCST1" and p["l2g_trait"] == "LDL cholesterol"
    assert p["eqtl_best_p"] == pytest.approx(1e-8) and p["eqtl_best_dataset"] == "QTD000001" and p["eqtl_direction"] == "same"
    assert p["candidate_source"] == "susie" and p["n_candidates"] == 2
    u = t[t["gene_id"] == OTHER].iloc[0]                       # L2G only: the eQTL p is above the threshold
    assert u["gene"] == "USP24" and u["n_evidence"] == 1 and pd.isna(u["eqtl_best_p"])
    assert list(t["n_evidence"]) == sorted(t["n_evidence"], reverse=True)
    assert "1_55039974_G_T" in online["variants"]
    m = json.loads((tmp_path / "gm" / "manifest.json").read_text())
    assert {"ensembl", "ensembl-vep", "opentargets", "eqtl-catalogue"} <= {c["key"] for c in m["citations"]}
    codes = {w["code"] for w in r["warnings"]}
    assert {"genes_map_eqtl_not_colocalisation", "genes_map_l2g_any_trait", "nearest_gene_mapping"} <= codes
    assert r["summary"]["loci"][0]["top"][0] == {"gene": "PCSK9", "n_evidence": 4}


def test_genes_map_eqtl_direction_opposite_and_unaligned(online, tmp_path):
    trait, clump = _locus(tmp_path)
    FakeTabix.lines = [_line(PCSK9, NEAR, 1e-8, -0.5, IDX, ref="G", alt="T")]
    r = genes_map(tmp_path / "gm", loci=clump, qtl_dataset=["QTD000001"])
    p = pd.read_csv(tmp_path / "gm" / "gene_map.tsv", sep="\t").query("gene == 'PCSK9'").iloc[0]
    assert p["eqtl_direction"] == "opposite" and p["candidate_source"] == "index_variant"
    FakeTabix.lines = [_line(PCSK9, NEAR, 1e-8, 0.5, IDX, ref="C", alt="G")]  # alleles incompatible with the GWAS (T/G)
    r = genes_map(tmp_path / "gm2", loci=clump, qtl_dataset=["QTD000001"])
    assert "genes_map_eqtl_unaligned" in {w["code"] for w in r["warnings"]}
    assert pd.read_csv(tmp_path / "gm2" / "gene_map.tsv", sep="\t").query("gene == 'PCSK9'").iloc[0]["n_evidence"] == 3


def test_genes_map_service_failure_is_a_warning(online, tmp_path):
    trait, clump = _locus(tmp_path)
    _tabix_for_locus()
    online["ot"] = 500
    r = genes_map(tmp_path / "gm", loci=clump, qtl_dataset=["QTD000001"])
    assert r["status"] == "ok"
    w = next(x for x in r["warnings"] if x["code"] == "genes_map_lookup_failed")
    assert w["details"]["service"] == "Open Targets" and "remote_unavailable" in w["message"]
    p = pd.read_csv(tmp_path / "gm" / "gene_map.tsv", sep="\t").query("gene == 'PCSK9'").iloc[0]
    assert p["n_evidence"] == 3 and pd.isna(p["l2g_score"])           # nearest, consequence, eQTL
    assert r["summary"]["lookup_failures"] == {"Open Targets": 1}


def test_genes_map_lifts_grch37_positions(online, tmp_path, monkeypatch):
    trait, clump = _locus(tmp_path, build="GRCh37")
    monkeypatch.setattr(qtl, "lift38", lambda c, p: (c.astype(str), p + 1000))
    r = genes_map(tmp_path / "gm", loci=clump)
    assert "genes_map_lifted" in {w["code"] for w in r["warnings"]}
    assert online["variants"] == [f"1_{NEAR + 1000}_G_T"]            # Open Targets is asked in GRCh38


def test_genes_map_rejects_other_trait_and_non_finemap(online, tmp_path):
    trait, clump = _locus(tmp_path)
    other = _gwas(tmp_path / "other", list(range(1000, 1400, 100)))
    with pytest.raises(GenorError) as e:
        genes_map(tmp_path / "g1", loci=clump, finemap=[_finemap(tmp_path, other, "abf")])
    assert e.value.code == "finemap_trait_mismatch"
    with pytest.raises(GenorError) as e:
        genes_map(tmp_path / "g2", loci=clump, finemap=[clump])
    assert e.value.code == "bad_param"


def test_genes_map_report_section(online, tmp_path):
    trait, clump = _locus(tmp_path)
    _tabix_for_locus()
    genes_map(tmp_path / "gm", loci=clump, qtl_dataset=["QTD000001"])
    report_build([tmp_path / "gm"], tmp_path / "report.md")
    page = (tmp_path / "report.html").read_text()
    assert "Gene mapping of 1 loci" in page and "does not identify the causal gene" in page and "USP24" in page
    assert not re.findall(r"__[A-Z]+__", page)


@pytest.mark.live
def test_live_eqtl_catalogue_region():
    """Nightly: the table and a small tabix region of the real eQTL Catalogue still have the expected shape."""
    ds = qtl.datasets(refresh=True)
    assert len(ds) > 700 and any(d["study"] == "GTEx" for d in ds)
    df = qtl.region("QTD000001", "19", 1_000_000, 1_010_000)
    assert len(df) > 100 and df["p_value"].between(0, 1).all() and df["n"].median() == 84
    assert (df["chromosome"] == "19").all() and df["gene_id"].str.startswith("ENSG").all()
