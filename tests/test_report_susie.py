# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""SuSiE fine-mapping and coloc-SuSiE in the report: Findings, Results blocks, Methods, outline, Markdown."""

import re

from genor.commands import coloc_susie, finemap_susie, report_build
from genor.report.html import findings
from genor.runs import read_manifest

from .test_susie_command import golden_trait  # noqa: F401  (fixture: golden region, LD from the fixture)

REGION = "1:1-2000000"


def _page(dirs, tmp_path):
    report_build(dirs, tmp_path / "report.md")
    return (tmp_path / "report.html").read_text(), (tmp_path / "report.md").read_text()


def test_susie_and_coloc_susie_in_report(golden_trait, tmp_path):  # noqa: F811
    e, write = golden_trait
    t1, t2 = write("T<i>1", e["z1"], e["n"]), write("T2", e["z2"], e["n"])
    fm = finemap_susie(t1, tmp_path / "fm", region=REGION)
    co = coloc_susie(t1, t2, tmp_path / "co", region=REGION)
    dirs = [tmp_path / "co", t1, tmp_path / "fm", t2]
    page, md = _page(dirs, tmp_path)

    f = findings([(d, read_manifest(d)) for d in dirs])
    assert [x["section"] for x in f] == ["traits", "traits", "finemap", "coloc"]
    s = fm["summary"]
    text = next(x["text"] for x in f if x["section"] == "finemap")
    assert f"{s['n_credible_sets']} credible sets" in text and "consistent with" in text and "not reliable" not in text
    assert f"{s['n_matched']} of {s['n_variants_region']} variants" in text
    for c in s["credible_sets"]:
        assert (f"{c['cs']} holds {c['size']} variant" in text and f"purity {c['min_abs_corr']:.2f}" in text
                and f"lead {c['lead_variant']}, PIP {c['lead_pip']:.2f}" in text)
    cs = co["summary"]
    best = max(cs["pairs"], key=lambda p: p["PP.H4"])
    ctext = next(x["text"] for x in f if x["section"] == "coloc")
    assert f"tested {cs['n_pairs']} credible-set pairs" in ctext and f"PP.H4 = {best['PP.H4']:.3f}" in ctext
    assert f"{best['cs1']} of T<i>1 × {best['cs2']} of T2" in ctext
    assert "SuSiE fine-mapping" in md.split("## Findings")[1]            # the Markdown report carries the sentences

    overview = page.split('id="overview"')[1].split('id="methods"')[0]
    assert "Fine-mapping with SuSiE" not in overview and "Colocalisation with SuSiE" not in overview  # both were run
    assert "genor finemap abf &lt;trait dir&gt;" in overview and "Fine-mapping with ABF" in overview
    results = page.split('id="results"')[1].split('id="caveats"')[0]
    assert results.index('id="sec-finemap"') < results.index('id="sec-coloc"')
    for needle in ("Credible sets", "Per-variant results", "LD diagnostics", "Credible-set pairs", "PP.H4", "All summary values"):
        assert needle in results, needle
    assert re.search(r"<details><summary>LD diagnostics</summary>", results)        # collapsed
    assert "<img" in results and "locus plot" in results
    methods = page.split('id="methods"')[1].split('id="results"')[0]
    assert "SuSiE fine-mapping" in methods and "coloc-SuSiE" in methods and "Input from" in methods
    assert "fine-mapped with SuSiE-RSS" in methods and "coloc-SuSiE (p1" in methods      # methods summary
    outline = page.split('<nav class="toc" id="outline"')[1].split("</nav>")[0]
    assert "SuSiE fine-mapping" in outline and "coloc-SuSiE" in outline and "Fine-mapping" in outline
    # user-derived text is escaped everywhere
    assert "T<i>1" not in page.replace("T&lt;i&gt;1", "")
    assert "T&lt;i&gt;1" in page


def test_unreliable_and_empty_susie_findings(golden_trait, tmp_path):  # noqa: F811
    e, write = golden_trait
    bad, null, ok = write("TF", e["zflip"], e["n"]), write("T0", e["z0"], e["n"]), write("T1", e["z1"], e["n"])
    finemap_susie(bad, tmp_path / "bad", region=REGION)
    coloc_susie(ok, null, tmp_path / "co0", region=REGION)
    coloc_susie(bad, ok, tmp_path / "cob", region=REGION)
    _, md = _page([tmp_path / "bad", tmp_path / "co0", tmp_path / "cob"], tmp_path)
    f = findings([(d, read_manifest(d)) for d in (tmp_path / "bad", tmp_path / "co0", tmp_path / "cob")])
    by = [x["text"] for x in f]
    assert "not reliable" in by[0] and "consistent with" not in by[0]
    assert {w["code"] for w in f[0]["warnings"]} >= {"ld_mismatch_suspected", "susie_not_converged"}
    assert "no credible-set pair to test, because T0 had no credible set" in by[1] and "not reliable" not in by[1]
    assert "not reliable" in by[2]
    assert "[serious] `ld_mismatch_suspected`" in md


def test_absent_susie_listed_with_command(loaded_pair, tmp_path):
    from genor.commands import finemap_abf

    bmi, mdd = loaded_pair
    finemap_abf(bmi, tmp_path / "fm", lead="rs796513")
    page, _ = _page([bmi, tmp_path / "fm"], tmp_path)
    overview = page.split('id="overview"')[1].split('id="methods"')[0]
    assert "Fine-mapping with SuSiE" in overview and "genor finemap susie &lt;trait dir&gt;" in overview
    assert "Colocalisation with SuSiE" in overview and "genor coloc susie" in overview
    assert "Fine-mapping with ABF" not in overview


def test_caveat_codes_break_only_at_underscores(golden_trait, tmp_path):  # noqa: F811
    e, write = golden_trait
    finemap_susie(write("TF", e["zflip"], e["n"]), tmp_path / "bad", region=REGION)
    page, _ = _page([tmp_path / "bad"], tmp_path)
    assert "<code class='wc'>susie_<wbr>not_<wbr>converged</code>" in page
    assert "code.wc{overflow-wrap:normal}" in page
