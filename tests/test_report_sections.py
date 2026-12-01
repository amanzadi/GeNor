# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""The report's Findings, Methods sequence and Results blocks, read from run manifests."""

from genor.commands import clump_run, coloc_run, finemap_abf, mr_run, report_build
from genor.report.html import _g, findings
from genor.runs import read_manifest


def test_findings_methods_and_results(loaded_pair, tmp_path):
    bmi, mdd = loaded_pair
    clump_run(bmi, tmp_path / "clump", mode="distance")
    mr = mr_run(bmi, mdd, tmp_path / "mr", clump_mode="distance", nboot=50)
    co = coloc_run(bmi, mdd, tmp_path / "coloc", lead="rs796513")
    fm = finemap_abf(bmi, tmp_path / "fm", lead="rs796513")
    dirs = [tmp_path / "coloc", bmi, tmp_path / "mr", mdd, tmp_path / "clump", tmp_path / "fm"]
    report_build(dirs, tmp_path / "report.md")
    page = (tmp_path / "report.html").read_text()

    f = findings([(d, read_manifest(d)) for d in dirs])
    assert [x["section"] for x in f] == ["traits", "traits", "loci", "mr", "finemap", "coloc"]  # pipeline order
    s = mr["summary"]
    lo, hi = s["main_or_95ci"]
    text = next(x["text"] for x in f if x["section"] == "mr")
    assert f"odds ratio of {s['main_or']:.2f} (95% CI {lo:.2f} to {hi:.2f})" in text and "associated with" in text
    assert "causes" not in text and "Sample overlap was not stated" in text
    assert f"PP.H4 = {co['summary']['PP.H4']:.3f}" in next(x["text"] for x in f if x["section"] == "coloc")
    assert fm["summary"]["top_variant"] in next(x["text"] for x in f if x["section"] == "finemap")
    assert {w["code"] for w in next(x for x in f if x["section"] == "mr")["warnings"]} >= {"distance_clumping"}

    overview = page.split('id="overview"')[1].split('id="methods"')[0]
    assert '<ol class="findings">' in overview and 'href="#run2"' in overview
    assert "Not in this report" in overview and "genor ldsc h2 &lt;trait dir&gt;" in overview
    assert "genor mr run" not in overview                       # MR is in this report

    methods = page.split('id="methods"')[1].split('id="results"')[0]
    assert methods.index("Load BMI_sim") < methods.index("Load MDD_sim") < methods.index("Colocalisation")
    assert "Input from" in methods and "Methods summary" in methods and "two-sample Mendelian randomisation" in methods

    results = page.split('id="results"')[1].split('id="caveats"')[0]
    order = [results.index(f'id="sec-{k}"') for k in ("traits", "loci", "mr", "finemap", "coloc")]
    assert order == sorted(order) and 'id="sec-h2"' not in results   # no empty headings
    assert "Sensitivity analyses" in results and "STROBE-MR checklist" in results and "Instrument strength" in results
    assert "Posterior probabilities" in results and "Credible set (" in results and "All summary values" in results
    assert "## Findings" in (tmp_path / "report.md").read_text()


def test_threshold_format():
    assert [_g(x) for x in (5e-8, 1e-4, 0.01, 2.5e-6)] == ["5e-8", "1e-4", "0.01", "2.5e-6"]


def test_outline_per_tab(loaded_pair, tmp_path):
    import re

    bmi, mdd = loaded_pair
    clump_run(bmi, tmp_path / "clump", mode="distance")
    mr_run(bmi, mdd, tmp_path / "mr", clump_mode="distance", nboot=50)
    report_build([mdd, tmp_path / "mr", bmi, tmp_path / "clump"], tmp_path / "report.md")
    page = (tmp_path / "report.html").read_text()

    nav = page.split('<nav class="toc" id="outline"')[1].split("</nav>")[0]
    assert "On this page" in nav and page.index('id="outline"') < page.index("<main>")
    lists = dict(re.findall(r'<ol data-tab="(\w+)">((?:(?!<ol data-tab=).)*)', nav))
    assert {"overview", "methods", "results"} <= set(lists)
    assert not {"files", "references"} & set(lists)                  # tabs without two sections get no outline
    for tab, body in lists.items():
        hrefs = re.findall(r'href="#([^"]+)"', body)
        panel = page.split(f'<section class="panel" id="{tab}">')[1].split("</section>")[0]
        for h in hrefs:                               # every entry points at exactly one element, in its own tab
            assert len(re.findall(rf'\sid="{re.escape(h)}"', page)) == 1 and f'id="{h}"' in panel, h
        positions = [panel.index(f'id="{h}"') for h in hrefs]
        assert positions == sorted(positions)         # entries follow the page's own order
    assert re.findall(r">([^<]+)</a>", lists["overview"]) == ["Findings", "Not in this report", "Decisions left to you"]
    results = re.findall(r">([^<]+)</a>", lists["results"])
    assert results[:2] == ["Traits and QC", "Load MDD_sim"] and "MR BMI_sim → MDD_sim" in results
    assert "Methods summary" in lists["methods"] and "ol-c" not in nav and "data-oc" not in page   # no counts


def test_outline_escapes_user_text():
    from genor.report.html import _o, _outline

    evil = '<img src=x onerror=alert(1)> "q"'
    out = _outline([("results", "Results", f'<h3 id="a"{_o(evil)}>x</h3><h4 id="a2"{_o("Sub", 3)}>z</h4>'
                     f'<h3 id="b"{_o("Second")}>y</h3>'),
                    ("files", "Files", f'<h3 id="only"{_o("Only one")}>x</h3>')])
    assert "<img" not in out and "&lt;img" in out and "&quot;q&quot;" in out
    assert out.index('href="#a"') < out.index('href="#a2"') < out.index('href="#b"')
    assert '<ol><li><a href="#a2">Sub</a></li></ol>' in out     # sub-headings nest one level
    assert 'data-tab="files"' not in out and "#only" not in out  # a tab with one section has no outline
