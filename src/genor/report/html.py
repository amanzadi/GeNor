# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""The HTML report: one self-contained file with tabs, embedded figures and tables,
and interactive gene network / pathway / tissue views drawn from ``genor genes run``.

Everything shown is read from the run directories; nothing is computed here.
"""

from __future__ import annotations

import base64
import html
import json
import os
import re
from collections.abc import Callable
from importlib import resources
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pandas as pd

from genor import RESEARCH_USE_NOTICE, __version__
from genor.runs import _jsonable

MAX_ROWS = 200
SEVERITY = {"serious": "▲", "warning": "●", "info": "○"}

DESCRIBE = {
    "sumstats.load": "Load, standardise and quality-control one GWAS summary statistics file.",
    "sumstats.liftover": "Convert variant positions between genome builds with UCSC chain files.",
    "meta": "Meta-analysis of several GWAS of one trait.",
    "ldsc.h2": "SNP heritability by LD score regression.",
    "ldsc.rg": "Genetic correlation between two traits by cross-trait LD score regression.",
    "clump": "Group associated variants into independent loci.",
    "mr": "Two-sample Mendelian randomisation with sensitivity analyses.",
    "pleio.condfdr": "Conditional false discovery rate (pleioFDR).",
    "pleio.conjfdr": "Conjunctional false discovery rate (pleioFDR).",
    "finemap.abf": "Fine-mapping of one region with approximate Bayes factors (one causal variant assumed).",
    "coloc.abf": "Colocalisation of two traits in one region (coloc ABF).",
    "magma.gene": "Gene-based association with MAGMA.",
    "magma.sets": "Gene-set or gene-property analysis with MAGMA.",
    "genes": "Genes at the loci (nearest protein-coding gene, Ensembl), their STRING interaction network, "
             "g:Profiler enrichment and GTEx tissue expression.",
}

e = html.escape

# ------------------------------------------------------------------ links to source records
# Each pattern was checked against the live site with a real record. Unknown ids stay plain text.
GTEX = "https://gtexportal.org/home/gene/{}"
HPA_SEARCH = "https://www.proteinatlas.org/search/{}"
TERM_URLS = [
    (re.compile(r"GO:\d{7}"), lambda m: f"https://www.ebi.ac.uk/QuickGO/term/{m.group(0)}"),
    (re.compile(r"REAC:(R-HSA-\d+)"), lambda m: f"https://reactome.org/content/detail/{m.group(1)}"),
    (re.compile(r"KEGG:(\d{5})"), lambda m: f"https://www.kegg.jp/pathway/hsa{m.group(1)}"),
    (re.compile(r"WP:(WP\d+)"), lambda m: f"https://www.wikipathways.org/pathways/{m.group(1)}.html"),
]
CITE_LINK = re.compile(r"doi:(10\.\d{4,9}/[^\s\"<>]+?)(?=[.,;)]?(?:\s|$))|https?://[^\s\"<>]+?(?=[.,;)]?(?:\s|$))")


def gene_url(symbol: Any, gene_id: Any = None) -> str | None:
    """Ensembl gene page by stable ID, else the HGNC symbol report."""
    if isinstance(gene_id, str) and re.fullmatch(r"ENSG\d{11}(\.\d+)?", gene_id):
        return f"https://www.ensembl.org/Homo_sapiens/Gene/Summary?g={gene_id.split('.')[0]}"
    if isinstance(symbol, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", symbol):
        return f"https://www.genenames.org/data/gene-symbol-report/#!/symbol/{quote(symbol)}"
    return None


def term_url(term_id: Any) -> str | None:
    for rx, url in TERM_URLS:
        if isinstance(term_id, str) and (m := rx.fullmatch(term_id)):
            return url(m)
    return None


def _symbol_url(pattern: str, symbol: Any) -> str | None:
    ok = isinstance(symbol, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", symbol)
    return pattern.format(quote(symbol)) if ok else None


def _a(url: str, text: str) -> str:
    return f'<a href="{e(url)}" target="_blank" rel="noopener">{e(text)}</a>'


def _cite(text: str) -> str:
    """Escape a citation and link ``doi:10.x/y`` (to doi.org) and plain web addresses."""
    out, last = [], 0
    for m in CITE_LINK.finditer(text):
        url = "https://doi.org/" + quote(m.group(1), safe="/:;()._-") if m.group(1) else m.group(0)
        out += [e(text[last:m.start()]), _a(url, m.group(0))]
        last = m.end()
    return "".join(out) + e(text[last:])


def _num(v: Any) -> str:
    if isinstance(v, bool) or v is None:
        return "" if v is None else str(v)
    if isinstance(v, float):
        return str(int(v)) if v.is_integer() and abs(v) < 1e15 else f"{v:.4g}"
    return str(v)


def _p(v: float | None, floor: str = "1e-300") -> str:
    """'p = 0.012' / 'p < 1e-300' (a p-value reported as exactly 0 is below the source's precision)."""
    if v is None:
        return "p not available"
    return f"p < {floor}" if v == 0 else f"p = {v:.2g}"


def _flat(d: Any, prefix: str = "", depth: int = 0) -> list[tuple[str, Any]]:
    if isinstance(d, dict) and depth < 2:
        return [x for k, v in d.items() for x in _flat(v, f"{prefix}{k}.", depth + 1)]
    if isinstance(d, (list, dict)):
        s = json.dumps(d, default=str)
        return [(prefix.rstrip("."), s if len(s) < 200 else s[:197] + "...")]
    return [(prefix.rstrip("."), d)]


def _short(v: Any) -> Any:
    """Last two parts of an absolute path. The report is made to be shared; full paths name the user's folders."""
    if isinstance(v, list):
        return [_short(x) for x in v]
    return "/".join(Path(v).parts[-2:]) if isinstance(v, str) and v.startswith(("/", "~")) else v


def _kv(rows: list[tuple[str, Any]]) -> str:
    return '<table class="kv">' + "".join(
        f"<tr><th>{e(str(k))}</th><td>{e(_num(_short(v)))}</td></tr>" for k, v in rows) + "</table>"


Links = dict[str, Callable[[Any, dict[str, Any]], "str | None"]]


def _cell(v: Any, col: str, row: dict[str, Any], links: Links) -> str:
    if pd.isna(v):
        return ""
    text = _num(v)
    url = links[col](v, row) if col in links else (
        f"https://www.ncbi.nlm.nih.gov/snp/{text}" if re.fullmatch(r"rs\d+", text) else None)
    return _a(url, text) if url else e(text)


def _table(df: pd.DataFrame, name: str, note: str = "", links: Links | None = None) -> str:
    """Sortable, filterable table with a CSV button (the script in the template adds the behaviour).

    ``links`` maps a column to a function (value, row) -> URL; rsIDs link to dbSNP in any column."""
    num = [pd.api.types.is_numeric_dtype(df[c]) for c in df.columns]
    head = "".join(f'<th{" class=num" if n else ""}>{e(str(c))}</th>' for c, n in zip(df.columns, num, strict=True))
    cols = [str(c) for c in df.columns]
    body = "".join(
        "<tr>" + "".join(f'<td{" class=num" if n else ""}>{_cell(v, c, dict(zip(cols, row, strict=True)), links or {})}</td>'
                         for v, n, c in zip(row, num, cols, strict=True)) + "</tr>"
        for row in df.itertuples(index=False, name=None))
    return (f'<div class="tbl{" long" if len(df) > 25 else ""}" data-name="{e(name)}"><div class="tools">'
            f'<input type="search" placeholder="Filter rows" aria-label="Filter rows of {e(name)}">'
            '<button class="btn" type="button">Download CSV</button>'
            f'<span class="note">{e(note)}</span></div>'
            f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div></div>')


def _read(path: Path) -> tuple[pd.DataFrame, str]:
    df = pd.read_csv(path, sep="," if path.name.endswith(".csv") else "\t", nrows=MAX_ROWS + 1)
    more = len(df) > MAX_ROWS
    return df.head(MAX_ROWS), (f"First {MAX_ROWS} rows; the full table is {path.name} in the run directory."
                               if more else f"{len(df)} rows")


def _img(path: Path, key: str) -> str:
    uri = "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode()
    wide = ' class="wide"' if key == "manhattan" else ""
    return (f'<figure{wide}><img src="{uri}" alt="{e(key)} plot"><figcaption><span>{e(key.replace("_", " "))}</span>'
            f'<a href="{uri}" download="{e(path.name)}">Download PNG</a></figcaption></figure>')


def md_body(md: str) -> str:
    """Minimal Markdown -> HTML (headings, tables, lists, code, bold) for the STROBE-MR checklist."""
    body: list[str] = []
    in_table = in_list = False
    for line in md.splitlines():
        esc = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", re.sub(r"`([^`]+)`", r"<code>\1</code>", e(line)))
        if line.startswith("|"):
            if set(line.replace("|", "").strip()) <= {"-", " "}:
                continue
            cells = [c.strip() for c in esc.strip("|").split("|")]
            tag = "td" if in_table else "th"
            if not in_table:
                body.append("<table>")
                in_table = True
            body.append("<tr>" + "".join(f"<{tag}>{c}</{tag}>" for c in cells) + "</tr>")
            continue
        if in_table:
            body.append("</table>")
            in_table = False
        if re.match(r"^(- |\d+\. )", line):
            if not in_list:
                body.append("<ul>")
                in_list = True
            body.append("<li>" + re.sub(r"^(- |\d+\. )", "", esc) + "</li>")
            continue
        if in_list:
            body.append("</ul>")
            in_list = False
        if m := re.match(r"^(#{1,4}) (.*)", line):
            body.append(f"<h4>{e(m.group(2))}</h4>")
        elif line.strip():
            body.append(f"<p>{esc}</p>")
    return "".join(body) + ("</table>" if in_table else "") + ("</ul>" if in_list else "")


def _label(d: Path, m: dict[str, Any]) -> str:
    return m["command"] if d.name == m["command"] else f"{m['command']} · {d.name}"


def _files(d: Path, m: dict[str, Any]) -> list[tuple[str, Path]]:
    """Output files of a run, looked up next to its manifest (recorded paths may be relative to another cwd)."""
    return [(k, d / Path(p).name) for k, p in m.get("outputs", {}).items()]


def _sev(s: str) -> str:
    return f'<span class="sev {e(s)}"><i>{SEVERITY.get(s, "○")}</i>{e(s)}</span>'


# ------------------------------------------------------------------ overview


def _tiles(runs: list[tuple[Path, dict[str, Any]]]) -> str:
    out = []

    def tile(k: str, v: str, s: str = "") -> None:
        out.append(f'<div class="tile"><div class="k">{e(k)}</div><div class="v">{e(v)}</div><div class="s">{e(s)}</div></div>')

    for _, m in runs:
        s, c = m.get("summary") or {}, m["command"]
        if m["status"] != "ok":
            continue
        if c == "ldsc.h2":
            lia = s.get("h2_liability") is not None
            key = "h2_liability" if lia else "h2_observed"
            tile(f"SNP heritability · {s.get('trait')}", _num(s[key]),
                 f"SE {_num(s[key + '_se'])} · {'liability' if lia else 'observed'} scale")
        elif c == "ldsc.rg":
            tile(f"Genetic correlation · {s.get('trait1')} × {s.get('trait2')}", _num(s.get("rg")),
                 f"SE {_num(s.get('rg_se'))} · {_p(s.get('p'))}")
        elif c == "mr":
            est = next((x for x in s.get("estimates", []) if x["method"] in ("IVW", "Wald ratio")), None)
            if est:
                sub = f"SE {_num(est['se'])} · {_p(est['pval'])}"
                if s.get("main_or"):
                    lo, hi = s["main_or_95ci"]
                    sub += f" · OR {s['main_or']:.2f} (95% CI {lo:.2f} to {hi:.2f})"
                tile(f"MR {est['method']} · {s.get('exposure')} → {s.get('outcome')}", _num(est["b"]), sub)
        elif c == "coloc.abf":
            tile(f"Colocalisation PP.H4 · {s.get('region')}", _num(s.get("PP.H4")), s.get("interpretation", ""))
        elif c == "finemap.abf":
            n_cs = s.get("credible_set_size")
            tile(f"Credible set · {s.get('region')}", f"{n_cs} variant{'' if n_cs == 1 else 's'}",
                 f"{s.get('credible_set_level', 0.95):.0%} set · top {s.get('top_variant')} (PP {_num(s.get('top_pp'))})")
        elif c == "clump":
            trait = next((i.get("trait") for i in m.get("inputs", []) if i.get("trait")), "")
            tile(f"Independent loci · {trait}", str(s.get("n_index")), f"{s.get('mode')} clumping, p < {_num(s.get('p1'))}")
        elif c.startswith("pleio.") and s.get("n_loci") is not None:
            tile(f"{s.get('stattype')} loci", _num(s["n_loci"]), f"FDR < {_num(s.get('fdrthresh'))}")
        elif c == "meta":
            tile("Meta-analysis · variants p < 5e-8", str(s.get("n_genome_wide_sig")),
                 f"{s.get('n_variants')} variants, {s.get('n_studies')} studies")
        elif c == "magma.gene":
            tile("MAGMA significant genes", str(s.get("n_sig")), f"of {s.get('n_genes')} genes, Bonferroni")
        elif c == "genes":
            net, enr = s.get("network") or {}, s.get("enrichment") or {}
            tile("Genes mapped", str(s.get("n_genes")),
                 f"{net.get('n_edges', 0)} STRING interactions · {enr.get('n_terms', 0)} enriched terms")
    return f'<div class="tiles">{"".join(out)}</div>' if out else ""


def _overview(runs: list[tuple[Path, dict[str, Any]]], simulated: bool) -> str:
    parts = [f'<p class="notice">{e(RESEARCH_USE_NOTICE)}</p>']
    if simulated:
        parts.append('<p class="notice sim">This report includes GeNor\'s simulated example data. The numbers '
                     "demonstrate the methods; genes, networks and pathways shown for it are not biological findings.</p>")
    parts.append(_tiles(runs))
    traits = [m["summary"] for _, m in runs if m["command"] == "sumstats.load" and m["status"] == "ok"]
    if traits:
        cols = {"trait": "Trait", "trait_type": "Type", "n": "N", "n_cases": "Cases", "n_controls": "Controls",
                "ancestry": "Ancestry", "build": "Build", "n_variants": "Variants after QC",
                "lambda_gc": "λGC", "mean_chi2": "Mean χ²", "n_genome_wide_sig": "Variants p < 5e-8"}
        df = pd.DataFrame([{v: t.get(k) for k, v in cols.items()} for t in traits]).dropna(axis=1, how="all")
        parts.append("<h3>Traits</h3>" + _table(df, "traits"))
    ws = [(w, d, m) for d, m in runs for w in m.get("warnings", []) if w["severity"] in ("serious", "warning")]
    asks = [(a, d, m) for d, m in runs for a in m.get("ask_user", [])]
    failed = [(d, m) for d, m in runs if m["status"] != "ok"]
    if failed:
        parts.append("<h3>Runs that did not finish</h3><ul>" + "".join(
            f"<li><strong>{e(_label(d, m))}</strong>: <code>{e(str((m.get('error') or {}).get('code')))}</code> "
            f"{e(str((m.get('error') or {}).get('message')))}</li>" for d, m in failed) + "</ul>")
    if ws:
        ws.sort(key=lambda x: x[0]["severity"] != "serious")
        parts.append("<h3>What to keep in mind</h3><table>" + "".join(
            f"<tr><td>{_sev(w['severity'])}</td><td>{e(w['message'])}</td><td>{e(_label(d, m))}</td></tr>"
            for w, d, m in ws) + '</table><p class="note">Every warning, including informational ones, is under Caveats.</p>')
    if asks:
        parts.append("<h3>Decisions left to you</h3><ul>" + "".join(
            f"<li>{e(a['question'])}" + (f' <span class="note">{e(a["why"])}</span>' if a.get("why") else "")
            + f' <span class="note">({e(_label(d, m))})</span></li>' for a, d, m in asks) + "</ul>")
    return "".join(parts)


# ------------------------------------------------------------------ methods, results


def _methods(runs: list[tuple[Path, dict[str, Any]]]) -> str:
    parts = ['<p class="lead">What was run, with which parameters, data and tools. Each run directory holds a '
             "<code>manifest.json</code> with the same information in full.</p>"]
    for d, m in runs:
        rows: list[tuple[str, Any]] = [("Run directory", d.name), ("Status", m["status"]),
                                       ("Finished", m.get("finished") or m.get("started")),
                                       ("GeNor version", m.get("genor_version"))]
        pf = m.get("platform") or {}
        rows.append(("Platform", f"Python {pf.get('python')}, {pf.get('system')} {pf.get('machine')}"))
        rows += [(f"Input ({i['role']})", _short(i["path"]) + (f"  sha256 {i['sha256'][:16]}…" if i.get("sha256") else ""))
                 for i in m.get("inputs", [])]
        rows += [(f"Reference data: {r['name']}", f"{r.get('build', '')} {r.get('ancestry', '')} · {r.get('licence', '')}")
                 for r in m.get("refdata", [])]
        rows += [(f"Tool: {b['name']}", b.get("version") or "version not reported") for b in m.get("backends", [])]
        params = {k: v for k, v in (m.get("params") or {}).items() if v is not None}
        if params:
            rows.append(("Parameters", ", ".join(f"{k}={_num(_short(v))}" for k, v in params.items())))
        parts.append(f'<div class="card"><h3>{e(_label(d, m))}</h3><p>{e(DESCRIBE.get(m["command"], ""))}</p>{_kv(rows)}</div>')
    return "".join(parts)


def _results(runs: list[tuple[Path, dict[str, Any]]]) -> str:
    parts = []
    for n, (d, m) in enumerate(runs):
        sec = [f"<h3>{e(_label(d, m))}</h3>"]
        if m.get("error"):
            sec.append(f'<p class="notice"><code>{e(str(m["error"].get("code")))}</code> {e(str(m["error"].get("message")))}</p>')
        files = [(k, p) for k, p in _files(d, m) if p.is_file()]
        figs = [_img(p, k) for k, p in files if p.suffix == ".png"]
        if figs:
            sec.append(f'<div class="figs">{"".join(figs)}</div>')
        summ = [(k, v) for k, v in _flat(m.get("summary") or {}) if not k.endswith("_path")]
        if summ:
            sec.append(f"<details{'' if figs else ' open'}><summary>Summary values ({len(summ)})</summary>{_kv(summ[:80])}</details>")
        if m["command"] != "genes":  # the gene tables have their own tabs
            for k, p in files:
                if p.name.endswith((".tsv", ".tsv.gz", ".csv")):
                    df, note = _read(p)
                    sec.append(f"<h4>{e(k.replace('_', ' '))}</h4>" + _table(df, f"{d.name}_{k}", note))
        for k, p in files:
            if p.suffix == ".md":
                sec.append(f"<details><summary>{e(k.replace('_', ' '))} ({e(p.name)})</summary>{md_body(p.read_text())}</details>")
        parts.append(f'<div class="card" id="run{n}">{"".join(sec)}</div>')
    return "".join(parts)


# ------------------------------------------------------------------ genes, network, pathways, tissues


def _gene_data(d: Path, m: dict[str, Any]) -> dict[str, Any]:
    def tsv(name: str, **kw: Any) -> pd.DataFrame | None:
        return pd.read_csv(d / name, sep="\t", **kw) if (d / name).exists() else None

    net, enr, genes = tsv("network.tsv"), tsv("enrichment.tsv"), tsv("genes.tsv")
    expr, cells = tsv("expression.tsv", index_col=0), tsv("cells.tsv", index_col=0)
    s = m.get("summary") or {}
    if genes is not None and "gene" in genes:
        genes = genes.dropna(subset=["gene"])  # loci with no gene nearby
    ids = {} if genes is None or "gene" not in genes else dict(zip(genes["gene"], genes.get("gene_id", [None] * len(genes)), strict=True))
    links = {str(g): u for g, i in ids.items() if (u := gene_url(g, i))}
    out: dict[str, Any] = {"cut": (s.get("network") or {}).get("required_score", 700) / 1000,
                           "edges": [] if net is None else net.values.tolist(),
                           "terms": [] if enr is None else [{**t, "url": term_url(t.get("term_id"))} for t in enr.to_dict("records")],
                           "links": links, "expr": None, "cells": None,
                           "string": ("https://string-db.org/cgi/network?species=9606&identifiers="
                                      + "%0d".join(quote(str(g), safe="") for g in ids)) if ids else None}
    for df, key, cols, vals, url in ((expr, "expr", "tissues", "tpm", GTEX),
                                     (cells, "cells", "cell_types", "ntpm", HPA_SEARCH)):
        if df is not None and len(df):
            names = [str(g) for g in df.index]
            out[key] = {"genes": names, cols: [str(c) for c in df.columns], vals: df.round(2).values.tolist(),
                        "urls": [_symbol_url(url, g) for g in names]}
            if key == "cells":
                out[key]["unit"] = (s.get("cell_types") or {}).get("unit", "nTPM")  # runs from before v25 have no unit
    return out


def _bio(runs: list[tuple[Path, dict[str, Any]]]) -> tuple[dict[str, str], list[dict[str, Any]]]:
    """Panels for the gene-level tabs and the data the template's script draws from."""
    panels = {"genes": "", "network": "", "pathways": "", "tissues": ""}
    data = []
    for d, m in runs:
        n, g, s = len(data), _gene_data(d, m), m.get("summary") or {}
        data.append(g)
        head = f"<h3>{e(d.name)}</h3>" if sum(x["command"] == "genes" for _, x in runs) > 1 else ""
        df = pd.read_csv(d / "genes.tsv", sep="\t") if (d / "genes.tsv").exists() else pd.DataFrame()
        gl = {"gene": lambda v, r: gene_url(v, r.get("gene_id")), "gene_id": lambda v, r: gene_url(None, v)}
        panels["genes"] += head + f"<p>{e(str(s.get('mapping')))}: {s.get('n_genes')} genes.</p>" + _table(
            df, f"{d.name}_genes", f"{len(df)} rows · gene names open Ensembl (or HGNC without an Ensembl ID), rsIDs open dbSNP", gl)
        net, ppi = s.get("network") or {}, (s.get("network") or {}).get("ppi_enrichment") or {}
        line = (f"STRING v{e(str(net.get('string_version')))}, score ≥ {net.get('required_score')}: "
                f"{net.get('n_edges', 0)} interactions among {s.get('n_genes')} genes")
        if ppi:
            line += (f" ({ppi.get('number_of_edges')} observed against {ppi.get('expected_number_of_edges')} expected "
                     f"for a random set of this size; PPI enrichment {_p(ppi.get('p_value'), '1e-16')})")
        connected = {x for edge in g["edges"] for x in edge[:2]}
        panels["network"] += head + ('<p class="note">No network is available (fewer than 2 genes, or STRING was unavailable: see the warnings).</p>'
                                     if "network" not in s else f"<p>{line}.</p>" + (
            f'<div class="viz" data-viz="network" data-run="{n}"></div>'
            + (f'<p class="note">{s.get("n_genes", 0) - len(connected)} genes without an interaction at this cut-off are not drawn.</p>'
               if s.get("n_genes", 0) > len(connected) else "")
            + _table(pd.DataFrame(g["edges"], columns=["gene_a", "gene_b", "score"]), f"{d.name}_network",
                     f"{len(g['edges'])} interactions", dict.fromkeys(("gene_a", "gene_b"), lambda v, r, gl=g["links"]: gl.get(str(v))))
            if g["edges"] else '<p class="note">No interactions at this cut-off, so there is no network to draw.</p>'))
        enr = s.get("enrichment") or {}
        terms = pd.DataFrame(g["terms"]).drop(columns="url", errors="ignore")
        tl = {"term_id": lambda v, r: term_url(v)}
        if "enrichment" in s:
            path, hpa = (terms[terms["source"] != "HPA"], terms[terms["source"] == "HPA"]) if len(terms) else (terms, terms)
            panels["pathways"] += head + (
                f"<p>g:Profiler {e(str(enr.get('gprofiler_version')))}, g:SCS-adjusted p &lt; 0.05, background: "
                f"{e(str(enr.get('background')))}. {enr.get('n_terms')} terms in all sources.</p>"
                f'<div class="card" data-viz="terms" data-run="{n}"></div>'
                + (_table(path, f"{d.name}_pathways", f"{len(path)} terms · term IDs open QuickGO, Reactome, KEGG or "
                          "WikiPathways", tl) if len(path) else ""))
        else:
            hpa = terms
            panels["pathways"] += head + '<p class="note">No enrichment is available (fewer than 2 genes, or g:Profiler was unavailable: see the warnings).</p>'
        tis = head
        if g["expr"]:
            x = s.get("expression") or {}
            tis += (f"<h4>Expression in GTEx v8 tissues</h4><p>Median TPM of {x.get('n_genes_matched')} mapped genes in "
                    f"{x.get('n_tissues')} tissues. This is a description of where the genes are expressed, not a test "
                    f'of enrichment. Gene names open the GTEx Portal.</p><div class="viz" data-viz="heat" data-src="expr" data-run="{n}"></div>')
        else:
            tis += ('<p class="note">No tissue expression table: install the GTEx v8 dataset (6.6 MB) with '
                    "<code>genor setup genes --yes</code> and rerun <code>genor genes run</code>.</p>")
        if g["cells"]:
            c = s.get("cell_types") or {}
            tis += (f"<h4>Expression in single-cell types</h4><p>{e(g['cells']['unit'])} of {e(str(c.get('n_genes_matched')))} mapped genes in "
                    f"{e(str(c.get('n_cell_types')))} cell types ({e(str(c.get('source') or 'Human Protein Atlas single cell type data'))}). "
                    "Descriptive expression, not a test of enrichment. Gene names open the Human Protein Atlas.</p>"
                    f'<div class="viz" data-viz="heat" data-src="cells" data-run="{n}"></div>')
        else:
            tis += ('<h4>Expression in single-cell types</h4><p class="note">No cell-type expression table: install it with '
                    "<code>genor setup genes --yes</code> and rerun <code>genor genes run</code>.</p>")
        tis += ("<h4>Tissue and cell-type enrichment (Human Protein Atlas, via g:Profiler)</h4>"
                + (f'<div class="card" data-viz="hpa" data-run="{n}"></div>' + _table(hpa, f"{d.name}_hpa", f"{len(hpa)} terms")
                   if len(hpa) else '<p class="note">No Human Protein Atlas term passed the threshold (or HPA was not among the sources).</p>'))
        panels["tissues"] += tis
    return panels, data


# ------------------------------------------------------------------ caveats, files, references


def _caveats(runs: list[tuple[Path, dict[str, Any]]]) -> str:
    rows = [(w, d, m) for d, m in runs for w in m.get("warnings", [])]
    rows.sort(key=lambda x: list(SEVERITY).index(x[0]["severity"]) if x[0]["severity"] in SEVERITY else 9)
    out = '<p class="lead">Every warning GeNor raised, most serious first, and the questions only you can answer.</p>'
    out += ("<table><tr><th>Severity</th><th>Code</th><th>Message</th><th>Run</th></tr>" + "".join(
        f"<tr><td>{_sev(w['severity'])}</td><td><code>{e(w['code'])}</code></td><td>{e(w['message'])}</td>"
        f"<td>{e(_label(d, m))}</td></tr>" for w, d, m in rows) + "</table>") if rows else "<p>No warnings.</p>"
    asks = [(a, d, m) for d, m in runs for a in m.get("ask_user", [])]
    if asks:
        out += "<h3>Decisions for the human</h3><table><tr><th>Question</th><th>Why it matters</th><th>Options</th><th>Run</th></tr>" + "".join(
            f"<tr><td>{e(a['question'])}</td><td>{e(a.get('why', ''))}</td><td>{e(', '.join(a.get('options') or []))}</td>"
            f"<td>{e(_label(d, m))}</td></tr>" for a, d, m in asks) + "</table>"
    return out


def _file_list(runs: list[tuple[Path, dict[str, Any]]], out_dir: Path) -> str:
    rows = []
    for d, m in runs:
        for k, p in [("manifest", d / "manifest.json"), ("result", d / "result.json"), *_files(d, m)]:
            if p.exists():
                rel = os.path.relpath(p.resolve(), out_dir.resolve())
                size = f"{p.stat().st_size / 1024:,.0f} KB" if p.is_file() else "folder"
                rows.append(f'<tr><td>{e(_label(d, m))}</td><td>{e(k)}</td><td><a href="{e(rel)}">{e(rel)}</a></td>'
                            f'<td class="num">{size}</td></tr>')
    return ('<p class="lead">Full outputs stay in the run directories. Links are relative to this report, so they work '
            "while the report sits next to the runs; tables and figures shown in the other tabs are embedded and travel "
            "with the file.</p><table><tr><th>Run</th><th>Output</th><th>File</th><th class=num>Size</th></tr>"
            + "".join(rows) + "</table>")


# ------------------------------------------------------------------ page


def render(runs: list[tuple[Path, dict[str, Any]]], out_dir: Path, title: str, cites: dict[str, str]) -> str:
    from genor.commands import example_sha256

    text = json.dumps([m for _, m in runs], default=str)
    simulated = any(h in text for h in example_sha256())
    panels: list[tuple[str, str, str]] = [("overview", "Overview", _overview(runs, simulated)),
                                          ("methods", "Methods", _methods(runs)),
                                          ("results", "Results", _results(runs))]
    bio_runs = [(d, m) for d, m in runs if m["command"] == "genes" and m["status"] == "ok"]
    bio, data = _bio(bio_runs)
    if bio_runs:
        caution = ('<p class="lead">Positional mapping names the nearest protein-coding gene to each index variant. '
                   "That gene is often not the causal one, and networks and enrichments built on it inherit the "
                   "uncertainty.</p>")
        panels += [("genes", "Genes", caution + bio["genes"]), ("network", "Network", bio["network"]),
                   ("pathways", "Pathways", bio["pathways"]), ("tissues", "Tissues & cells", bio["tissues"])]
    panels += [("caveats", "Caveats", _caveats(runs)), ("files", "Files", _file_list(runs, out_dir)),
               ("references", "References", '<p class="lead">Cite GeNor and the methods and data behind each result.</p><ol>'
                + "".join(f"<li>{_cite(t)}</li>" for t in cites.values()) + "</ol>")]
    stamp = max((m.get("finished") or m.get("started") or "" for _, m in runs), default="")
    meta = f"{len(runs)} run{'s' if len(runs) != 1 else ''} · latest finished {stamp[:10]} · GeNor {__version__}"
    page = resources.files("genor.report").joinpath("template.html").read_text()
    # inlined once and recoloured per theme by the template's CSS; ids prefixed so they cannot clash with the page
    banner = re.sub(r'(id="|url\(#)(\w+)', r"\1gn-\2", resources.files("genor.report").joinpath("banner.svg").read_text())
    banner = banner.replace("<svg ", '<svg class="banner" ', 1)
    fill = {
        "__BANNER__": banner,
        "__TITLE__": e(title), "__META__": e(meta), "__VERSION__": e(__version__), "__NOTICE__": e(RESEARCH_USE_NOTICE),
        "__NAV__": "".join(f'<button type="button" role="tab" data-tab="{i}">{e(t)}</button>' for i, t, _ in panels),
        "__PANELS__": "\n".join(f'<section class="panel" id="{i}"><h2>{e(t)}</h2>{b}</section>' for i, t, b in panels),
        "__DATA__": json.dumps(_jsonable({"genes": data}), allow_nan=False, default=str).replace("<", "\\u003c"),
    }
    return re.sub("|".join(fill), lambda mo: fill[mo.group(0)], page)
