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
import math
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
    "ldsc.partitioned": "Heritability partitioned over functional annotations by stratified LD score regression (baselineLD v2.2).",
    "ldsc.cts": "Heritability enrichment in cell-type or tissue annotations (LDSC-SEG).",
    "clump": "Group associated variants into independent loci.",
    "cojo": "Stepwise selection of independent signals with joint effects (GCTA-COJO, reference-panel LD).",
    "mtcojo": "Effects on a target trait adjusted for covariate traits (mtCOJO, GCTA).",
    "gsem.ldsc": "Multivariable LD score regression of several traits (Genomic SEM): genetic covariance matrix S and "
                 "its sampling covariance V.",
    "gsem.model": "A structural equation model fitted to the genetic covariance matrix (Genomic SEM, lavaan).",
    "mr": "Two-sample Mendelian randomisation with sensitivity analyses.",
    "pleio.condfdr": "Conditional false discovery rate (pleioFDR).",
    "pleio.conjfdr": "Conjunctional false discovery rate (pleioFDR).",
    "finemap.abf": "Fine-mapping of one region with approximate Bayes factors (one causal variant assumed).",
    "coloc.abf": "Colocalisation of two traits in one region (coloc ABF).",
    "finemap.susie": "Fine-mapping of one region with SuSiE-RSS and LD from a reference panel (several causal variants allowed).",
    "coloc.susie": "Colocalisation of two traits in one region between SuSiE credible sets (coloc-SuSiE).",
    "magma.gene": "Gene-based association with MAGMA.",
    "magma.sets": "Gene-set or gene-property analysis with MAGMA.",
    "genes": "Genes at the loci (nearest protein-coding gene, Ensembl), their STRING interaction network, "
             "g:Profiler enrichment and GTEx tissue expression.",
    "genes.map": "Evidence types behind each gene of each locus: nearest gene, coding consequence, Open Targets L2G, eQTLs.",
    "qtl.fetch": "One gene's eQTL summary statistics in a region (eQTL Catalogue, GRCh38), loaded as a trait for colocalisation.",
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


def _table(df: pd.DataFrame, name: str, note: str = "", links: Links | None = None,
           raw: dict[str, Callable[[Any, dict[str, Any]], str]] | None = None) -> str:
    """Sortable, filterable table with a CSV button (the script in the template adds the behaviour).

    ``links`` maps a column to a function (value, row) -> URL; rsIDs link to dbSNP in any column.
    ``raw`` maps a column to a function (value, row) -> HTML that escapes what it shows."""
    num = [pd.api.types.is_numeric_dtype(df[c]) for c in df.columns]
    head = "".join(f'<th{" class=num" if n else ""}>{e(str(c))}</th>' for c, n in zip(df.columns, num, strict=True))
    cols = [str(c) for c in df.columns]
    raw = raw or {}

    def cell(v: Any, c: str, row: dict[str, Any]) -> str:
        return raw[c](v, row) if c in raw else _cell(v, c, row, links or {})

    body = "".join(
        "<tr>" + "".join(f'<td{" class=num" if n else ""}>{cell(v, c, dict(zip(cols, row, strict=True)))}</td>'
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


def _o(label: str, level: int = 2) -> str:
    """Attributes that list a heading in its tab's outline; ``_outline`` reads the outline back from the panels."""
    return f' data-ol="{e(label)}"' + (' data-ol-l="3"' if level == 3 else "")


def _sev(s: str) -> str:
    return f'<span class="sev {e(s)}"><i>{SEVERITY.get(s, "○")}</i>{e(s)}</span>'


# ------------------------------------------------------------------ sections, plain-language statements

# Results headings in pipeline order: id, heading, commands, the command that adds the analysis
SECTIONS = [
    ("traits", "Traits and QC", ("sumstats.load", "sumstats.liftover", "meta"),
     "genor sumstats load <file> --trait <name> --out <dir>"),
    ("h2", "Heritability", ("ldsc.h2",), "genor ldsc h2 <trait dir> --out <dir>"),
    ("rg", "Genetic correlation", ("ldsc.rg",), "genor ldsc rg <trait dir> <trait dir> --out <dir>"),
    ("partitioned", "Partitioned heritability", ("ldsc.partitioned",), "genor ldsc partitioned <trait dir> --out <dir>"),
    ("cts", "Cell-type enrichment (LDSC-SEG)", ("ldsc.cts",), "genor ldsc cts <trait dir> --cts-ref <file.ldcts> --out <dir>"),
    ("gsem", "Genomic SEM", ("gsem.ldsc", "gsem.model"), "genor gsem ldsc <trait dir> <trait dir> <trait dir> --out <dir>"),
    ("loci", "Loci", ("clump",), "genor clump run <trait dir> --out <dir>"),
    ("cojo", "Conditional analysis (COJO)", ("cojo",), "genor cojo run <trait dir> --out <dir>"),
    ("mtcojo", "Adjusted effects (mtCOJO)", ("mtcojo",),
     "genor cojo mt --target <trait dir> --covariate <trait dir> --out <dir>"),
    ("mr", "Mendelian randomisation", ("mr",), "genor mr run --exposure <dir> --outcome <dir> --out <dir>"),
    ("pleio", "Pleiotropy (condFDR/conjFDR)", ("pleio.condfdr", "pleio.conjfdr"),
     "genor pleio run <trait dir> <trait dir> --stat condfdr --out <dir>"),
    ("finemap", "Fine-mapping", ("finemap.abf", "finemap.susie"), "genor finemap abf <trait dir> --lead <variant> --out <dir>"),
    ("coloc", "Colocalisation", ("coloc.abf", "coloc.susie"),
     "genor coloc abf <trait dir> <trait dir> --lead <variant> --out <dir>"),
    ("magma", "Gene analysis (MAGMA)", ("magma.gene", "magma.sets"),
     "genor magma gene <trait dir> --gene-loc <file> --ref-bfile <prefix> --out <dir>"),
    ("genes", "Genes, network and pathways", ("genes", "genes.map"), "genor genes run --loci <clump dir> --out <dir>"),
]
SECTION_OF = {c: s[0] for s in SECTIONS for c in s[2]}
# A section can be present through one command while another command of it is not: id -> (command, label, how to add it)
ABSENT_VARIANT = {
    "finemap": ("finemap.susie", "Fine-mapping with SuSiE", "genor finemap susie <trait dir> --lead <variant> --out <dir>"),
    "coloc": ("coloc.susie", "Colocalisation with SuSiE",
              "genor coloc susie <trait dir> <trait dir> --lead <variant> --out <dir>"),
}
HEADING = {s[0]: s[1] for s in SECTIONS} | {"other": "Other analyses"}
Runs = list[tuple[Path, dict[str, Any]]]


def _g(v: Any) -> str:
    """A threshold or prior: 5e-8, 0.01, 1e-5 (no zero-padded exponent)."""
    t = re.sub(r"\.?0*e", "e", f"{v:.3e}") if 0 < abs(v) < 1e-3 else f"{v:g}"
    return re.sub(r"e([+-])0*(\d)", lambda x: "e" + x.group(1).replace("+", "") + x.group(2), t)


def _se(v: float, se: float | None, nd: int = 3) -> str:
    return f"{v:.{nd}f}" + (f" (SE {se:.{nd}f})" if se is not None else "")


def _pp(v: float) -> str:
    return "< 0.001" if v < 0.0005 else f"{v:.3f}"


def _int(v: Any) -> str:
    return f"{int(v):,}" if v is not None else "n/a"


def _trait(m: dict[str, Any], role: str | None = None) -> str:
    return next((i["trait"] for i in m.get("inputs", []) if i.get("trait") and role in (None, i.get("role"))), "the trait")


def _and(xs: list[str]) -> str:
    return xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]


def _methods_of(s: dict[str, Any]) -> list[str]:
    return [x["method"] if x["method"].startswith(("IVW", "MR")) else x["method"].lower() for x in s.get("estimates", [])]


def _mr_main(s: dict[str, Any]) -> dict[str, Any] | None:
    return next((x for x in s.get("estimates", []) if x["method"] in ("IVW", "Wald ratio")), None)


def _unreliable(m: dict[str, Any]) -> bool:
    """The run flagged LD mismatch or SuSiE did not converge: its credible sets cannot be trusted."""
    return any(w["code"] in ("ld_mismatch_suspected", "susie_not_converged") for w in m.get("warnings", []))


_NOT_RELIABLE = " The run flagged LD mismatch or non-convergence, so these credible sets are not reliable."


def _susie_finding(m: dict[str, Any], s: dict[str, Any]) -> str:
    sets = sorted(s.get("credible_sets") or [], key=lambda c: int(str(c["cs"])[1:]))
    head = (f"SuSiE fine-mapping of {s['region']} in {_trait(m)} ({s['n_matched']} of {s['n_variants_region']} variants "
            f"matched to the {s['panel']} panel, L = {s['L']}): ")
    if not sets:
        out = head + f"no credible set at {s['coverage']:.0%} coverage and purity ≥ {_g(s['min_abs_corr'])}."
    else:
        k = len(sets)
        parts = [f"{c['cs']} holds {c['size']} variant{'' if c['size'] == 1 else 's'} (purity {c['min_abs_corr']:.2f}; "
                 f"lead {c['lead_variant']}, PIP {c['lead_pip']:.2f})" for c in sets]
        bad = _unreliable(m) or not s.get("converged", True)
        out = (head + f"{k} credible set{'' if k == 1 else 's'} at {s['coverage']:.0%} coverage"
               + ("" if bad else f", consistent with {k} independent signal{'' if k == 1 else 's'}")
               + f": {'; '.join(parts)}.")
    return out + (_NOT_RELIABLE if _unreliable(m) or not s.get("converged", True) else "")


def _pph4(v: float) -> str:
    return "PP.H4 < 0.001" if v < 0.0005 else f"PP.H4 = {v:.3f}"


def _coloc_susie_finding(m: dict[str, Any], s: dict[str, Any]) -> str:
    t1, t2, where = s["trait1"], s["trait2"], s["region"]
    bad = _NOT_RELIABLE.replace("credible sets", "credible sets of either trait") if _unreliable(m) else ""
    pairs = s.get("pairs") or []
    if not pairs:
        none = [t for t, k in ((t1, "trait1_fit"), (t2, "trait2_fit")) if not (s.get(k) or {}).get("n_credible_sets")]
        return f"coloc-SuSiE of {t1} and {t2} at {where}: no credible-set pair to test, because {_and(none)} had no credible set." + bad
    best = max(pairs, key=lambda p: p["PP.H4"])
    n1, n2 = (s["trait1_fit"]["n_credible_sets"], s["trait2_fit"]["n_credible_sets"])
    head = (f"coloc-SuSiE of {t1} ({n1} credible set{'' if n1 == 1 else 's'}) and {t2} ({n2}) at {where} tested "
            f"{len(pairs)} credible-set pair{'' if len(pairs) == 1 else 's'}; best pair {best['cs1']} of {t1} × "
            f"{best['cs2']} of {t2} ({best['hit1']} and {best['hit2']}), {_pph4(best['PP.H4'])}")
    tail = (", consistent with a shared causal variant." if best["PP.H4"] > 0.8 else ", weak support for a shared "
            "causal variant." if best["PP.H4"] >= 0.5 else ", no support for a shared causal variant.")
    return head + tail + bad


def _finding(m: dict[str, Any]) -> str:
    """One plain statement per run, built only from its manifest."""
    s, c = m.get("summary") or {}, m["command"]
    if c == "sumstats.load":
        n = (f"{s['n_cases']:,.0f} cases, {s['n_controls']:,.0f} controls" if s.get("n_cases")
             else f"N = {s['n']:,.0f}" if s.get("n") else "N not given")
        return (f"{s['trait']} ({n}): {s['n_variants']:,} variants after QC, {s['n_genome_wide_sig']:,} genome-wide "
                f"significant (p < 5e-8), λGC {s['lambda_gc']:.2f}.")
    if c == "sumstats.liftover":
        return (f"{_trait(m)} lifted from {s['from']} to {s['to']}: {s['n_mapped']:,} variants mapped, "
                f"{s['n_unmapped']:,} not mapped.")
    if c == "meta":
        return (f"Meta-analysis ({s['scheme']}) of {s['n_studies']} GWAS: {s['n_variants']:,} variants, "
                f"{s['n_genome_wide_sig']:,} genome-wide significant (p < 5e-8).")
    if c == "ldsc.h2":
        if s.get("h2_liability") is not None:
            return (f"SNP heritability of {s['trait']} is {_se(s['h2_liability'], s.get('h2_liability_se'))} on the "
                    f"liability scale (population prevalence {_g(s['population_prevalence'])}).")
        return f"SNP heritability of {s['trait']} is {_se(s['h2_observed'], s.get('h2_observed_se'))} on the observed scale."
    if c == "ldsc.rg":
        return (f"Genetic correlation between {s['trait1']} and {s['trait2']} is {s['rg']:.2f} "
                f"(SE {s['rg_se']:.2f}, {_p(s.get('p'))}).")
    if c == "ldsc.partitioned":
        top = (s.get("top") or [{}])[0]
        return (f"Partitioned heritability of {s['trait']} over {s['n_categories']} baselineLD v2.2 categories: "
                f"total h² {_se(s['h2_observed'], s.get('h2_observed_se'))}" + (
                    f"; smallest enrichment p for {top['Category']} ({top['Enrichment']:.2f}-fold, "
                    f"{_p(top['Enrichment_p'])}; coefficient z {top['Coefficient_z-score']:.1f})." if top else "."))
    if c == "ldsc.cts":
        top = (s.get("top") or [{}])[0]
        return (f"Cell-type enrichment of {s['trait']} (LDSC-SEG): {s['n_tested']} tested" + (
            f"; smallest p for {top['Name']} ({_p(top['Coefficient_P_value'])}; Bonferroni threshold "
            f"{_g(s['bonferroni_p'])})." if top else "."))
    if c == "clump":
        how = (f"distance pruning, {s['kb']:,} kb window" if s.get("mode") == "distance"
               else f"LD clumping, r² < {_g(s['r2'])} within {s['kb']:,} kb")
        return f"{_trait(m)}: {s['n_index']:,} independent loci at p < {_g(s['p1'])} ({how})."
    if c == "mr":
        main = _mr_main(s)
        if not main:
            return f"MR of {s['exposure']} on {s['outcome']}: no estimate."
        ex_bin = ((m.get("meta") or {}).get("exposure") or {}).get("trait_type") == "binary"
        per = f"each unit higher log-odds of {s['exposure']}" if ex_bin else f"each unit higher {s['exposure']}"
        if s.get("main_or"):
            lo, hi = s["main_or_95ci"]
            eff = f"an odds ratio of {s['main_or']:.2f} (95% CI {lo:.2f} to {hi:.2f}) for {s['outcome']}"
        else:
            b, se = main["b"], main["se"]
            eff = f"a difference of {b:.3f} (95% CI {b - 1.96 * se:.3f} to {b + 1.96 * se:.3f}) in {s['outcome']}"
        out = f"MR ({main['method']}, {main['nsnp']} instrument{'s' if main['nsnp'] != 1 else ''}): {per} is associated with {eff}, {_p(main['pval'])}"
        facts = []
        if "direction_consistent_across_methods" in s:
            facts.append("MR-Egger, weighted median and weighted mode agree in direction"
                         if s["direction_consistent_across_methods"] else "the methods do not all agree in direction")
        q = (s.get("heterogeneity_ivw") or {}).get("Q_pval")
        if q is not None:
            facts.append(f"heterogeneity is present (Q {_p(q)})" if q < 0.05 else f"no heterogeneity was detected (Q {_p(q)})")
        eg = (s.get("pleiotropy_egger") or {}).get("pval")
        if eg is not None:
            facts.append(f"the Egger intercept differs from zero ({_p(eg)})" if eg < 0.05
                         else f"the Egger intercept is not distinguishable from zero ({_p(eg)})")
        out += ("; " + _and(facts) if facts else "") + "."
        return out + (" Sample overlap was not stated." if s.get("sample_overlap") == "not stated" else "")
    if c.startswith("pleio."):
        t1, t2 = _trait(m, "primary"), _trait(m, "conditional")
        if s.get("n_loci") is None:
            return f"pleioFDR inputs for {t1} and {t2} were prepared; the analysis was not run."
        rel = "conditional on" if s["stattype"] == "condfdr" else "and"
        return f"{s['stattype']}: {s['n_loci']:.0f} loci for {t1} {rel} {t2} at FDR < {_g(s['fdrthresh'])}."
    if c == "finemap.abf":
        k = s["credible_set_size"]
        return (f"Fine-mapping of {s['region']} in {_trait(m)} ({s['n_variants']} variants): the "
                f"{s['credible_set_level']:.0%} credible set holds {k} variant{'' if k == 1 else 's'}; the top variant is "
                f"{s['top_variant']} (posterior probability {s['top_pp']:.2f}), assuming one causal variant.")
    if c == "coloc.abf":
        h4, where = s["PP.H4"], f"{s['trait1']} and {s['trait2']} at {s['region']}"
        if h4 > 0.8:
            return (f"{where}: consistent with a shared causal variant (PP.H4 = {_pp(h4)}; top shared variant "
                    f"{s.get('top_shared_variant')}).")
        lead = ("Weak support for a shared causal variant for " if h4 >= 0.5 else "No support for a shared causal variant for ")
        return f"{lead}{where} (PP.H4 = {_pp(h4)}). {s.get('interpretation', '')}".strip()
    if c == "cojo":
        k, top = s["n_signals"], (s.get("signals") or [{}])[0]
        return (f"Conditional analysis of {s['trait']} (GCTA-COJO, p < {_g(s['p'])}): {k} independent signal{'' if k == 1 else 's'}"
                + (f" on {s['n_chromosomes_with_signals']} chromosome{'' if s['n_chromosomes_with_signals'] == 1 else 's'}; first "
                   f"{top['variant_id']} (joint {_p(top['pJ'])})" if k else "") + ".")
    if c == "gsem.ldsc":
        rg = [r["rg"] for r in s["rg"] if r.get("rg") is not None]
        z = [h["h2_z"] for h in s["h2"]]
        return (f"Multivariable LDSC of {_and(s['traits'])} (Genomic SEM): " + (
            f"genetic correlations from {min(rg):.2f} to {max(rg):.2f}" if rg else "no genetic correlations (an h² "
            "was not positive)") + f"; h² z from {min(z):.1f} to {max(z):.1f}.")
    if c == "gsem.model":
        return f"Genomic SEM {s['model']} ({s['estimation']}): {_gsem_fit(s['fit'])}" + (
            "; standardised loadings " + ", ".join(f"{x['rhs']} {x['std_est']:.2f}" for x in s["loadings"])
            if s.get("loadings") else "") + "."
    if c == "mtcojo":
        g = "; ".join(f"{x['covariate']} on {s['target']}: bxy {x['bxy']:.3f} (SE {x['bxy_se']:.3f})" for x in s.get("gsmr") or [])
        return (f"{s['target']} adjusted for {_and(s['covariates'])} (mtCOJO): {s['n_snps']:,} SNPs, "
                f"{s['n_significant_bC']:,} with adjusted p < 5e-8" + (f"; GSMR effect {g}" if g else "") + ".")
    if c == "finemap.susie":
        return _susie_finding(m, s)
    if c == "coloc.susie":
        return _coloc_susie_finding(m, s)
    if c == "magma.gene":
        top = (s.get("top_genes") or [{}])[0]
        return (f"MAGMA gene analysis of {_trait(m)}: {s['n_sig']} of {s['n_genes']:,} genes below the Bonferroni "
                f"threshold (p < {s['bonferroni_p']:.2g})" + (f"; smallest p for {top['GENE']} ({_p(top['P'])})." if top else "."))
    if c == "magma.sets":
        top = (s.get("top") or [{}])[0]
        name = top.get("FULL_NAME") or top.get("VARIABLE")
        return f"MAGMA set analysis: {s['n_sets']} tested" + (f"; smallest p for {name} ({_p(top.get('P'))})." if name else ".")
    if c == "genes.map":
        multi = sum(bool(x["top"]) and x["top"][0]["n_evidence"] >= 2 for x in s["loci"])
        return (f"Gene mapping of {s['n_loci']} loci: {s['n_gene_rows']} locus-gene pairs with evidence; {multi} loci have a gene "
                "supported by two or more evidence types (nearest gene, coding consequence, L2G, eQTL). This ranks genes by the "
                "number of evidence types; it does not identify the causal gene.")
    if c == "qtl.fetch":
        return (f"eQTL data for {s['gene']} in {s['study']} ({s['tissue']}, {s['quant_method']}, N = {s['sample_size']}): "
                f"{s['n_variants']:,} variants in {s['region_grch38']} (GRCh38).")
    if c == "genes":
        out = (f"{s['n_genes']} genes mapped to {s['n_loci']} loci ({s['mapping']})" if s.get("n_loci")
               else f"{s['n_genes']} user-supplied genes")
        net, enr = s.get("network"), s.get("enrichment")
        if net:
            ppi = net.get("ppi_enrichment") or {}
            out += f"; STRING: {net['n_edges']} interactions at score ≥ {net['required_score']}" + (
                f" (PPI enrichment {_p(ppi.get('p_value'), '1e-16')})" if ppi else "")
        if enr:
            top = (enr.get("top") or [None])[0]
            out += f"; g:Profiler: {enr['n_terms']} enriched terms" + (
                f", smallest adjusted p for {top['name']} ({top['source']}, {_p(top['p_value'])})" if top else "")
        return out + "."
    return f"{c}: finished; the values are in its Results block."


def findings(runs: Runs) -> list[dict[str, Any]]:
    """Statements in pipeline order, each with the serious warnings and warnings of its run."""
    order = [s[0] for s in SECTIONS] + ["other"]
    out = []
    for n, (d, m) in enumerate(runs):
        if m["status"] != "ok":
            err = m.get("error") or {}
            text = f"{_label(d, m)} did not finish ({err.get('code')}): {err.get('message')}"
        else:
            try:
                text = _finding(m)
            except (KeyError, TypeError, ValueError, IndexError):  # a manifest from another GeNor version
                text = f"{_label(d, m)}: finished; the values are in its Results block."
        out.append({"n": n, "section": SECTION_OF.get(m["command"], "other"), "text": text,
                    "warnings": [w for w in m.get("warnings", []) if w["severity"] in ("serious", "warning")]})
    return sorted(out, key=lambda f: (order.index(f["section"]), f["n"]))


# ------------------------------------------------------------------ overview


def _overview(runs: Runs, simulated: bool) -> str:
    parts = [f'<p class="notice">{e(RESEARCH_USE_NOTICE)}</p>']
    if simulated:
        parts.append('<p class="notice sim">This report includes GeNor\'s simulated example data. The numbers '
                     "demonstrate the methods; genes, networks and pathways shown for it are not biological findings.</p>")
    rows = []
    for f in findings(runs):
        qual = "".join(f'<p class="qual">{_sev(w["severity"])} {e(w["message"])}</p>' for w in f["warnings"])
        rows.append(f'<li><a class="what" href="#run{f["n"]}">{e(HEADING[f["section"]])}</a>'
                    f'<div><p>{e(f["text"])}</p>{qual}</div></li>')
    parts.append(f'<h3 id="ov-findings"{_o("Findings")}>Findings</h3><p class="note">One statement per analysis, in pipeline order, built from the run '
                 "manifests. The serious warnings and warnings of each run sit under it; every warning is under Caveats.</p>"
                 f'<ol class="findings">{"".join(rows)}</ol>')
    present = {SECTION_OF.get(m["command"]) for _, m in runs}
    have = {m["command"] for _, m in runs}
    absent = []
    for s in SECTIONS:
        if v := ABSENT_VARIANT.get(s[0]):  # two methods under one heading: each is listed when it was not run
            absent += [(s[0], h, (c,), cmd) for c, h, cmd in ((s[2][0], f"{s[1]} with ABF", s[3]), v) if c not in have]
        elif s[0] not in present:
            absent.append(s)
    if absent:
        parts.append(f'<h3 id="ov-absent"{_o("Not in this report")}>Not in this report</h3><p class="note">These analyses were not run for this report '
                     "(not run, as opposed to run with nothing found). The command that would add each:</p>"
                     '<ul class="absent">' + "".join(f"<li><span>{e(h)}</span><code>{e(cmd)}</code></li>"
                                                     for _, h, _, cmd in absent) + "</ul>")
    asks = [(a, d, m) for d, m in runs for a in m.get("ask_user", [])]
    if asks:
        parts.append(f'<h3 id="ov-decisions"{_o("Decisions left to you")}>Decisions left to you</h3><ul>' + "".join(
            f"<li>{e(a['question'])}" + (f' <span class="note">{e(a["why"])}</span>' if a.get("why") else "")
            + f' <span class="note">({e(_label(d, m))})</span></li>' for a, d, m in asks) + "</ul>")
    return "".join(parts)


# ------------------------------------------------------------------ methods


def _step_name(m: dict[str, Any]) -> str:
    s, c = m.get("summary") or {}, m["command"]
    t = _trait(m)
    return {"sumstats.load": f"Load {s.get('trait', t)}", "sumstats.liftover": f"Lift over {t}", "meta": "Meta-analysis",
            "ldsc.h2": f"Heritability of {t}", "ldsc.rg": f"Genetic correlation {s.get('trait1')} × {s.get('trait2')}",
            "ldsc.partitioned": f"Partitioned heritability of {t}", "ldsc.cts": f"Cell-type enrichment of {t}",
            "clump": f"Loci of {t}", "cojo": f"Conditional analysis (COJO) of {t}",
            "mtcojo": f"mtCOJO {s.get('target')} adjusted for {_and(s.get('covariates') or ['?'])}",
            "gsem.ldsc": f"Genomic SEM LDSC of {_and(s.get('traits') or ['?'])}", "gsem.model": f"Genomic SEM {s.get('model')}",
            "mr": f"MR {s.get('exposure', '')} → {s.get('outcome', '')}",
            "pleio.condfdr": "condFDR", "pleio.conjfdr": "conjFDR", "finemap.abf": f"Fine-mapping {t}",
            "coloc.abf": f"Colocalisation {s.get('trait1')} × {s.get('trait2')}", "magma.gene": "MAGMA genes", "magma.sets": "MAGMA sets",
            "finemap.susie": f"SuSiE fine-mapping {t}", "coloc.susie": f"coloc-SuSiE {s.get('trait1')} × {s.get('trait2')}",
            "genes": "Genes, network, pathways", "genes.map": "Gene mapping",
            "qtl.fetch": f"eQTLs of {s.get('gene')} in {s.get('study')}"}.get(c, c)


def _step_text(m: dict[str, Any]) -> str:
    """What the step did, in one or two sentences from its parameters and summary."""
    s, p, c = m.get("summary") or {}, m.get("params") or {}, m["command"]
    if c == "sumstats.load":
        qc = s.get("qc") or {}
        f = f"MAF ≥ {_g(p['maf'])}, INFO ≥ {_g(p['info'])}" + ("; MHC removed" if p.get("drop_mhc") else "")
        return (f"Loaded {s['trait']} from {Path(str(p['file'])).name} and applied QC ({f}): "
                f"{qc.get('n_output', s['n_variants']):,} of {qc.get('n_input', s['n_variants']):,} variants kept. "
                f"Genome build {s.get('build')}{' (inferred from positions)' if s.get('build_inferred') else ''}, "
                f"ancestry {s.get('ancestry') or 'not stated'}.")
    if c == "sumstats.liftover":
        return f"Lifted {_trait(m)} from {s['from']} to {s['to']} with UCSC chain files: {s['n_mapped']:,} variants mapped."
    if c == "meta":
        return (f"Meta-analysed {s['n_studies']} GWAS ({s['scheme']}): {s['n_variants']:,} variants, "
                f"{s['n_in_all_studies']:,} of them in every study.")
    if c == "ldsc.h2":
        ref = ", ".join(r["name"] for r in m.get("refdata", []))
        lia = (f"; converted to the liability scale with population prevalence {_g(s['population_prevalence'])} "
               f"and sample prevalence {_g(s['sample_prevalence'])}" if s.get("h2_liability") is not None else "")
        return f"Estimated the SNP heritability of {s['trait']} by LD score regression on {s['n_snps']:,} SNPs ({ref}){lia}."
    if c == "ldsc.rg":
        ref = ", ".join(r["name"] for r in m.get("refdata", []))
        return (f"Estimated the genetic correlation between {s['trait1']} and {s['trait2']} by cross-trait LD score "
                f"regression on {s['n_snps']:,} SNPs ({ref}).")
    if c == "ldsc.partitioned":
        return (f"Partitioned the SNP heritability of {s['trait']} over the {s['n_categories']} annotations of the "
                f"baselineLD v2.2 model by stratified LD score regression on {s['n_snps']:,} SNPs (overlapping categories; "
                "enrichment over 1000G EUR SNPs with MAF > 5%).")
    if c == "ldsc.cts":
        return (f"Tested {s['n_tested']} cell-type or tissue annotations for heritability enrichment in {s['trait']} with "
                "LDSC-SEG: each regressed jointly with its control and the baseline v1.2 model; one-sided p of the "
                "cell-type coefficient.")
    if c == "clump":
        how = (f"by distance pruning ({s['kb']:,} kb window, no LD information)" if s.get("mode") == "distance"
               else f"by LD clumping (r² < {_g(s['r2'])} within {s['kb']:,} kb, panel {s.get('panel')})")
        return f"Grouped variants of {_trait(m)} with p < {_g(s['p1'])} into independent loci {how}: {s['n_index']:,} loci."
    if c == "cojo":
        return (f"Selected independent signals of {s['trait']} stepwise with GCTA-COJO (p < {_g(s['p'])}, collinearity "
                f"r² < {_g(s['collinear'])}, {s['window_kb']:,} kb window) against the {s['panel']} panel: {s['n_signals']} signals.")
    if c == "mtcojo":
        return (f"Adjusted {s['target']} for {_and(s['covariates'])} with mtCOJO (instruments p < {_g(s['gwas_thresh'])}, "
                f"clumping r² < {_g(s['clump_r2'])}; LD panel {s['panel']}, LD scores {s['ld_scores']}): {s['n_snps']:,} SNPs.")
    if c == "gsem.ldsc":
        return (f"Estimated the genetic covariance matrix S of {_and(s['traits'])} and its sampling covariance V with "
                f"GenomicSEM's multivariable LD score regression ({s['ld_scores']}, weights {s['ld_weights']}); the traits "
                "were munged as for genor ldsc and aligned to one allele.")
    if c == "gsem.model":
        return (f"Fitted {'one common factor' if s['model'] == 'common factor' else 'a user-specified model'} to S with "
                f"GenomicSEM ({s['estimation']}; {s['identification']}): {s['model_text']}")
    if c == "mr":
        cl = s.get("clump") or {}
        how = ("used the user-supplied instrument list" if cl.get("mode") == "user-supplied instruments"
               else f"pruned by distance ({cl.get('kb', 0):,} kb)" if cl.get("mode") == "distance"
               else f"clumped by LD (r² < {_g(cl.get('r2', 0))} within {cl.get('kb', 0):,} kb)")
        methods = _methods_of(s)
        return (f"Selected instruments for {s['exposure']} at p < {_g(p['p_threshold'])} ({s.get('n_candidates', 0):,} variants) "
                f"and {how}, then harmonised with {s['outcome']}: {s.get('nsnp', 0)} instruments. Estimated the effect with "
                f"{_and(methods) if methods else 'no estimator'} ({p.get('nboot'):,} bootstrap replicates, seed {p.get('seed')}).")
    if c.startswith("pleio."):
        rel = "conditional on" if s.get("stattype") == "condfdr" else "and"
        return (f"Ran {s.get('stattype')} for {_trait(m, 'primary')} {rel} {_trait(m, 'conditional')} with pleioFDR "
                f"(FDR < {_g(s.get('fdrthresh') or 0)}, {s.get('randprune_n')} random prunings).")
    if c == "finemap.abf":
        around = f", around lead variant {p['lead']}" if p.get("lead") else ""
        return (f"Fine-mapped {s['region']} of {_trait(m)} ({s['n_variants']} variants{around}) with Wakefield approximate "
                f"Bayes factors (prior p1 = {_g(p['p1'])}, one causal variant assumed) and built a "
                f"{s['credible_set_level']:.0%} credible set.")
    if c == "coloc.abf":
        pr = s.get("priors") or {}
        return (f"Tested colocalisation of {s['trait1']} and {s['trait2']} in {s['region']} ({s['nsnps']} shared variants) "
                f"with coloc ABF (p1 = {_g(pr['p1'])}, p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}).")
    if c == "finemap.susie":
        return (f"Fine-mapped {s['region']} of {_trait(m)} with SuSiE-RSS (L = {s['L']}, {s['coverage']:.0%} credible sets, "
                f"purity ≥ {_g(s['min_abs_corr'])}) from z-scores and LD of the {s['panel']} panel ({s['panel_samples']} "
                f"{s['panel_population']} samples), N = {s['n_used']:,.0f}: {s['n_matched']} of {s['n_variants_region']} "
                f"variants matched. A kriging check compared the z-scores with that LD ({s['n_flagged']} variants flagged).")
    if c == "coloc.susie":
        pr = s.get("priors") or {}
        return (f"Fitted SuSiE-RSS to {s['trait1']} and {s['trait2']} in {s['region']} with LD of the {s['panel']} panel "
                f"({s['n_matched']} of {s['n_variants_region']} shared variants matched) and tested {s.get('n_pairs', 0)} "
                f"pair{'' if s.get('n_pairs') == 1 else 's'} of credible sets with coloc (p1 = {_g(pr['p1'])}, "
                f"p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}).")
    if c == "magma.gene":
        up, down = (p.get("window") or [None, None])[:2]
        return (f"Ran MAGMA gene analysis for {_trait(m)} ({s['n_genes']:,} genes; window {up} kb upstream, "
                f"{down} kb downstream).")
    if c == "magma.sets":
        return f"Ran MAGMA {'gene-property' if p.get('covar') else 'gene-set'} analysis ({s['n_sets']} tested)."
    if c == "genes.map":
        qd = p.get("qtl_dataset") or []
        return (f"Collected evidence for the genes of {s['n_loci']} loci (at most {p.get('top')}, smallest p first) within "
                f"{p.get('window_kb'):,} kb: nearest protein-coding gene (Ensembl), coding consequences of the candidate variants "
                f"(Ensembl VEP), Open Targets L2G scores" + (f" and eQTLs in {_and(qd)} (p < {_g(s['qtl_p'])}, eQTL Catalogue)"
                                                              if qd else "") + ".")
    if c == "qtl.fetch":
        return (f"Read {s['gene']} in {s['study']} ({s['tissue']}) over {s['region_grch38']} from the eQTL Catalogue "
                f"({s['n_variants']:,} variants after QC; GRCh38; ancestry {s.get('ancestry')}).")
    if c == "genes":
        out = (f"Mapped {s['n_loci']} loci (at most {p.get('top')}, smallest p first) to the nearest protein-coding gene "
               f"within {p.get('window_kb'):,} kb (Ensembl, {s.get('build')}): {s['n_genes']} genes."
               if s.get("n_loci") else f"Took {s['n_genes']} user-supplied genes.")
        got = []
        if s.get("annotations"):
            got.append("gene names (Ensembl) and function summaries (UniProt, via Open Targets)")
        if s.get("network"):
            got.append(f"the STRING v{s['network']['string_version']} network (score ≥ {s['network']['required_score']})")
        if s.get("enrichment"):
            got.append(f"g:Profiler enrichment (g:SCS, background: {s['enrichment']['background']})")
        if s.get("expression"):
            got.append("GTEx v8 median tissue expression")
        if s.get("cell_types"):
            got.append("Human Protein Atlas cell-type expression")
        return out + (f" Then fetched {_and(got)}." if got else "")
    return DESCRIBE.get(c, c)


def _summary_sentence(m: dict[str, Any], refs: str) -> str:
    """The step in the passive voice of a methods section, with its reference numbers."""
    s, p, c = m.get("summary") or {}, m.get("params") or {}, m["command"]
    if c == "ldsc.h2":
        lia = (f" and converted to the liability scale (population prevalence {_g(s['population_prevalence'])})"
               if s.get("h2_liability") is not None else "")
        return f"SNP heritability of {s['trait']} was estimated by LD score regression{lia}{refs}."
    if c == "ldsc.rg":
        return f"The genetic correlation between {s['trait1']} and {s['trait2']} was estimated by cross-trait LD score regression{refs}."
    if c == "ldsc.partitioned":
        return (f"The SNP heritability of {s['trait']} was partitioned over the baselineLD v2.2 annotations by stratified "
                f"LD score regression{refs}.")
    if c == "ldsc.cts":
        return (f"Heritability enrichment of {s['trait']} in cell-type or tissue annotations was tested with LDSC-SEG, "
                f"conditioning on the baseline v1.2 model{refs}.")
    if c == "clump":
        how = (f"distance pruning ({s['kb']:,} kb)" if s.get("mode") == "distance"
               else f"LD clumping (r² < {_g(s['r2'])}, {s['kb']:,} kb)")
        return f"Independent loci for {_trait(m)} were defined by {how} of variants with p < {_g(s['p1'])}{refs}."
    if c == "cojo":
        return (f"Independent signals of {s['trait']} were selected by stepwise conditional and joint analysis "
                f"(GCTA-COJO, p < {_g(s['p'])}) with LD from the {s['panel']} reference panel{refs}.")
    if c == "mtcojo":
        return (f"Effects on {s['target']} were adjusted for {_and(s['covariates'])} by mtCOJO, with the covariate "
                f"effects estimated by GSMR or, with too few instruments, by LD score regression{refs}.")
    if c == "gsem.ldsc":
        return (f"Genetic and sampling covariance matrices of {_and(s['traits'])} were estimated by multivariable LD score "
                f"regression in Genomic SEM{refs}.")
    if c == "gsem.model":
        return (f"A {s['model']} was fitted to the genetic covariance matrix by {s['estimation']} estimation in Genomic "
                f"SEM (lavaan){refs}.")
    if c == "mr":
        methods = _methods_of(s)
        return (f"The effect of {s['exposure']} on {s['outcome']} was estimated by two-sample Mendelian randomisation with "
                f"{s.get('nsnp')} instruments (p < {_g(p['p_threshold'])}) using {_and(methods) if methods else 'no estimator'}; "
                "heterogeneity (Cochran's Q), the MR-Egger intercept, instrument strength (F) and Steiger directionality "
                f"were assessed, and reporting followed STROBE-MR{refs}.")
    if c.startswith("pleio."):
        return f"{s.get('stattype')} analysis of {_trait(m, 'primary')} and {_trait(m, 'conditional')} used pleioFDR{refs}."
    if c == "finemap.abf":
        return (f"The region {s['region']} of {_trait(m)} was fine-mapped with Wakefield approximate Bayes factors "
                f"assuming one causal variant (prior p1 = {_g(p['p1'])}), giving a {s['credible_set_level']:.0%} credible set{refs}.")
    if c == "coloc.abf":
        pr = s.get("priors") or {}
        return (f"Colocalisation of {s['trait1']} and {s['trait2']} at {s['region']} was tested with coloc ABF "
                f"(p1 = {_g(pr['p1'])}, p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}){refs}.")
    if c == "finemap.susie":
        return (f"The region {s['region']} of {_trait(m)} was fine-mapped with SuSiE-RSS (L = {s['L']}, coverage "
                f"{s['coverage']:.0%}) using out-of-sample LD from the {s['panel']} reference panel, after checking the "
                f"z-scores against that LD{refs}.")
    if c == "coloc.susie":
        pr = s.get("priors") or {}
        return (f"Colocalisation of {s['trait1']} and {s['trait2']} at {s['region']} was tested between SuSiE credible "
                f"sets with coloc-SuSiE (p1 = {_g(pr['p1'])}, p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}){refs}.")
    if c.startswith("magma."):
        return f"{'Gene-based association' if c == 'magma.gene' else 'Gene-set or gene-property association'} was tested with MAGMA{refs}."
    if c == "genes.map":
        return (f"Genes at {s['n_loci']} loci were compared on four evidence types (nearest protein-coding gene, coding "
                "consequence of the candidate variants, Open Targets L2G score" + (", eQTL" if s.get("qtl_datasets") else "")
                + f"), counting the types that support each gene{refs}.")
    if c == "qtl.fetch":
        return f"eQTL summary statistics of {s['gene']} in {s['study']} ({s['tissue']}) were read from the eQTL Catalogue{refs}."
    if c == "genes":
        out = ("Loci were mapped to the nearest protein-coding gene" if s.get("n_loci") else "A user-supplied gene list was annotated")
        parts = []
        if s.get("network"):
            parts.append(f"protein interactions from STRING v{s['network']['string_version']} (score ≥ {s['network']['required_score']})")
        if s.get("enrichment"):
            parts.append(f"functional enrichment from g:Profiler (g:SCS; background: {s['enrichment']['background']})")
        if s.get("expression") or s.get("cell_types"):
            parts.append("tissue and cell-type expression from " + _and(
                [x for k, x in (("expression", "GTEx v8"), ("cell_types", "the Human Protein Atlas")) if s.get(k)]))
        return out + (", with " + _and(parts) if parts else "") + refs + "."
    if c == "sumstats.liftover":
        return f"{_trait(m)} was lifted from {s['from']} to {s['to']} with UCSC chain files{refs}."
    if c == "meta":
        return f"{s['n_studies']} GWAS were meta-analysed ({s['scheme']}){refs}."
    return ""


def _methods(runs: Runs, cite_no: dict[str, int]) -> str:
    order = sorted(range(len(runs)), key=lambda i: runs[i][1].get("started") or "")
    step_of = {runs[i][0].resolve(): k for k, i in enumerate(order, 1)}
    steps = []
    for k, i in enumerate(order, 1):
        d, m = runs[i]
        name = _step_name(m)
        try:
            text = _step_text(m) if m["status"] == "ok" else (
                f"Did not finish: {(m.get('error') or {}).get('code')}: {(m.get('error') or {}).get('message')}")
        except (KeyError, TypeError, ValueError, IndexError):
            text = DESCRIBE.get(m["command"], m["command"])
        src = sorted({step_of[q] for i_ in m.get("inputs", []) if (q := Path(i_["path"]).resolve().parent) in step_of
                      and step_of[q] != k})
        uses = []
        if src:
            uses.append("Input from " + _and([f'<a href="#step{j}">step {j}</a>' for j in src]) + ".")
        if m.get("refdata"):
            uses.append("Reference data: " + "; ".join(
                e(f"{r['name']} ({', '.join(x for x in (r.get('build'), r.get('ancestry')) if x)}; {r.get('licence', 'licence not recorded')})")
                for r in m["refdata"]) + ".")
        if m.get("backends"):
            uses.append("Tools: " + "; ".join(e(f"{b['name']} {b.get('version') or '(version not reported)'}") for b in m["backends"]) + ".")
        nums = sorted({cite_no[c["key"]] for c in m.get("citations", []) if c["key"] in cite_no and c["key"] != "genor"})
        if nums:
            uses.append("References: " + ", ".join(f'<a href="#ref{j}">[{j}]</a>' for j in nums) + ".")
        rows: list[tuple[str, Any]] = [("Run directory", d.name), ("Command", m["command"]), ("Status", m["status"]),
                                       ("Started", m.get("started")), ("Finished", m.get("finished")),
                                       ("GeNor version", m.get("genor_version"))]
        pf = m.get("platform") or {}
        rows.append(("Platform", f"Python {pf.get('python')}, {pf.get('system')} {pf.get('machine')}"))
        rows += [(f"Input ({i_['role']})", _short(i_["path"]) + (f"  sha256 {i_['sha256']}" if i_.get("sha256") else ""))
                 for i_ in m.get("inputs", [])]
        rows += [(f"Parameter {k_}", v) for k_, v in (m.get("params") or {}).items() if v is not None]
        steps.append(f'<li class="step" id="step{k}"{_o(f"{k}. {name}")}><span class="no">{k}</span><div>'
                     f'<h3>{e(name)} <span class="cmd">{e(_label(d, m))}</span></h3><p>{e(text)}</p>'
                     + (f'<p class="uses">{" ".join(uses)}</p>' if uses else "")
                     + f"<details><summary>Parameters, inputs and platform</summary>{_kv(rows)}</details></div></li>")
    return ('<p class="lead">What was done, in the order the runs were made. Each run directory holds a '
            "<code>manifest.json</code> with the same information in full.</p>"
            f'<ol class="steps">{"".join(steps)}</ol>'
            f'<h3 id="methods-summary"{_o("Methods summary")}>Methods summary</h3>' + f"<p>{e(methods_summary(runs, cite_no))}</p>"
            '<p class="note">Assembled only from the run manifests; numbers in brackets refer to the References tab. '
            "Check it against your study before reuse.</p>")


def methods_summary(runs: Runs, cite_no: dict[str, int]) -> str:
    ok = sorted([m for _, m in runs if m["status"] == "ok"], key=lambda m: m.get("started") or "")

    def refs(m: dict[str, Any]) -> str:
        nums = sorted({cite_no[c["key"]] for c in m.get("citations", []) if c["key"] in cite_no and c["key"] != "genor"})
        return f" [{', '.join(map(str, nums))}]" if nums else ""

    out = []
    loads = [m for m in ok if m["command"] == "sumstats.load"]
    if loads:
        desc = []
        for m in loads:
            s = m["summary"]
            n = (f"{s['n_cases']:,.0f} cases and {s['n_controls']:,.0f} controls" if s.get("n_cases")
                 else f"N = {s['n']:,.0f}" if s.get("n") else "N not given")
            desc.append(f"{s['trait']} ({n}, {s.get('ancestry') or 'ancestry not stated'}, {s.get('build')})")
        qc = {(m["params"].get("maf"), m["params"].get("info"), bool(m["params"].get("drop_mhc"))) for m in loads}
        maf, info, mhc = next(iter(qc))
        qtxt = (f"QC: MAF ≥ {_g(maf)}, INFO ≥ {_g(info)}; MHC {'removed' if mhc else 'kept'}" if len(qc) == 1
                else "per-trait QC thresholds as listed in the steps above")
        out.append(f"Summary statistics for {_and(desc)} were processed with GeNor {loads[0].get('genor_version')} "
                   f"({qtxt}){refs(loads[0])}.")
    for m in ok:
        if m["command"] != "sumstats.load":
            try:
                out.append(_summary_sentence(m, refs(m)))
            except (KeyError, TypeError, ValueError, IndexError):
                continue
    rd = {r["name"]: r.get("licence", "") for m in ok for r in m.get("refdata", [])}
    if rd:
        out.append("Reference data: " + "; ".join(f"{k} ({v})" if v else k for k, v in rd.items()) + ".")
    bk = {f"{b['name']} {b.get('version') or ''}".strip() for m in ok for b in m.get("backends", [])}
    if bk:
        out.append("External tools: " + ", ".join(sorted(bk)) + ".")
    out.append("All inputs are identified by SHA-256 checksums in the run manifests.")
    return " ".join(x for x in out if x)


# ------------------------------------------------------------------ results


def _facts(rows: list[tuple[str, str] | tuple[str, str, str | None]]) -> str:
    """Labelled values; a third item names a severity shown beside the value."""
    return '<dl class="facts">' + "".join(
        f"<div><dt>{e(r[0])}</dt><dd>{e(r[1])}{' ' + _sev(r[2]) if len(r) > 2 and r[2] else ''}</dd></div>"
        for r in rows) + "</dl>"


def _gsem_fit(f: dict[str, Any]) -> str:
    if not f.get("df"):
        return "saturated (df = 0), fit not testable"
    return (f"χ²({_num(f['df'])}) = {f['chisq']:.2f} ({_p(f.get('p_chisq'))}), CFI {f['CFI']:.3f}, "
            f"SRMR {f['SRMR']:.3f}")


def _flag(m: dict[str, Any], code: str) -> str | None:
    return next((w["severity"] for w in m.get("warnings", []) if w["code"] == code), None)


def _block(d: Path, m: dict[str, Any]) -> tuple[str, set[str]]:
    """The dedicated part of a run's result block, and the output keys it has already shown."""
    s, c = m.get("summary") or {}, m["command"]
    files = dict((k, p) for k, p in _files(d, m) if p.is_file())
    if m["status"] != "ok":
        return "", set()
    if c == "sumstats.load":
        qc = s.get("qc") or {}
        removed = ", ".join(f"{k.replace('_', ' ')} {v:,}" for k, v in (qc.get("removed") or {}).items() if v) or "none"
        flags = ", ".join(f"{k.replace('_', ' ')} {v:,}" for k, v in (qc.get("flags") or {}).items() if v) or "none"
        return _facts([("Variants read", _int(qc.get("n_input"))), ("Variants after QC", _int(s.get("n_variants"))),
                       ("Removed", removed), ("Flagged, kept", flags),
                       ("Genome-wide significant (p < 5e-8)", _int(s.get("n_genome_wide_sig"))),
                       ("λGC", f"{s['lambda_gc']:.3f}", _flag(m, "inflation_high")),
                       ("λ1000", _num(qc.get("lambda_1000"))), ("Mean χ²", f"{s['mean_chi2']:.3f}"),
                       ("Smallest p", _num(qc.get("min_p"))),
                       ("Build", f"{s.get('build')}{' (inferred)' if s.get('build_inferred') else ''}"),
                       ("Ancestry", str(s.get("ancestry"))), ("Trait type", str(s.get("trait_type")))]), set()
    if c == "ldsc.h2":
        rows = [("SNP h² (observed scale)", _se(s["h2_observed"], s.get("h2_observed_se")))]
        if s.get("h2_liability") is not None:
            rows.append(("SNP h² (liability scale)", _se(s["h2_liability"], s.get("h2_liability_se"))
                         + f"; population prevalence {_g(s['population_prevalence'])}, sample {_g(s['sample_prevalence'])}"))
        rows += [("LDSC intercept", _se(s["intercept"], s.get("intercept_se"))),
                 ("Ratio", _se(s["ratio"], s.get("ratio_se")) if s.get("ratio") is not None else "n/a"),
                 ("h² z", f"{s['h2_z']:.1f}"), ("Mean χ²", f"{s['mean_chi2']:.3f}"), ("λGC", f"{s['lambda_gc']:.3f}"),
                 ("SNPs", _int(s.get("n_snps")), _flag(m, "ldsc_few_snps"))]
        return _facts(rows), {"h2"}
    if c == "ldsc.rg":
        rows = [("rg", _se(s["rg"], s.get("rg_se"))), ("z", f"{s['z']:.2f}"), ("Significance", _p(s.get("p"))),
                ("Genetic covariance", _se(s["gencov"], s.get("gencov_se"), 4)),
                ("Cross-trait intercept", _se(s["gencov_intercept"], s.get("gencov_intercept_se"))
                 + (f", {_p(s['gencov_intercept_p'])}" if s.get("gencov_intercept_p") is not None else "")),
                ("SNPs", _int(s.get("n_snps")))]
        per = pd.DataFrame([{"trait": s[f"trait{i}"], "h2_observed": round(h["h2_observed"], 4),
                             "h2_observed_se": round(h["h2_observed_se"], 4),
                             "h2_liability": round(h["h2_liability"], 4) if h.get("h2_liability") is not None else None,
                             "intercept": round(h["intercept"], 4), "intercept_se": round(h["intercept_se"], 4)}
                            for i in (1, 2) if (h := s.get(f"h2_trait{i}"))]).dropna(axis=1, how="all")
        return _facts(rows) + ("<h4>Heritability of each trait in this run</h4>" + _table(per, f"{d.name}_h2") if len(per) else ""), {"rg"}
    if c == "ldsc.partitioned":
        rows = [("Model", s["model"]), ("Total SNP h² (observed scale)", _se(s["h2_observed"], s.get("h2_observed_se")))]
        if s.get("h2_liability") is not None:
            rows.append(("Total SNP h² (liability scale)", _se(s["h2_liability"], s.get("h2_liability_se"))))
        rows += [("LDSC intercept", _se(s["intercept"], s.get("intercept_se"))), ("Mean χ²", f"{s['mean_chi2']:.3f}"),
                 ("λGC", f"{s['lambda_gc']:.3f}"), ("SNPs", _int(s.get("n_snps")), _flag(m, "ldsc_few_snps"))]
        out = _facts(rows)
        if "table" in files:
            df = pd.read_csv(files["table"], sep="\t").sort_values("Enrichment_p", na_position="last")
            out += ("<h4>Categories by enrichment p</h4>" + _table(
                df.head(MAX_ROWS), f"{d.name}_partitioned",
                "Enrichment = proportion of h² / proportion of SNPs; its p tests enrichment. Coefficient z tests the "
                "category's contribution beyond the other annotations (τ*); |z| > 1.96 is nominal."))
        return out, {"table"}
    if c == "ldsc.cts":
        out = _facts([("Cell types tested", _int(s["n_tested"])), ("Bonferroni threshold", _g(s["bonferroni_p"]))])
        if "table" in files:
            df = pd.read_csv(files["table"], sep="\t")
            out += "<h4>Cell types by p</h4>" + _table(df.head(MAX_ROWS), f"{d.name}_cell_types")
        return out, {"table"}
    if c == "clump":
        how = "distance pruning (no LD)" if s.get("mode") == "distance" else f"LD clumping, panel {s.get('panel')}"
        return _facts([("Method", how, _flag(m, "distance_clumping")), ("Index p threshold", _g(s["p1"])),
                       ("Window", f"{s['kb']:,} kb"), ("r²", _g(s["r2"]) if s.get("mode") != "distance" else "not used"),
                       ("Independent loci", _int(s.get("n_index")))]), set()
    if c == "cojo":
        rows = [("Trait", s["trait"]), ("Panel", f"{s['panel']} ({s['panel_population']})", _flag(m, "cojo_small_reference")),
                ("Selection p", _g(s["p"])), ("Collinearity r²", _g(s["collinear"])), ("Window", f"{s['window_kb']:,} kb"),
                ("Region", s.get("region") or "every chromosome with a hit"), ("Variants over the threshold", _int(s["n_candidates"])),
                ("Independent signals", _int(s["n_signals"]))]
        out = _facts(rows)
        if "independent_signals" in files:
            df = pd.read_csv(files["independent_signals"], sep="\t")
            if len(df):
                out += "<h4>Independent signals</h4>" + _table(df.head(MAX_ROWS), f"{d.name}_signals")
        return out, {"independent_signals"}
    if c == "mtcojo":
        rows = [("Target", s["target"]), ("Covariates", _and(s["covariates"])),
                ("Panel", f"{s['panel']} ({s['panel_population']})", _flag(m, "cojo_small_reference")),
                ("LD scores", f"{s['ld_scores']}, {s['ld_weights']}"), ("Instrument p", _g(s["gwas_thresh"])),
                ("Instrument clumping r²", _g(s["clump_r2"]), _flag(m, "mtcojo_few_instruments")),
                ("SNPs adjusted", _int(s["n_snps"])), ("Adjusted p < 5e-8", _int(s["n_significant_bC"]))]
        g = pd.DataFrame(s.get("gsmr") or [])
        return _facts(rows) + ("<h4>Effect of each covariate on the target (GSMR bxy)</h4>" + _table(g, f"{d.name}_gsmr")
                               if len(g) else "") + '<p class="note">The adjusted table is mtcojo.tsv.gz (in Files).</p>', {"mtcojo"}
    if c == "gsem.ldsc":
        rows = [("Traits", _and(s["traits"])), ("Ancestry", str(s["ancestry"])),
                ("LD scores", f"{s['ld_scores']}, {s['ld_weights']}"),
                ("Smallest eigenvalue of S", f"{s['min_eigenvalue_S']:.3g}", _flag(m, "gsem_s_not_positive_definite"))]
        h2 = pd.DataFrame(s["h2"])[["trait", "h2", "h2_se", "h2_z", "intercept", "scale"]].round(4)
        rg = {(r["trait1"], r["trait2"]): f"{r['rg']:.2f} ({r['rg_se']:.2f})" for r in s["rg"] if r.get("rg") is not None}
        mat = pd.DataFrame([{"trait": a, **{b: "1" if a == b else rg.get((a, b)) or rg.get((b, a)) for b in s["traits"]}}
                            for a in s["traits"]])
        return (_facts(rows) + "<h4>Genetic correlations, rg (SE)</h4>" + _table(mat, f"{d.name}_rg_matrix")
                + "<h4>SNP heritability of each trait</h4>" + _table(h2, f"{d.name}_h2",
                "Liability scale for binary traits with a population prevalence; GenomicSEM's estimator (no "
                "two-step), so values differ slightly from genor ldsc h2.")), {"rg", "h2"}
    if c == "gsem.model":
        f = s["fit"]
        rows = [("Model", s["model_text"]), ("Estimation", s["estimation"]), ("Identification", s["identification"]),
                ("Fit", _gsem_fit(f), _flag(m, "gsem_saturated")), ("AIC", _num(f.get("AIC")))]
        out = _facts(rows)
        if "parameters" in files:
            out += "<h4>Parameters</h4>" + _table(pd.read_csv(files["parameters"], sep="\t"), f"{d.name}_parameters",
                                                  "est/se: unstandardised; std_est/std_se: standardised (GenomicSEM). "
                                                  "Loadings depend on the model; a factor is not a causal claim.")
        return out, {"parameters", "fit", "fit_table", "model"}
    if c == "mr":
        return _mr_block(d, m, files), {"harmonised", "results", "single_snp", "leave_one_out", "strobe_mr",
                                        "scatter", "forest", "funnel", "leave_one_out_plot"}
    if c == "finemap.abf":
        rows = [("Region", s["region"]), ("Trait", _trait(m)), ("Variants in region", _int(s.get("n_variants"))),
                ("Credible set", f"{s['credible_set_level']:.0%} level, {s['credible_set_size']} variant"
                 + ("" if s["credible_set_size"] == 1 else "s")),
                ("Top variant", f"{s['top_variant']} (posterior probability {s['top_pp']:.3f})"),
                ("Posterior of no association", _pp(s.get("pp_null", 0))),
                ("Prior SD of effect", f"{s['sd_prior']:.3f}" if s.get("sd_prior") is not None else "n/a")]
        out = _facts(rows)
        if "finemap" in files:
            df = pd.read_csv(files["finemap"], sep="\t")
            cs = df[df["variant_id"].isin(s.get("credible_set") or [])].sort_values("PP", ascending=False)
            out += (f"<h4>Credible set ({len(cs)} variant{'' if len(cs) == 1 else 's'})</h4>"
                    + _table(cs.head(MAX_ROWS), f"{d.name}_credible_set",
                             f"Full table of {len(df)} variants: {files['finemap'].name} (in Files)"))
        return out, {"finemap"}
    if c == "coloc.abf":
        pr = s.get("priors") or {}
        labels = [("PP.H0", "neither trait associated"), ("PP.H1", f"{s['trait1']} only"), ("PP.H2", f"{s['trait2']} only"),
                  ("PP.H3", "both, distinct causal variants"), ("PP.H4", "both, one shared causal variant")]
        bars = "".join(
            f'<div class="bar-row" title="{e(k)} = {s[k]:.3g}"><span class="bar-label"><small>{e(k)}</small>{e(t)}</span>'
            f'<span class="bar-track"><span class="bar" style="width:{100 * s[k]:.1f}%;background:var(--s1)"></span></span>'
            f'<span class="bar-val">{_pp(s[k])}</span></div>' for k, t in labels)
        out = (f'<p class="interp">{e(s.get("interpretation", ""))}</p>' + _facts([
            ("Region", s["region"]), ("Traits", f"{s['trait1']} and {s['trait2']}"), ("Shared variants", _int(s.get("nsnps"))),
            ("Priors", f"p1 = {_g(pr['p1'])}, p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}"),
            ("Top shared variant", str(s.get("top_shared_variant")))])
            + f'<h4>Posterior probabilities</h4><div class="pp">{bars}</div>'
            + _table(pd.DataFrame([{"hypothesis": k, "meaning": t, "posterior": s[k]} for k, t in labels]),
                     f"{d.name}_posteriors", "Posteriors sum to 1. PP.H4 > 0.8 is the usual convention for a shared variant."))
        return out, set()
    if c == "finemap.susie":
        return _susie_block(d, m, files), {"variants", "credible_sets", "locus_plot", "diagnostics"}
    if c == "coloc.susie":
        return _coloc_susie_block(d, m, files), {k for k in files if k != "coloc_pairs"} | {"coloc_pairs"}
    if c.startswith("pleio."):
        return _facts([("Statistic", str(s.get("stattype"))), ("FDR threshold", _g(s.get("fdrthresh") or 0)),
                       ("Loci", _num(s.get("n_loci")) if s.get("n_loci") is not None else "not run"),
                       ("Random prunings", _int(s.get("randprune_n"))),
                       ("Traits", f"{_trait(m, 'primary')} given {_trait(m, 'conditional')}")]), set()
    if c == "magma.gene":
        top = pd.DataFrame(s.get("top_genes") or [])
        return _facts([("Genes tested", _int(s.get("n_genes"))), ("Bonferroni threshold", f"p < {s['bonferroni_p']:.2g}"),
                       ("Genes below it", _int(s.get("n_sig")))]) + (
            "<h4>Smallest p-values</h4>" + _table(top, f"{d.name}_top_genes") if len(top) else ""), set()
    if c == "magma.sets":
        top = pd.DataFrame(s.get("top") or [])
        return _facts([("Sets or properties tested", _int(s.get("n_sets")))]) + (
            "<h4>Smallest p-values</h4>" + _table(top, f"{d.name}_top_sets") if len(top) else ""), set()
    if c == "genes.map":
        loc = pd.DataFrame([{"locus": x["locus"], "candidates": f"{x['n_candidates']} ({x['candidate_source'].replace('_', ' ')})",
                             "genes with evidence": x["n_genes"],
                             "most evidence types": ", ".join(f"{g['gene']} ({g['n_evidence']})" for g in x["top"])}
                            for x in s["loci"]])
        return _facts([("Loci", _int(s.get("n_loci"))), ("Window", f"{s.get('window_kb'):,} kb"),
                       ("eQTL datasets", ", ".join(s.get("qtl_datasets") or []) or "none"),
                       ("Lookup failures", ", ".join(s.get("lookup_failures") or []) or "none",
                        "warning" if s.get("lookup_failures") else None)]
                      ) + ('<p class="note">Genes are listed by the number of evidence types that support them (nearest gene, '
                           "coding consequence, L2G, eQTL). An eQTL at a candidate variant is not colocalisation, and the "
                           "nearest gene is a hypothesis.</p><h4>Per locus</h4>" + _table(loc, f"{d.name}_loci")), set()
    if c == "qtl.fetch":
        return _facts([("Dataset", f"{s['dataset']}: {s['study']}, {s['tissue']}, {s['condition']}"),
                       ("Quantification", str(s["quant_method"])), ("Sample size", _int(s.get("sample_size"))),
                       ("Gene", f"{s['gene']} ({s['gene_id']})"), ("Region (GRCh38)", s["region_grch38"]),
                       ("Variants after QC", _int(s.get("n_variants"))), ("Ancestry (stated by the user)", str(s.get("ancestry")))]
                      ), {"rows"}
    if c == "genes":
        net, enr, a = s.get("network") or {}, s.get("enrichment") or {}, s.get("annotations") or {}
        return _facts([("Mapping", str(s.get("mapping"))), ("Genes", _int(s.get("n_genes"))),
                       ("Named / with function summary", f"{a.get('n_named', 'n/a')} / {a.get('n_with_function', 'n/a')}"),
                       ("STRING interactions", _int(net.get("n_edges")) if net else "not available"),
                       ("Enriched terms", _int(enr.get("n_terms")) if enr else "not available",
                        _flag(m, "enrichment_default_background")),
                       ("GTEx genes matched", _int((s.get("expression") or {}).get("n_genes_matched")) if s.get("expression") else "not installed"),
                       ("HPA genes matched", _int((s.get("cell_types") or {}).get("n_genes_matched")) if s.get("cell_types") else "not installed")]
                      ) + '<p class="note">The gene table, network, enrichment and expression views are in the Genes, Network, Pathways and Tissues &amp; cells tabs.</p>', set(files)
    return "", set()


def _susie_fit_rows(m: dict[str, Any], f: dict[str, Any], who: str = "") -> list[tuple[str, str] | tuple[str, str, str | None]]:
    """Fit, convergence and LD-check facts of one SuSiE-RSS fit (a trait's ``summary`` or ``trait*_fit``)."""
    k = f["n_credible_sets"]
    sets = ", ".join(f"{c['cs']} ({c['size']})" for c in sorted(f.get("credible_sets") or [], key=lambda c: int(str(c["cs"])[1:])))
    return [(f"{who}Credible sets", f"{k} at {f['coverage']:.0%} coverage, purity ≥ {_g(f['min_abs_corr'])}"
             + (f": {sets}" if k else ""), _flag(m, "susie_no_credible_set") if not k else None),
            (f"{who}Fit", f"L = {f['L']}, N = {f['n_used']:,.0f}; "
             + (f"converged in {f['niter']} iterations" if f["converged"] else f"did not converge in {f['niter']} iterations"),
             _flag(m, "susie_not_converged") if not f["converged"] else None),
            (f"{who}LD check (kriging)", f"λ = {f['lambda']:.3g}; {f['n_flagged']} variant{'' if f['n_flagged'] == 1 else 's'} flagged"
             + (f" (e.g. {', '.join(f['flagged_variants'][:3])})" if f["flagged_variants"] else ""),
             _flag(m, "ld_mismatch_suspected"))]


def _susie_tables(d: Path, files: dict[str, Path], pre: str, tag: str, collapse_variants: bool) -> str:
    """Credible-set, per-variant and diagnostics tables of one fit; the diagnostics (one row per variant) open on request."""
    out = ""
    if (k := f"{pre}credible_sets") in files:
        cs = pd.read_csv(files[k], sep="\t")
        out += f"<h4>Credible sets{e(tag)}</h4>" + (
            _table(cs, f"{d.name}_{pre}credible_sets", "purity = min_abs_corr; lead_pip is the posterior inclusion "
                   "probability of the lead variant") if len(cs) else '<p class="note">No credible set.</p>')
    more = ""
    if (k := f"{pre}variants") in files:
        v = pd.read_csv(files[k], sep="\t").sort_values("pip", ascending=False)
        tbl = (f"<h4>Per-variant results{e(tag)}</h4>" + _table(
            v.head(MAX_ROWS), f"{d.name}_{pre}variants", f"{min(len(v), MAX_ROWS)} of {len(v)} variants, highest PIP first"
            + (f"; the full table is {files[k].name} in the run directory" if len(v) > MAX_ROWS else "")))
        if collapse_variants:
            more += tbl
        else:
            out += tbl
    if (k := f"{pre}diagnostics") in files:
        g = pd.read_csv(files[k], sep="\t")
        g = g.assign(_o=~g["flagged"].astype(bool), _a=g["z_std_diff"].abs().fillna(0) * -1).sort_values(["_o", "_a"]).drop(columns=["_o", "_a"])
        more += (f"<h4>LD diagnostics{e(tag)}</h4>" + _table(
            g.head(MAX_ROWS), f"{d.name}_{pre}diagnostics", f"Flagged variants first, then by |z_std_diff|; "
            f"{min(len(g), MAX_ROWS)} of {len(g)} variants. Flags mark z-scores the panel LD does not explain."))
    if more:
        out += f"<details><summary>{'Per-variant results and ' if collapse_variants else ''}LD diagnostics{e(tag)}</summary>{more}</details>"
    return out


def _susie_block(d: Path, m: dict[str, Any], files: dict[str, Path]) -> str:
    s = m["summary"]
    rows = [("Region", s["region"]), ("Trait", _trait(m)),
            ("Variants matched to the panel", f"{s['n_matched']} of {s['n_variants_region']} ({s['fraction_matched']:.1%})",
             _flag(m, "low_panel_overlap")),
            ("LD panel", f"{s['panel']}, {s['panel_samples']} {s['panel_population']} samples", _flag(m, "small_ld_panel"))]
    out = [_facts(rows + _susie_fit_rows(m, s))]
    if "locus_plot" in files:
        out.append(f'<div class="figs">{_img(files["locus_plot"], "locus_plot")}</div>')
    out.append(_susie_tables(d, files, "", "", False))
    return "".join(out)


def _coloc_susie_block(d: Path, m: dict[str, Any], files: dict[str, Path]) -> str:
    s = m["summary"]
    pr = s.get("priors") or {}
    t1, t2 = s["trait1"], s["trait2"]
    out = [f'<p class="interp">{e(s.get("interpretation", ""))}</p>',
           _facts([("Region", s["region"]), ("Traits", f"{t1} and {t2}"),
                   ("Variants matched to the panel", f"{s['n_matched']} of {s['n_variants_region']} ({s['fraction_matched']:.1%})",
                    _flag(m, "low_panel_overlap")),
                   ("Priors", f"p1 = {_g(pr['p1'])}, p2 = {_g(pr['p2'])}, p12 = {_g(pr['p12'])}"),
                   ("LD panel", f"{s['panel']}, {s['panel_samples']} {s['panel_population']} samples", _flag(m, "small_ld_panel")),
                   *_susie_fit_rows(m, s["trait1_fit"], f"{t1}: "), *_susie_fit_rows(m, s["trait2_fit"], f"{t2}: ")])]
    if "coloc_pairs" in files:
        df = pd.read_csv(files["coloc_pairs"], sep="\t").rename(columns={"cs1": f"{t1} set", "cs2": f"{t2} set"})
        out.append("<h4>Credible-set pairs</h4>" + _table(
            df, f"{d.name}_pairs", "One row per pair of credible sets. PP.H0 to PP.H4 sum to 1; PP.H4 > 0.8 is the usual "
            "convention for a shared causal variant. hit = the set's lead variant and its PIP."))
    if s.get("prior_note"):
        out.append(f'<p class="note">{e(s["prior_note"])}</p>')
    for pre, who in (("trait1_", t1), ("trait2_", t2)):
        out.append(_susie_tables(d, files, pre, f" ({who})", True))
    return "".join(out)


def _mr_block(d: Path, m: dict[str, Any], files: dict[str, Path]) -> str:
    s = m["summary"]
    binary = s.get("main_or") is not None
    cl, h = s.get("clump") or {}, s.get("harmonisation") or {}
    how = ("user-supplied list" if cl.get("mode") == "user-supplied instruments"
           else f"distance pruning, {cl.get('kb', 0):,} kb window (no LD)" if cl.get("mode") == "distance"
           else f"LD clumping, r² < {_g(cl.get('r2', 0))} within {cl.get('kb', 0):,} kb")
    out = [f'<p class="interp">Exposure {e(s["exposure"])} → outcome {e(s["outcome"])}'
           + (" (binary outcome: estimates are log odds ratios, shown also as odds ratios)." if binary else ".") + "</p>",
           _facts([("Candidates", f"{s.get('n_candidates', 0):,} variants at p < {_g(m['params'].get('p_threshold', 5e-8))}"),
                   ("Selection", how, _flag(m, "distance_clumping")),
                   ("Instruments used", f"{s.get('nsnp')} after harmonisation"),
                   ("Harmonisation", f"{h.get('aligned', 0)} aligned, {h.get('swapped', 0)} swapped, "
                    f"{h.get('palindromic_dropped', 0)} palindromic dropped"),
                   ("Missing in outcome", _int(s.get("n_missing_in_outcome")), _flag(m, "instruments_missing_in_outcome"))])]
    rows = []
    for x in s.get("estimates", []):
        r = {"method": x["method"], "nsnp": x["nsnp"], "estimate": round(x["b"], 4), "se": round(x["se"], 4),
             "ci_95": f"{x['b'] - 1.96 * x['se']:.3f} to {x['b'] + 1.96 * x['se']:.3f}", "p": x["pval"]}
        if binary:
            r |= {"OR": round(math.exp(x["b"]), 3),
                  "OR_ci_95": f"{math.exp(x['b'] - 1.96 * x['se']):.2f} to {math.exp(x['b'] + 1.96 * x['se']):.2f}"}
        rows.append(r)
    out.append("<h4>Estimates</h4>" + _table(pd.DataFrame(rows), f"{d.name}_estimates",
                                             "95% CI = estimate ± 1.96 SE" + ("; OR = exp(estimate)" if binary else "")))
    het, eg, st, F = (s.get("heterogeneity_ivw") or {}, s.get("pleiotropy_egger") or {}, s.get("steiger") or {}, s.get("F") or {})
    sens = []
    if het:
        sens.append(("Heterogeneity (IVW Cochran's Q)", f"Q = {het['Q']:.1f} on {het['Q_df']} df, {_p(het['Q_pval'])}",
                     _flag(m, "mr_heterogeneity")))
    if eg:
        sens.append(("MR-Egger intercept", f"{eg['intercept']:.4f} (SE {eg['se']:.4f}), {_p(eg['pval'])}",
                     _flag(m, "mr_directional_pleiotropy")))
    if st:
        sens.append(("Steiger direction", ("exposure → outcome" if st["correct_causal_direction"] else "outcome → exposure")
                     + f" (r² {st['r2_exposure']:.4f} vs {st['r2_outcome']:.4f}, {_p(st['steiger_pval'])})",
                     _flag(m, "steiger_reverse") or _flag(m, "steiger_binary_approx")))
    if F:
        sens.append(("Instrument strength", f"mean F {F['F_mean']:.1f}, minimum F {F['F_min']:.1f}; "
                     f"{F.get('n_weak_F_lt_10', 0)} with F < 10", _flag(m, "weak_instruments")))
    if s.get("I2_GX") is not None:
        sens.append(("I²GX", f"{s['I2_GX']:.3f}", _flag(m, "egger_low_i2gx")))
    if "direction_consistent_across_methods" in s:
        sens.append(("Direction across methods", "consistent (IVW, MR-Egger, weighted median, weighted mode)"
                     if s["direction_consistent_across_methods"] else "not consistent"))
    sens.append(("Sample overlap", s.get("sample_overlap", "not stated")
                 + (" (stated by the user)" if s.get("sample_overlap") not in (None, "not stated") else "")))
    out.append("<h4>Sensitivity analyses</h4>" + _facts(sens))
    figs = [_img(files[k], k) for k in ("scatter", "funnel") if k in files]
    if figs:
        out.append(f'<div class="figs">{"".join(figs)}</div>')
    # one row per instrument: these grow with the instrument count, so they open on request
    tall = [_img(files[k], k) for k in ("forest", "leave_one_out_plot") if k in files]
    if tall:
        out.append(f'<details><summary>Per-instrument plots: forest and leave-one-out ({len(tall)})</summary>'
                   f'<div class="figs">{"".join(tall)}</div></details>')
    tabs = [(k, files[k]) for k in ("results", "harmonised", "single_snp", "leave_one_out") if k in files]
    if tabs:
        body = ""
        for k, p in tabs:
            df, note = _read(p)
            body += f"<h4>{e(k.replace('_', ' '))}</h4>" + _table(df, f"{d.name}_{k}", note)
        out.append(f"<details><summary>Per-method and per-instrument tables ({len(tabs)})</summary>{body}</details>")
    if "strobe_mr" in files:
        out.append(f"<details><summary>STROBE-MR checklist ({e(files['strobe_mr'].name)})</summary>{md_body(files['strobe_mr'].read_text())}</details>")
    return "".join(out)


def _results(runs: Runs) -> str:
    by_sec: dict[str, list[int]] = {}
    for n, (_, m) in enumerate(runs):
        by_sec.setdefault(SECTION_OF.get(m["command"], "other"), []).append(n)
    parts = ['<p class="lead">Each analysis under its heading, in pipeline order. Full summary values and output '
             "tables stay one click away under each block.</p>"]
    for sec in [s[0] for s in SECTIONS] + ["other"]:
        if sec not in by_sec:
            continue
        parts.append(f'<h3 class="sec" id="sec-{sec}"{_o(HEADING[sec])}>{e(HEADING[sec])}</h3>')
        if sec == "traits":
            traits = [runs[n][1]["summary"] for n in by_sec[sec] if runs[n][1]["command"] == "sumstats.load"
                      and runs[n][1]["status"] == "ok"]
            if len(traits) > 1:
                cols = {"trait": "Trait", "trait_type": "Type", "n": "N", "n_cases": "Cases", "n_controls": "Controls",
                        "ancestry": "Ancestry", "build": "Build", "n_variants": "Variants after QC",
                        "lambda_gc": "λGC", "mean_chi2": "Mean χ²", "n_genome_wide_sig": "Variants p < 5e-8"}
                df = pd.DataFrame([{v: t.get(k) for k, v in cols.items()} for t in traits]).dropna(axis=1, how="all")
                parts.append(_table(df, "traits"))
        for n in by_sec[sec]:
            d, m = runs[n]
            try:
                body, shown = _block(d, m)
            except (KeyError, TypeError, ValueError, IndexError):  # a manifest from another GeNor version
                body, shown = "", set()
            parts.append(f'<div class="card" id="run{n}"{_o(_step_name(m), level=3)}><h4 class="run">{e(_step_name(m))} '
                         f'<span class="cmd">{e(_label(d, m))}</span></h4>{body}{_rest(d, m, shown)}</div>')
    return "".join(parts)


def _rest(d: Path, m: dict[str, Any], shown: set[str]) -> str:
    """What a dedicated block did not show: the error, figures, tables and Markdown outputs, then the summary values."""
    sec = []
    if m.get("error"):
        sec.append(f'<p class="notice"><code>{e(str(m["error"].get("code")))}</code> {e(str(m["error"].get("message")))}</p>')
    files = [(k, p) for k, p in _files(d, m) if p.is_file() and k not in shown]
    figs = [_img(p, k) for k, p in files if p.suffix == ".png"]
    if figs:  # a trait's Manhattan and QQ plots side by side
        sec.append(f'<div class="figs{" qc" if m["command"] == "sumstats.load" else ""}">{"".join(figs)}</div>')
    if m["command"] != "genes":  # the gene tables have their own tabs
        for k, p in files:
            if p.name.endswith((".tsv", ".tsv.gz", ".csv")):
                df, note = _read(p)
                sec.append(f"<h4>{e(k.replace('_', ' '))}</h4>" + _table(df, f"{d.name}_{k}", note))
    for k, p in files:
        if p.suffix == ".md":
            sec.append(f"<details><summary>{e(k.replace('_', ' '))} ({e(p.name)})</summary>{md_body(p.read_text())}</details>")
    summ = [(k, v) for k, v in _flat(m.get("summary") or {}) if not k.endswith("_path")]
    if summ:
        sec.append(f"<details><summary>All summary values ({len(summ)})</summary>{_kv(summ[:80])}</details>")
    return "".join(sec)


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
    ann = tsv("gene_annotations.tsv")  # from GeNor 0.1.2; older runs have none
    if ann is not None:
        ids |= {g: i for g, i in zip(ann["gene"], ann["gene_id"], strict=True) if pd.notna(i) and pd.isna(ids.get(g))}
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


def _top(row: list[float], names: list[str], k: int = 3) -> list[str]:
    """The k highest values of one gene: where it is most expressed (descriptive, no test)."""
    best = sorted((v, n) for v, n in zip(row, names, strict=True) if v and v > 0)[::-1][:k]
    return [f"{n} ({v:,.0f})" if v >= 10 else f"{n} ({v:.2g})" for v, n in best]


def _lines(v: Any, row: dict[str, Any]) -> str:
    """One item per line; the hidden separators keep the CSV export and the filter readable."""
    return "".join(f'<div>{e(x)}<span class="sep">; </span></div>' for x in v) if isinstance(v, list) else ""


def _gene_table(d: Path, g: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, Callable[[Any, dict[str, Any]], str]]]:
    """genes.tsv joined with names, functions, top tissues and cell types, STRING partners and enriched terms."""
    genes = pd.read_csv(d / "genes.tsv", sep="\t") if (d / "genes.tsv").exists() else pd.DataFrame({"gene": []})
    ann = pd.read_csv(d / "gene_annotations.tsv", sep="\t") if (d / "gene_annotations.tsv").exists() else None
    df = genes.drop(columns=["gene_id", "chromosome", "base_pair_location", "n_protein_coding_in_window"], errors="ignore")
    if ann is not None:
        df = df.merge(ann[["gene", "name", "biotype", "function"]], on="gene", how="left")
    for key, col in (("expr", "top GTEx tissues (TPM)"), ("cells", "top cell types")):
        x = g.get(key)
        if x:
            names = x["tissues"] if key == "expr" else x["cell_types"]
            top = {gn: _top(r, names) for gn, r in zip(x["genes"], x["tpm"] if key == "expr" else x["ntpm"], strict=True)}
            df[col if key == "expr" else f"{col} ({x.get('unit', 'nTPM')})"] = df["gene"].map(top)
    partners: dict[str, set[str]] = {}
    for a, b, *_ in g["edges"]:
        partners.setdefault(str(a), set()).add(str(b))
        partners.setdefault(str(b), set()).add(str(a))
    if (d / "network.tsv").exists():
        df["STRING partners"] = df["gene"].map(lambda x: len(partners.get(str(x), ())) if pd.notna(x) else None).astype("Int64")
    terms: dict[str, list[str]] = {}
    for t in sorted(g["terms"], key=lambda t: t["p_value"]):
        for gn in (t["genes"].split(",") if isinstance(t.get("genes"), str) else []):
            if gn:
                terms.setdefault(gn, []).append(f"{t['name']} ({t['source']})")
    if any("genes" in t for t in g["terms"]):  # g:Profiler gene lists exist from GeNor 0.1.2
        df["enriched terms"] = df["gene"].map(lambda x: len(terms.get(str(x), [])) if pd.notna(x) else None).astype("Int64")
    func = df.pop("function") if "function" in df else pd.Series([None] * len(df))
    names = df.pop("name") if "name" in df else pd.Series([None] * len(df))
    kinds = df.pop("biotype") if "biotype" in df else pd.Series([None] * len(df))
    if ann is None and not terms and not partners:  # a run from before GeNor 0.1.2 without a network
        return df, {c: _lines for c in df.columns if c.startswith("top ")}
    df = df[["gene"] + [c for c in df.columns if c != "gene"]]
    df.insert(1, "name, biotype and function", [
        tuple(x if isinstance(x, str) else "" for x in (n, b, f)) + (str(gn),)
        for n, b, f, gn in zip(names, kinds, func, df["gene"], strict=True)])

    def detail(v: Any, row: dict[str, Any]) -> str:
        n, b, f, gn = v
        ts, ps = terms.get(gn, []), sorted(partners.get(gn, ()))
        first = re.split(r"(?<=\.)\s", f, maxsplit=1)[0] if f else ""
        body = (f"<p>{e(f)}</p>" if f else "") + (
            f"<p><b>Enriched terms:</b> {e('; '.join(ts))}</p>" if ts else "") + (
            f"<p><b>STRING partners:</b> {e(', '.join(ps))}</p>" if ps else "")
        label = first if len(first) < 120 else first[:117] + "..."
        label = label or ("Enriched terms and partners" if ts or ps else "")
        return (f'<div class="gname">{e(n)}<span class="sep">. </span>'
                + (f'<small>{e(b.replace("_", " "))}</small><span class="sep">. </span>' if b else "") + "</div>"
                + (f'<details class="more"><summary>{e(label)}</summary>{body}</details>' if body else ""))

    return df, {"name, biotype and function": detail} | {c: _lines for c in df.columns if c.startswith("top ")}


def _bio(runs: list[tuple[Path, dict[str, Any]]]) -> tuple[dict[str, str], list[dict[str, Any]]]:
    """Panels for the gene-level tabs and the data the template's script draws from."""
    panels = {"genes": "", "network": "", "pathways": "", "tissues": ""}
    data = []
    multi = len(runs) > 1
    for d, m in runs:
        n, g, s = len(data), _gene_data(d, m), m.get("summary") or {}
        data.append(g)
        def head(tab: str, n: int = n, name: str = d.name) -> str:
            return f'<h3 id="{tab}-run{n}"{_o(name)}>{e(name)}</h3>' if multi else ""

        lv = 3 if multi else 2  # with several gene runs the sub-headings sit under each run's heading
        df, raw = _gene_table(d, g)
        gl = {"gene": lambda v, r, ids=g["links"]: ids.get(str(v)) or gene_url(v)}
        panels["genes"] += head("genes") + f"<p>{e(str(s.get('mapping')))}: {s.get('n_genes')} genes.</p>" + (
            '<p class="note">Top tissues (GTEx v8 median TPM) and top cell types (Human Protein Atlas) are where each '
            "gene is most expressed, three per gene: "
            "a description, not a test of enrichment. Names are from Ensembl, function summaries from UniProt via "
            "Open Targets.</p>" if g["expr"] or g["cells"] or (d / "gene_annotations.tsv").exists() else "") + _table(
            df, f"{d.name}_genes", f"{len(df)} rows · gene names open Ensembl (or HGNC without an Ensembl ID), rsIDs "
            "open dbSNP · open a function summary for the full text, enriched terms and STRING partners", gl, raw)
        net, ppi = s.get("network") or {}, (s.get("network") or {}).get("ppi_enrichment") or {}
        line = (f"STRING v{e(str(net.get('string_version')))}, score ≥ {net.get('required_score')}: "
                f"{net.get('n_edges', 0)} interactions among {s.get('n_genes')} genes")
        if ppi:
            line += (f" ({ppi.get('number_of_edges')} observed against {ppi.get('expected_number_of_edges')} expected "
                     f"for a random set of this size; PPI enrichment {_p(ppi.get('p_value'), '1e-16')})")
        connected = {x for edge in g["edges"] for x in edge[:2]}
        panels["network"] += head("network") + ('<p class="note">No network is available (fewer than 2 genes, or STRING was unavailable: see the warnings).</p>'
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
            panels["pathways"] += head("pathways") + (
                f"<p>g:Profiler {e(str(enr.get('gprofiler_version')))}, g:SCS-adjusted p &lt; 0.05, background: "
                f"{e(str(enr.get('background')))}. {enr.get('n_terms')} terms in all sources.</p>"
                f'<div class="card" data-viz="terms" data-run="{n}"></div>'
                + (_table(path, f"{d.name}_pathways", f"{len(path)} terms · term IDs open QuickGO, Reactome, KEGG or "
                          "WikiPathways", tl) if len(path) else ""))
        else:
            hpa = terms
            panels["pathways"] += head("pathways") + '<p class="note">No enrichment is available (fewer than 2 genes, or g:Profiler was unavailable: see the warnings).</p>'
        tis = head("tissues")
        if g["expr"]:
            x = s.get("expression") or {}
            tis += (f'<h4 id="tissues-expr{n}"{_o("GTEx tissues", level=lv)}>Expression in GTEx v8 tissues</h4>' f"<p>Median TPM of {x.get('n_genes_matched')} mapped genes in "
                    f"{x.get('n_tissues')} tissues. This is a description of where the genes are expressed, not a test "
                    f'of enrichment. Gene names open the GTEx Portal.</p><div class="viz" data-viz="heat" data-src="expr" data-run="{n}"></div>')
        else:
            tis += ('<p class="note">No tissue expression table: install the GTEx v8 dataset (6.6 MB) with '
                    "<code>genor setup genes --yes</code> and rerun <code>genor genes run</code>.</p>")
        if g["cells"]:
            c = s.get("cell_types") or {}
            tis += (f'<h4 id="tissues-cells{n}"{_o("Single-cell types", level=lv)}>Expression in single-cell types</h4>' f"<p>{e(g['cells']['unit'])} of {e(str(c.get('n_genes_matched')))} mapped genes in "
                    f"{e(str(c.get('n_cell_types')))} cell types ({e(str(c.get('source') or 'Human Protein Atlas single cell type data'))}). "
                    "Descriptive expression, not a test of enrichment. Gene names open the Human Protein Atlas.</p>"
                    f'<div class="viz" data-viz="heat" data-src="cells" data-run="{n}"></div>')
        else:
            tis += (f'<h4 id="tissues-cells{n}"{_o("Single-cell types", level=lv)}>Expression in single-cell types</h4><p class="note">No cell-type expression table: install it with '
                    "<code>genor setup genes --yes</code> and rerun <code>genor genes run</code>.</p>")
        tis += (f'<h4 id="tissues-hpa{n}"{_o("HPA enrichment", level=lv)}>Tissue and cell-type enrichment (Human Protein Atlas, via g:Profiler)</h4>'
                + (f'<div class="card" data-viz="hpa" data-run="{n}"></div>' + _table(hpa, f"{d.name}_hpa", f"{len(hpa)} terms")
                   if len(hpa) else '<p class="note">No Human Protein Atlas term passed the threshold (or HPA was not among the sources).</p>'))
        panels["tissues"] += tis
    return panels, data


# ------------------------------------------------------------------ caveats, files, references


def _caveats(runs: list[tuple[Path, dict[str, Any]]]) -> str:
    rows = [(w, d, m) for d, m in runs for w in m.get("warnings", [])]
    rows.sort(key=lambda x: list(SEVERITY).index(x[0]["severity"]) if x[0]["severity"] in SEVERITY else 9)
    out = '<p class="lead">Every warning GeNor raised, most serious first, and the questions only you can answer.</p>'
    out += f'<h3 id="caveats-warnings"{_o("Warnings")}>Warnings</h3>'
    out += ("<table><tr><th>Severity</th><th>Code</th><th>Message</th><th>Run</th></tr>" + "".join(
        f"<tr><td>{_sev(w['severity'])}</td><td><code class='wc'>{e(w['code']).replace('_', '_<wbr>')}</code></td><td>{e(w['message'])}</td>"
        f"<td>{e(_label(d, m))}</td></tr>" for w, d, m in rows) + "</table>") if rows else "<p>No warnings.</p>"
    asks = [(a, d, m) for d, m in runs for a in m.get("ask_user", [])]
    if asks:
        out += f'<h3 id="caveats-decisions"{_o("Decisions")}>Decisions for the human</h3>' + "<table><tr><th>Question</th><th>Why it matters</th><th>Options</th><th>Run</th></tr>" + "".join(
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


# ------------------------------------------------------------------ outline of the open tab

_OUTLINE_TAG = re.compile(r'<\w+\s[^>]*\sdata-ol="[^"]*"[^>]*>')


def _outline(panels: list[tuple[str, str, str]]) -> str:
    """"On this page" for each tab: the headings that ``_o`` marked in its panel, sub-headings nested one level.
    Read back from the finished panels, so it cannot list a section that is not on the page; a tab with fewer
    than two sections gets no list. The script shows the list of the open tab only. Attribute values are
    already escaped; they are copied as they are."""

    def attr(tag: str, name: str) -> str:
        m = re.search(rf'\s{name}="([^"]*)"', tag)
        return m.group(1) if m else ""

    lists = []
    for pid, _, body in panels:
        items: list[tuple[str, list[str]]] = []
        for tag in _OUTLINE_TAG.findall(body):
            a = f'<a href="#{attr(tag, "id")}">{attr(tag, "data-ol")}</a>'
            if attr(tag, "data-ol-l") == "3" and items:
                items[-1][1].append(f"<li>{a}</li>")
            else:
                items.append((a, []))
        if len(items) >= 2:
            lists.append(f'<ol data-tab="{e(pid)}">' + "".join(
                f"<li>{a}" + (f'<ol>{"".join(k)}</ol>' if k else "") + "</li>" for a, k in items) + "</ol>")
    return ('<nav class="toc" id="outline" aria-labelledby="toc-h"><p class="toc-h" id="toc-h">On this page</p>'
            + "".join(lists) + "</nav>")


# ------------------------------------------------------------------ page


def render(runs: list[tuple[Path, dict[str, Any]]], out_dir: Path, title: str, cites: dict[str, str]) -> str:
    from genor.commands import example_sha256

    text = json.dumps([m for _, m in runs], default=str)
    cite_no = {k: i for i, k in enumerate(cites, 1)}
    simulated = any(h in text for h in example_sha256())
    panels: list[tuple[str, str, str]] = [("overview", "Overview", _overview(runs, simulated)),
                                          ("methods", "Methods", _methods(runs, cite_no)),
                                          ("results", "Results", _results(runs))]
    bio_runs = [(d, m) for d, m in runs if m["command"] == "genes" and m["status"] == "ok"]
    bio, data = _bio(bio_runs)
    if bio_runs:
        caution = "" if not any((m.get("summary") or {}).get("n_loci") for _, m in bio_runs) else (
            '<p class="lead">Positional mapping names the nearest protein-coding gene to each index variant. '
                   "That gene is often not the causal one, and networks and enrichments built on it inherit the "
                   "uncertainty.</p>")
        panels += [("genes", "Genes", caution + bio["genes"]), ("network", "Network", bio["network"]),
                   ("pathways", "Pathways", bio["pathways"]), ("tissues", "Tissues & cells", bio["tissues"])]
    panels += [("caveats", "Caveats", _caveats(runs)), ("files", "Files", _file_list(runs, out_dir)),
               ("references", "References", '<p class="lead">Cite GeNor and the methods and data behind each result.</p><ol>'
                + "".join(f'<li id="ref{i}">{_cite(t)}</li>' for i, t in enumerate(cites.values(), 1)) + "</ol>")]
    stamp = max((m.get("finished") or m.get("started") or "" for _, m in runs), default="")
    meta = f"{len(runs)} run{'s' if len(runs) != 1 else ''} · latest finished {stamp[:10]} · GeNor {__version__}"
    page = resources.files("genor.report").joinpath("template.html").read_text()
    # inlined once and recoloured per theme by the template's CSS; ids prefixed so they cannot clash with the page
    banner = re.sub(r'(id="|url\(#)(\w+)', r"\1gn-\2", resources.files("genor.report").joinpath("banner.svg").read_text())
    banner = banner.replace("<svg ", '<svg class="banner" ', 1)
    fill = {
        "__BANNER__": banner,
        "__TITLE__": e(title), "__META__": e(meta), "__VERSION__": e(__version__), "__NOTICE__": e(RESEARCH_USE_NOTICE),
        "__OUTLINE__": _outline(panels),
        "__NAV__": "".join(f'<button type="button" role="tab" data-tab="{i}">{e(t)}</button>' for i, t, _ in panels),
        "__PANELS__": "\n".join(f'<section class="panel" id="{i}"><h2>{e(t)}</h2>{b}</section>' for i, t, b in panels),
        "__DATA__": json.dumps(_jsonable({"genes": data}), allow_nan=False, default=str).replace("<", "\\u003c"),
    }
    return re.sub("|".join(fill), lambda mo: fill[mo.group(0)], page)
