# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Combine one or more run directories into a Markdown report and the HTML report (``html.py``).

The report states what was run, key numbers, every warning, the decisions that were
left to the human, figures, and the citations each run recorded.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from genor import RESEARCH_USE_NOTICE
from genor.report.html import HEADING, _short, findings, render
from genor.runs import read_manifest


def _flat(d: Any, prefix: str = "", depth: int = 0) -> list[tuple[str, Any]]:
    out: list[tuple[str, Any]] = []
    if isinstance(d, dict) and depth < 2:
        for k, v in d.items():
            out += _flat(v, f"{prefix}{k}." if prefix or True else k, depth + 1)
    elif isinstance(d, (list, dict)):
        s = json.dumps(d, default=str)
        out.append((prefix.rstrip("."), s if len(s) < 200 else s[:197] + "..."))
    else:
        out.append((prefix.rstrip("."), d))
    return out


def _fmt(v: Any) -> str:
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def section(run_dir: Path, out_dir: Path) -> tuple[str, list[dict[str, Any]]]:
    m = read_manifest(run_dir)
    # relative to the report, like the HTML Files tab: an absolute path would name the user's folders
    rel = lambda p: os.path.relpath(Path(p).resolve(), out_dir.resolve())  # noqa: E731
    lines = [f"## {m['command']}  ", f"Run directory: `{_short(str(Path(run_dir).resolve()))}` · status **{m['status']}** · "
             f"GeNor {m['genor_version']} · {m.get('finished') or m['started']}", ""]
    if m.get("inputs"):
        lines.append("**Inputs**")
        for i in m["inputs"]:
            lines.append(f"- {i['role']}: `{_short(i['path'])}`" + (f" (sha256 {i['sha256'][:12]}…)" if i.get("sha256") else ""))
        lines.append("")
    if m.get("refdata") or m.get("backends"):
        lines.append("**Reference data and tools**")
        for r in m.get("refdata", []):
            lines.append(f"- {r['name']}: {r.get('build', '')} {r.get('ancestry', '')} ({r.get('licence', '')})")
        for b in m.get("backends", []):
            lines.append(f"- {b['name']} {b.get('version') or ''}")
        lines.append("")
    if m.get("params"):
        lines.append("**Parameters:** " + ", ".join(f"`{k}={_fmt(_short(v))}`" for k, v in m["params"].items()
                                                    if v is not None))
        lines.append("")
    summ = [(k, v) for k, v in _flat(m.get("summary", {})) if not k.endswith("_path")]
    if summ:
        lines += ["| Result | Value |", "|---|---|"]
        lines += [f"| {k} | {_fmt(_short(v))} |" for k, v in summ[:60]]
        lines.append("")
    if m.get("warnings"):
        lines.append("**Warnings**")
        for w in m["warnings"]:
            lines.append(f"- [{w['severity']}] `{w['code']}`: {w['message']}")
        lines.append("")
    if m.get("ask_user"):
        lines.append("**Decisions for the human**")
        for a in m["ask_user"]:
            lines.append(f"- {a['question']}" + (f" ({a['why']})" if a.get("why") else ""))
        lines.append("")
    for key, path in m.get("outputs", {}).items():
        p = Path(path)
        if p.suffix == ".png" and p.exists():
            lines.append(f"![{key}]({rel(p)})")
    if (run_dir / "strobe_mr.md").exists():
        lines += ["", (run_dir / "strobe_mr.md").read_text().replace("# STROBE-MR", "### STROBE-MR")]
    if m.get("error"):
        lines.append(f"**Error:** `{m['error'].get('code')}`: {m['error'].get('message')}")
    return "\n".join(lines) + "\n", m.get("citations", [])


def build(run_dirs: list[Path], out: Path, title: str = "GeNor analysis report") -> dict[str, Any]:
    out.parent.mkdir(parents=True, exist_ok=True)
    parts = [f"# {title}", "", f"> {RESEARCH_USE_NOTICE}", ""]
    cites: dict[str, str] = {}
    runs = [(Path(d), read_manifest(d)) for d in run_dirs]
    parts += ["## Findings", ""]
    for i, f in enumerate(findings(runs), 1):
        parts.append(f"{i}. **{HEADING[f['section']]}.** {f['text']}")
        parts += [f"   - [{w['severity']}] `{w['code']}`: {w['message']}" for w in f["warnings"]]
    parts.append("")
    for d in run_dirs:
        sec, c = section(Path(d), out.parent)
        parts.append(sec)
        for x in c:
            cites.setdefault(x["key"], x.get("text", x["key"]))
    parts += ["## References", ""] + [f"{i}. {t}" for i, t in enumerate(cites.values(), 1)]
    md = "\n".join(parts) + "\n"
    out.write_text(md)
    html_path = out.with_suffix(".html")
    html_path.write_text(render(runs, out.parent, title, cites))
    return {"markdown": str(out), "html": str(html_path), "n_runs": len(run_dirs), "n_citations": len(cites)}
