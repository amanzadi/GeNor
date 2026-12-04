# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

import asyncio
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from genor import backends, refdata
from genor.errors import GenorError
from genor.planning import ANALYSES, plan


def _by(out, analysis, *traits):
    return next(e for e in out["analyses"] if e["analysis"] == analysis and e["traits"] == list(traits))


def test_plan_example_pair_facts_and_mr(loaded_pair):
    bmi, mdd = loaded_pair
    out = plan([bmi, mdd])
    json.dumps(out, allow_nan=False)  # strict JSON
    t = {x["name"]: x for x in out["traits"]}
    assert t["BMI_sim"]["n_genome_wide_sig"] == 260 and t["MDD_sim"]["n_genome_wide_sig"] == 10
    assert t["MDD_sim"]["trait_type"] == "binary" and t["MDD_sim"]["prevalence_known"] is True
    assert t["BMI_sim"]["missing"] == [] and t["MDD_sim"]["missing"] == []
    pair = out["mr"]["pairs"][0]
    assert pair["facts"]["BMI_sim"]["has_beta_se"] and pair["same_ancestry"]
    opts = [s["option"] for s in pair["suggestions"]]
    assert opts == ["BMI_sim as exposure, MDD_sim as outcome", "MDD_sim as exposure, BMI_sim as outcome",
                    "both directions (bidirectional MR), compared"]
    assert "binary" in pair["suggestions"][1]["why"]
    assert "Only the user can choose" in pair["why_the_user_decides"]
    q = [a["question"] for a in out["ask_user"]]
    assert any("exposure" in x for x in q) and any("share participants" in x for x in q)
    assert any("report contain" in x for x in q)
    # the plan never pre-fills an MR direction
    assert any("<exposure the user chose>" in s for s in out["next_steps"])
    assert out["note"].startswith("These are GeNor's simulated")


def test_availability_follows_installed_data(loaded_pair, monkeypatch):
    bmi, mdd = loaded_pair
    out = plan([bmi, mdd])
    h2 = _by(out, "ldsc.h2", "BMI_sim")
    assert not h2["available"] and "genor setup ldsc --yes" in h2["why_not"]
    assert h2["cost"]["downloads"][0]["component"] == "ldsc"
    mr = _by(out, "mr", "BMI_sim", "MDD_sim")
    assert not mr["available"] and "clump-eur" in mr["why_not"] and "--clump-mode distance" in mr["fallback"]["command"]
    assert not _by(out, "magma.gene", "BMI_sim")["available"]

    monkeypatch.setattr(refdata, "is_installed", lambda name: True)
    monkeypatch.setattr(backends, "find", lambda name: Path("/usr/bin/true"))
    out = plan([bmi, mdd])
    for a, tr in (("ldsc.h2", ["BMI_sim"]), ("ldsc.rg", ["BMI_sim", "MDD_sim"]), ("clump", ["MDD_sim"]),
                  ("mr", ["MDD_sim", "BMI_sim"]), ("pleio.conjfdr", ["BMI_sim", "MDD_sim"]),
                  ("magma.gene", ["BMI_sim"])):
        e = _by(out, a, *tr)
        assert e["available"] and e["why_not"] is None and e["cost"]["downloads"] == [], a


def test_trait_without_beta_se_or_hits_is_flagged(loaded_pair, tmp_path):
    bmi, mdd = loaded_pair
    weak = tmp_path / "weak"
    shutil.copytree(bmi, weak)
    df = pd.read_parquet(weak / "sumstats.parquet").drop(columns=["beta", "standard_error"])
    df["p_value"] = df["p_value"].clip(lower=1e-6)
    df.to_parquet(weak / "sumstats.parquet", index=False)
    meta = json.loads((weak / "sumstats.json").read_text())
    (weak / "sumstats.json").write_text(json.dumps({**meta, "trait": "Weak", "ancestry": None}))
    out = plan([weak, mdd])
    t = out["traits"][0]
    assert {m["fact"] for m in t["missing"]} >= {"beta_and_se", "genome_wide_significant_variants", "ancestry"}
    assert not _by(out, "mr", "Weak", "MDD_sim")["available"]
    assert "beta and SE" in _by(out, "mr", "MDD_sim", "Weak")["why_not"]
    assert all(s["option"].startswith("not advisable") or "caution" in s["option"]
               for s in out["mr"]["pairs"][0]["suggestions"])
    assert "ancestry" in _by(out, "ldsc.h2", "Weak")["why_not"].lower()
    assert any("genetic ancestry of the Weak" in a["question"] for a in out["ask_user"])
    assert not any(a["question"].startswith("For MR") for a in out["ask_user"])


def test_plan_reads_earlier_runs(loaded_pair):
    from genor.commands import clump_run

    bmi, mdd = loaded_pair
    clump_run(bmi, bmi.parent / "clump_bmi", mode="distance")
    out = plan([bmi, mdd, bmi.parent / "clump_bmi"])
    assert _by(out, "clump", "BMI_sim")["done"] == str(bmi.parent / "clump_bmi")
    assert _by(out, "genes", "BMI_sim")["available"]  # a clump run exists
    loci = next(a for a in out["ask_user"] if "loci" in a["question"])
    assert loci["options"] and loci["options"][0].startswith("BMI_sim: rs")


def test_plan_errors(tmp_path):
    with pytest.raises(GenorError) as e:
        plan([tmp_path])
    assert e.value.code == "not_a_trait_dir"


def test_cli_and_mcp_agree(loaded_pair):
    from fastmcp import Client

    from genor.mcp_server import mcp

    bmi, mdd = loaded_pair
    p = subprocess.run([sys.executable, "-m", "genor", "plan", str(bmi), str(mdd), "--json"],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    cli_out = json.loads(p.stdout)

    async def go():
        async with Client(mcp) as c:
            names = {t.name for t in await c.list_tools()}
            return names, (await c.call_tool("plan", {"paths": [str(bmi), str(mdd)]})).data

    names, mcp_out = asyncio.run(go())
    assert "plan" in names
    assert cli_out == json.loads(json.dumps(mcp_out)) == json.loads(json.dumps(plan([bmi, mdd])))


def test_susie_entries_and_report_names(loaded_pair, monkeypatch):
    from genor.report.html import HEADING

    bmi, mdd = loaded_pair
    out = plan([bmi, mdd])
    fm, co = _by(out, "finemap.susie", "BMI_sim"), _by(out, "coloc.susie", "BMI_sim", "MDD_sim")
    for e in (fm, co):
        assert not e["available"] and "clump-eur" in e["why_not"] and e["cost"]["downloads"][0]["component"] == "clump-eur"
        assert any("Number of effects L" in d for d in e["decisions"]) and any("meta-analysed" in d for d in e["decisions"])
        assert any("flagged" in d for d in e["decisions"])
    assert fm["command"].startswith("genor finemap susie ") and co["command"].startswith("genor coloc susie ")
    assert "Fine-mapping" in fm["adds_to_report"] and "Colocalisation" in co["adds_to_report"]
    sections = next(a for a in out["ask_user"] if a["question"].startswith("Which sections"))["options"]
    assert any(o.startswith("finemap.susie:") for o in sections) and any(o.startswith("coloc.susie:") for o in sections)
    assert any("finemap.susie (BMI_sim)" in o for o in next(
        a for a in out["ask_user"] if a["question"].startswith("Which analyses"))["options"])

    monkeypatch.setattr(refdata, "is_installed", lambda name: True)
    monkeypatch.setattr(backends, "find", lambda name: Path("/usr/bin/true"))
    out = plan([bmi, mdd])
    assert _by(out, "finemap.susie", "BMI_sim")["available"] and _by(out, "coloc.susie", "BMI_sim", "MDD_sim")["available"]

    # every heading the plan names exists in the report
    import re
    names = {n for e in out["analyses"] for n in re.findall(r"under '([^']+)'", e["adds_to_report"])}
    assert names and names <= set(HEADING.values())


def test_susie_n_from_variant_column_matches_command(loaded_pair, monkeypatch):
    from genor.planning import _susie_block, trait_facts

    monkeypatch.setattr(refdata, "is_installed", lambda name: True)
    monkeypatch.setattr(backends, "find", lambda name: Path("/usr/bin/true"))
    t = trait_facts(loaded_pair[0])
    t["n"], t["has_variant_n"] = None, False
    assert "needs N" in _susie_block(t)[0]
    t["has_variant_n"] = True  # commands._susie_n takes N from a per-variant n column
    assert _susie_block(t)[0] is None


def test_mode_question_want_skip_and_automatic(loaded_pair, monkeypatch):
    bmi, mdd = loaded_pair
    out = plan([bmi, mdd])
    first = out["ask_user"][0]
    assert first["options"] == ["guided", "automatic"] and "how do you want to work" in first["question"].lower()
    assert out["mode"] is None and out["want"] == [] and out["skip"] == []
    assert all(isinstance(e["selected"], bool) for e in out["analyses"])
    assert _by(out, "ldsc.h2", "BMI_sim")["selected"]  # blocked by a download: still offered, as before
    assert not _by(out, "magma.gene", "BMI_sim")["selected"]
    assert any(s.startswith("genor ldsc h2") for s in out["next_steps"])
    assert {e["analysis"] for e in out["analyses"]} <= set(ANALYSES)

    g = plan([bmi, mdd], mode="guided")
    assert not any("how do you want to work" in a["question"].lower() for a in g["ask_user"])
    assert g["ask_user"][-1]["question"].startswith("Is there anything you want to leave out")
    assert not any(e["selected"] for e in g["analyses"]) and g["next_steps"][0].startswith("Nothing is selected")

    w = plan([bmi, mdd], mode="guided", want=["ldsc.h2"], skip=["ldsc.rg"])
    assert [e["analysis"] for e in w["analyses"] if e["selected"]] == ["ldsc.h2", "ldsc.h2"]
    assert w["want"] == ["ldsc.h2"] and w["skip"] == ["ldsc.rg"]
    assert sum(s.startswith("genor ldsc h2") for s in w["next_steps"]) == 2 and not any("ldsc rg" in s for s in w["next_steps"])
    sk = plan([bmi, mdd], skip=["mr", "genes"])
    assert not any(e["selected"] for e in sk["analyses"] if e["analysis"] in ("mr", "genes"))
    assert _by(sk, "ldsc.h2", "BMI_sim")["selected"]

    a = plan([bmi, mdd], mode="automatic")
    assert not any(e["selected"] for e in a["analyses"])  # every standard analysis needs a download here
    assert any(r["analysis"] == "ldsc.h2" and "genor setup" in r["needs"] for r in a["available_on_request"])
    assert not any("Which analyses" in x["question"] or "learn" in x["question"] for x in a["ask_user"])
    assert any("exposure" in x["question"] for x in a["ask_user"])
    assert not any(s.startswith("genor setup") for s in a["next_steps"])

    monkeypatch.setattr(refdata, "is_installed", lambda name: True)
    monkeypatch.setattr(backends, "find", lambda name: Path("/usr/bin/true"))
    a = plan([bmi, mdd], mode="automatic")
    assert _by(a, "ldsc.h2", "BMI_sim")["selected"] and not _by(a, "finemap.abf", "BMI_sim")["selected"]


def test_plan_bad_mode_and_analysis(loaded_pair):
    bmi, mdd = loaded_pair
    with pytest.raises(GenorError) as e:
        plan([bmi, mdd], mode="fast")
    assert e.value.code == "plan_bad_mode"
    for kw in ({"want": ["ldsc.h3"]}, {"skip": ["nope"]}):
        with pytest.raises(GenorError) as e:
            plan([bmi, mdd], **kw)
        assert e.value.code == "plan_unknown_analysis" and "ldsc.h2" in e.value.hint


def test_cojo_and_mtcojo_are_opt_in(loaded_pair, monkeypatch):
    bmi, mdd = loaded_pair
    out = plan([bmi, mdd])
    c, m = _by(out, "cojo", "BMI_sim"), _by(out, "mtcojo", "BMI_sim", "MDD_sim")
    assert not c["available"] and "GCTA" in c["why_not"] and c["cost"]["downloads"][0]["component"] == "cojo clump-eur"
    assert m["command"].startswith("genor cojo mt --target") and "Conditional" in c["adds_to_report"]
    assert "COJO" in m["adds_to_report"] or "mtCOJO" in m["adds_to_report"]
    assert not c["selected"] and not m["selected"]
    a = plan([bmi, mdd], mode="automatic")
    assert {"cojo", "mtcojo"} <= {r["analysis"] for r in a["available_on_request"]}

    monkeypatch.setattr(refdata, "is_installed", lambda name: True)
    monkeypatch.setattr(backends, "find", lambda name: Path("/usr/bin/true"))
    a = plan([bmi, mdd], mode="automatic")
    assert _by(a, "cojo", "BMI_sim")["available"] and not _by(a, "cojo", "BMI_sim")["selected"]
    assert not _by(a, "mtcojo", "BMI_sim", "MDD_sim")["selected"]
