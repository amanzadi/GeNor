# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""genor cojo run / cojo mt with a fake gcta64 that writes small result files in GCTA's formats."""

import gzip
import json
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

from genor import backends, refdata
from genor.commands import cojo_run, mtcojo_run, sumstats_load
from genor.errors import GenorError, NeedsUserDecision
from genor.runs import read_manifest
from genor.sumstats.load import open_trait

JMA = ("Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r\n"
       "{c}\t{snp}\t{bp}\tG\t0.2\t0.05\t0.01\t1e-9\t300000\t0.21\t0.04\t0.011\t5e-8\t0\n")
GSMR_LOG = ("GSMR analysis for covariate #1 (MDD_sim) ...\n2 index SNPs\nbxy 0.123456 0.045678\n"
            "GSMR analysis for covariate #1 (MDD_sim) completed.\n")


def _mark(name: str) -> Path:
    d = refdata.dataset_dir(name)
    d.mkdir(parents=True, exist_ok=True)
    refdata._marker(name).write_text("{}")
    return d


@pytest.fixture
def env(monkeypatch):
    """g1000-eur and the EUR LD scores 'installed', and a gcta64 that records its calls."""
    d = _mark("g1000-eur")
    for c in (1, 2, 22):
        (d / f"x.{c}.bed").write_text("")
    for name in ("ldsc-ldscores-eur", "ldsc-weights-eur"):
        e = refdata.entry(name)
        pre = _mark(name) / e["prefix"]
        pre.parent.mkdir(parents=True, exist_ok=True)
        for c in range(1, 23):
            with gzip.open(f"{pre}{c}.l2.ldscore.gz", "wt") as f:
                f.write(f"CHR\tSNP\tBP\tL2\n{c}\trs{c}\t{c}\t1.5\n")
            Path(f"{pre}{c}.l2.M_5_50").write_text("1000\n")
    calls: list[dict] = []

    def run(name, args, cwd=None, log=None, timeout=None):
        out = Path(args[args.index("--out") + 1])
        call = {"args": args, "out": out}
        calls.append(call)
        text = ""
        if "--cojo-slct" in args:
            c = Path(args[args.index("--bfile") + 1]).name.split(".")[-1]
            if c == "1":  # one chromosome has a signal, the others select nothing
                Path(f"{out}.jma.cojo").write_text(JMA.format(c=1, snp="rs1", bp=100))
            Path(f"{out}.freq.badsnps").write_text("rs7\nrs8\n")
        else:
            ma = Path(args[args.index("--mtcojo-file") + 1]).read_text().split()[1]
            snps = pd.read_csv(ma, sep="\t")["SNP"].head(3)
            Path(f"{out}.mtcojo.cma").write_text("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\tbC\tbC_se\tbC_pval\n" + "".join(
                f"{s}\tG\tA\t0.3\t0.1\t0.01\t1e-6\t300000\t0.05\t0.01\t1e-{i + 8}\t\n" for i, s in enumerate(snps)))
            text = GSMR_LOG
        if log:
            log.write_text(text)
    monkeypatch.setattr(backends, "require", lambda n: Path("/bin/gcta64"))
    monkeypatch.setattr(backends, "find", lambda n: Path("/bin/gcta64") if n == "gcta" else None)
    monkeypatch.setattr(backends, "_version", lambda n, p: "v1.95.4")
    monkeypatch.setattr(backends, "run", run)
    return calls, d / "x."


def _codes(r):
    return {w["code"] for w in r["warnings"]}


def test_cojo_runs_per_chromosome_and_parses_signals(loaded_pair, env, tmp_path):
    calls, prefix = env
    bmi, _ = loaded_pair
    chroms = sorted(set(open_trait(bmi)[0].query("p_value < 5e-8")["chromosome"].astype(str)))
    r = cojo_run(bmi, tmp_path / "cojo")
    assert r["status"] == "ok" and len(calls) == len(set(chroms) & {"1", "2", "22"})
    a = calls[0]["args"]
    assert a[:2] == ["--bfile", f"{prefix}{chroms[0]}"] and a[a.index("--cojo-p") + 1] == "5e-08"
    assert a[a.index("--cojo-wind") + 1] == "10000" and a[a.index("--cojo-collinear") + 1] == "0.9" and "--cojo-slct" in a
    tab = pd.read_csv(tmp_path / "cojo" / "independent_signals.tsv", sep="\t")
    assert list(tab["variant_id"]) == ["rs1"] and {"bJ", "bJ_se", "pJ", "LD_r", "beta", "effect_allele"} <= set(tab)
    assert r["summary"]["n_signals"] == 1
    m = read_manifest(tmp_path / "cojo")
    assert m["backends"][0]["name"] == "gcta" and m["refdata"][0]["name"] == "g1000-eur"
    assert {"gcta-cojo", "1000g"} <= {c["key"] for c in m["citations"]}
    assert {"cojo_small_reference", "cojo_freq_mismatch"} <= _codes(r)
    assert next(w for w in r["warnings"] if w["code"] == "cojo_small_reference")["severity"] == "serious"


def test_cojo_and_mtcojo_in_report(loaded_pair, env, tmp_path):
    from genor.commands import report_build

    bmi, mdd = loaded_pair
    cojo_run(bmi, tmp_path / "cojo")
    mtcojo_run(bmi, [mdd], tmp_path / "mt")
    report_build([bmi, mdd, tmp_path / "cojo", tmp_path / "mt"], tmp_path / "report.md")
    html = (tmp_path / "report.html").read_text()
    md = (tmp_path / "report.md").read_text()
    for needle in ("Conditional analysis (COJO)", "Adjusted effects (mtCOJO)", "independent signal",
                   "adjusted for MDD_sim", "GSMR"):
        assert needle in html, needle
    assert "independent signal" in md.split("## Findings")[1]


def test_cojo_without_selected_variants_is_zero_signals(loaded_pair, env, tmp_path):
    calls, _ = env
    bmi, _ = loaded_pair
    r = cojo_run(bmi, tmp_path / "cojo", p=1e-300)  # nothing passes: no GCTA call, empty table
    assert r["summary"]["n_signals"] == 0 and calls == []
    assert "cojo_no_significant_variants" in _codes(r)
    assert pd.read_csv(tmp_path / "cojo" / "independent_signals.tsv", sep="\t").empty


def _edit(trait: Path, dest: Path, drop: str, n: bool = False) -> Path:
    shutil.copytree(trait, dest)
    df = pd.read_parquet(dest / "sumstats.parquet").drop(columns=[drop])
    df.to_parquet(dest / "sumstats.parquet")
    if n:
        meta = json.loads((dest / "sumstats.json").read_text())
        meta["n"] = None
        (dest / "sumstats.json").write_text(json.dumps(meta))
    return dest


def test_cojo_refuses_to_invent_frequency_or_n(loaded_pair, env, tmp_path):
    bmi, _ = loaded_pair
    with pytest.raises(GenorError) as e:
        cojo_run(_edit(bmi, tmp_path / "nofreq", "effect_allele_frequency"), tmp_path / "o1")
    assert e.value.code == "cojo_needs_frequency"
    with pytest.raises(GenorError) as e:
        cojo_run(_edit(bmi, tmp_path / "non", "n", n=True), tmp_path / "o2")
    assert e.value.code == "n_required"


def test_mtcojo_writes_gcta_inputs_and_parses_result(loaded_pair, env, tmp_path):
    calls, prefix = env
    bmi, mdd = loaded_pair  # MDD is binary: the list file carries its sample and population prevalence
    r = mtcojo_run(bmi, [mdd], tmp_path / "mt")
    a = calls[0]["args"]
    work = tmp_path / "mt" / "work"
    assert a[0] == "--mbfile" and Path(a[1]).read_text().split() == [f"{prefix}{c}" for c in (1, 2, 22)]
    assert a[a.index("--gwas-thresh") + 1] == "5e-08" and a[a.index("--clump-r2") + 1] == "0.05"
    assert Path(a[a.index("--ref-ld-chr") + 1]) == work / "ref_ld"
    assert len(list((work / "ref_ld").glob("*.l2.ldscore"))) == 22 and (work / "w_ld" / "22.l2.ldscore").exists()
    rows = [ln.split() for ln in (work / "mtcojo.list").read_text().splitlines()]
    assert [x[0] for x in rows] == ["BMI_sim", "MDD_sim"] and len(rows[0]) == 2
    assert len(rows[1]) == 4 and float(rows[1][2]) == pytest.approx(0.3) and float(rows[1][3]) == 0.15
    ma = pd.read_csv(work / "BMI_sim.ma", sep="\t")
    assert list(ma.columns) == ["SNP", "A1", "A2", "freq", "b", "se", "p", "n"]
    tab = pd.read_csv(tmp_path / "mt" / "mtcojo.tsv.gz", sep="\t")
    assert len(tab) == 3 and {"bC", "bC_se", "bC_pval", "beta", "chromosome", "base_pair_location"} <= set(tab)
    assert r["summary"]["gsmr"] == [{"covariate": "MDD_sim", "bxy": 0.123456, "bxy_se": 0.045678}]
    m = read_manifest(tmp_path / "mt")
    assert "mtcojo" in {c["key"] for c in m["citations"]}
    assert {x["name"] for x in m["refdata"]} >= {"g1000-eur", "ldsc-ldscores-eur"}
    assert m["backends"][0]["name"] == "gcta" and "cojo_small_reference" in _codes(r)
    assert r["next_steps"][0].startswith("genor sumstats load") and "--col beta=bC" in r["next_steps"][0]
    # the advertised command turns the adjusted table into a trait directory
    sumstats_load(tmp_path / "mt" / "mtcojo.tsv.gz", "BMI_adj", tmp_path / "adj", build="GRCh37", ancestry="EUR",
                  columns={"beta": "bC", "standard_error": "bC_se", "p_value": "bC_pval"}, plots=False, maf=0.0)
    assert open_trait(tmp_path / "adj")[0]["beta"].tolist() == [0.05, 0.05, 0.05]


def test_mtcojo_binary_trait_without_prevalence_asks(loaded_pair, example_dir, env, tmp_path):
    bmi, _ = loaded_pair
    sumstats_load(example_dir / "mdd_sim.tsv.gz", "MDD_noprev", tmp_path / "np", ancestry="EUR", plots=False)
    with pytest.raises(NeedsUserDecision):
        mtcojo_run(tmp_path / "np", [bmi], tmp_path / "mt")
    assert env[0] == []


def test_mtcojo_refuses_ancestries_without_ld_scores(example_dir, env, tmp_path):
    sumstats_load(example_dir / "bmi_sim.tsv.gz", "BMI_afr", tmp_path / "afr", ancestry="AFR", plots=False)
    with pytest.raises(GenorError) as e:
        mtcojo_run(tmp_path / "afr", [tmp_path / "afr"], tmp_path / "mt")
    assert e.value.code == "no_ldscores_for_ancestry"
    assert env[0] == []


@pytest.mark.slow
def test_cojo_real_binary_on_example(monkeypatch, tmp_path):
    """Needs gcta64 and g1000-eur: set GENOR_TEST_HOME to a GeNor home that has both."""
    import os

    home = os.environ.get("GENOR_TEST_HOME")
    if not home:
        pytest.skip("set GENOR_TEST_HOME to a GeNor home with gcta and g1000-eur installed")
    monkeypatch.setenv("GENOR_HOME", home)
    if backends.find("gcta") is None or not refdata.is_installed("g1000-eur"):
        pytest.skip("gcta or g1000-eur missing in GENOR_TEST_HOME")
    from genor.commands import example

    example(tmp_path / "ex")
    sumstats_load(tmp_path / "ex" / "bmi_sim.tsv.gz", "BMI_sim", tmp_path / "bmi", ancestry="EUR", plots=False)
    r = cojo_run(tmp_path / "bmi", tmp_path / "cojo")
    assert r["status"] == "ok" and r["summary"]["n_candidates"] > 0
    assert (tmp_path / "cojo" / "independent_signals.tsv").exists()


def test_mtcojo_with_too_few_instruments_is_an_actionable_error(loaded_pair, env, tmp_path, monkeypatch):
    bmi, mdd = loaded_pair
    monkeypatch.setattr(sys.modules[__name__], "GSMR_LOG", GSMR_LOG.replace("0.123456 0.045678", "nan nan"))
    with pytest.raises(GenorError) as e:
        mtcojo_run(bmi, [mdd], tmp_path / "mt")
    assert e.value.code == "mtcojo_few_instruments" and "--gwas-thresh" in e.value.hint
