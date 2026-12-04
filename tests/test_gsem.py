# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""genor gsem ldsc / gsem model with a fake Rscript writing GenomicSEM-shaped outputs, and the private-R installer
with fake downloads and a fake micromamba. No R, no network."""

import gzip
import io
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genor import backends, bundles, refdata
from genor.commands import doctor, gsem_ldsc, gsem_model, sumstats_load
from genor.errors import GenorError, NeedsUserDecision, Warnings
from genor.methods import gsem
from genor.runs import read_manifest
from genor.sumstats.load import TraitMeta

NAMES = ["BMI_sim", "MDD_sim", "WHR_sim"]
# S: WHR's h2 z = 0.01 / 0.005 = 2 (weak); I: BMI-WHR intercept 0.3 (overlap)
S = [[0.2, 0.02, 0.1], [0.02, 0.09, 0.015], [0.1, 0.015, 0.01]]
I_ = [[1.0, 0.02, 0.3], [0.02, 1.0, 0.05], [0.3, 0.05, 1.0]]
PARAMS = ("lhs\top\trhs\tUnstandardized_Estimate\tUnstandardized_SE\tStandardized_Est\tStandardized_SE\tp_value\n"
          "F1\t=~\tBMI_sim\t0.4\t0.03\t0.9\t0.07\t1e-20\nF1\t=~\tMDD_sim\t0.05\t0.01\t0.17\t0.03\t< 5e-300\n"
          "F1\t=~\tWHR_sim\t0.3\t0.03\t1.1\t0.1\t1e-20\nWHR_sim\t~~\tWHR_sim\t-0.02\t0.01\t-0.2\t0.2\t0.15\n")


def _mark(name: str) -> Path:
    d = refdata.dataset_dir(name)
    d.mkdir(parents=True, exist_ok=True)
    refdata._marker(name).write_text("{}")
    return d


@pytest.fixture
def traits(loaded_pair, example_dir):
    """Three loaded EUR traits and the EUR LD scores 'installed'."""
    for name in ("ldsc-ldscores-eur", "ldsc-weights-eur"):
        pre = _mark(name) / refdata.entry(name)["prefix"]
        pre.parent.mkdir(parents=True, exist_ok=True)
        for c in range(1, 23):
            with gzip.open(f"{pre}{c}.l2.ldscore.gz", "wt") as f:
                f.write(f"CHR\tSNP\tBP\tL2\n{c}\trs{c}\t{c}\t1.5\n")
            Path(f"{pre}{c}.l2.M_5_50").write_text("1000\n")
    sumstats_load(example_dir / "bmi_sim.tsv.gz", "WHR_sim", example_dir / "whr", ancestry="EUR", plots=False)
    return [*loaded_pair, example_dir / "whr"]


@pytest.fixture
def fake_r(monkeypatch):
    """backends.rscript replaced: records each call and writes what the R script would."""
    calls: list[dict] = []
    state = {"fail": None, "model": {}}

    def rscript(script, args, cwd=None, log=None, timeout=None):
        job = json.loads(Path(args[0]).read_text())
        calls.append({"script": Path(script).name, "args": args, "cwd": cwd, "job": job})
        if state["fail"]:
            log.write_text(state["fail"])
            raise GenorError("r exited with code 1", code="backend_failed", hint=state["fail"])
        if Path(script).name == "gsem_ldsc.R":
            k = len(job["names"])
            V = np.diag(np.full(k * (k + 1) // 2, 0.005 ** 2)).tolist()
            s_, i_ = np.array(S)[:k, :k], np.array(I_)[:k, :k]
            stand = (s_ / np.sqrt(np.outer(np.diag(s_), np.diag(s_)))).tolist()
            (cwd / "ldsc.json").write_text(json.dumps({"S": s_.tolist(), "V": V, "I": i_.tolist(), "S_Stand": stand, "V_Stand": V,
                                                       "m": 5961159, "N": [[1] * 6]}))
            (cwd / "ldsc.rds").write_text("rds")
        else:
            (cwd / "parameters.raw.tsv").write_text(PARAMS)
            (cwd / "model.json").write_text(json.dumps({
                "modelfit": [{"chisq": 3.2, "df": 2, "p_chisq": 0.2, "AIC": 20.1, "CFI": 0.98, "SRMR": 0.04}],
                "printed": ['[1] "Running Model"', *state["model"].get("printed", [])],
                "warnings": state["model"].get("warnings", [])}))

    monkeypatch.setattr(backends, "rscript", rscript)
    monkeypatch.setattr(backends, "require", lambda n: Path("/r/env/bin/Rscript"))
    monkeypatch.setattr(backends, "_version", lambda n, p: "R version 4.5.3; GenomicSEM 0.0.5 @ da95d43")
    return calls, state


def _codes(r):
    return {w["code"] for w in r["warnings"]}


def test_gsem_ldsc_job_parsing_and_manifest(traits, fake_r, tmp_path):
    calls, _ = fake_r
    r = gsem_ldsc(traits, tmp_path / "g")
    assert r["status"] == "ok"
    (c,) = calls
    job, work = c["job"], tmp_path / "g" / "work"
    assert c["script"] == "gsem_ldsc.R" and c["args"] == [str((work / "gsem_ldsc.json").resolve())]
    assert job["names"] == NAMES and job["sample_prev"] == [None, 0.3, None] and job["population_prev"] == [None, 0.15, None]
    assert "cases + controls" in job["sample_prev_basis"][1]
    ss = [pd.read_csv(f, sep="\t") for f in job["traits"]]
    assert all(list(s.columns) == ["SNP", "A1", "A2", "Z", "N"] for s in ss)
    # one allele coding across files: GenomicSEM only flips Z when A1 differs
    a = ss[0].merge(ss[1], on="SNP")
    assert ((a["A1_x"] == a["A1_y"]) & (a["A2_x"] == a["A2_y"])).all()
    assert (Path(job["ld"]) / "22.l2.ldscore.gz").exists() and (Path(job["ld"]) / "1.l2.M_5_50").read_text() == "1000\n"
    assert (Path(job["wld"]) / "1.l2.ldscore.gz").exists()
    Sd = pd.read_csv(tmp_path / "g" / "S.tsv", sep="\t", index_col=0)
    assert list(Sd.index) == NAMES and Sd.loc["WHR_sim", "BMI_sim"] == 0.1
    V = pd.read_csv(tmp_path / "g" / "V.tsv", sep="\t", index_col=0)
    assert list(V.index)[:4] == ["BMI_sim~~BMI_sim", "BMI_sim~~MDD_sim", "BMI_sim~~WHR_sim", "MDD_sim~~MDD_sim"]
    h2 = pd.read_csv(tmp_path / "g" / "h2.tsv", sep="\t").set_index("trait")
    assert h2.loc["WHR_sim", "h2_z"] == pytest.approx(2) and h2.loc["MDD_sim", "scale"] == "liability"
    rg = pd.read_csv(tmp_path / "g" / "rg.tsv", sep="\t")
    row = rg[(rg.trait1 == "BMI_sim") & (rg.trait2 == "WHR_sim")].iloc[0]
    assert row["rg"] == pytest.approx(0.1 / np.sqrt(0.2 * 0.01)) and row["cross_trait_intercept"] == 0.3
    assert (tmp_path / "g" / "ldsc.rds").exists()
    m = read_manifest(tmp_path / "g")
    assert m["backends"][0]["name"] == "r" and m["backends"][0]["genomicsem_commit"].startswith("da95d43")
    assert {x["name"] for x in m["refdata"]} == {"ldsc-ldscores-eur", "ldsc-weights-eur"}
    assert {"genomic-sem", "ldsc", "ldsc-ref-zenodo", "liability-scale"} <= {x["key"] for x in m["citations"]}
    assert {"gsem_h2_weak", "gsem_sample_overlap", "gsem_s_not_positive_definite"} <= _codes(r)


def test_gsem_model_common_factor_and_user_model(traits, fake_r, tmp_path):
    calls, state = fake_r
    gsem_ldsc(traits, tmp_path / "g")
    state["model"] = {"printed": ['[1] "The S matrix was smoothed prior to model estimation ... was 0.001"'],
                      "warnings": ["lavaan WARNING: some estimated ov variances are negative"]}
    r = gsem_model(tmp_path / "g", tmp_path / "cf", common_factor=True)
    assert r["status"] == "ok" and calls[-1]["job"]["common_factor"] is True and calls[-1]["job"]["estimation"] == "DWLS"
    assert calls[-1]["job"]["ldsc"] == str((tmp_path / "g" / "ldsc.rds").resolve())
    par = pd.read_csv(tmp_path / "cf" / "parameters.tsv", sep="\t")
    assert list(par.columns) == ["lhs", "op", "rhs", "est", "se", "std_est", "std_se", "p"] and par["p"].iloc[1] == 0
    fit = json.loads((tmp_path / "cf" / "fit.json").read_text())
    assert fit == {"chisq": 3.2, "df": 2, "p_chisq": 0.2, "AIC": 20.1, "CFI": 0.98, "SRMR": 0.04}
    assert {"gsem_heywood", "gsem_s_smoothed", "gsem_lavaan_warning"} <= _codes(r)
    assert {"genomic-sem", "lavaan"} <= {x["key"] for x in read_manifest(tmp_path / "cf")["citations"]}
    model = tmp_path / "m.lavaan"
    model.write_text("F1 =~ NA*BMI_sim + MDD_sim + a*WHR_sim  # comment\nF1 ~~ 1*F1\na > .001\n")
    state["model"] = {"warnings": ["The model failed to converge on a solution."]}
    r = gsem_model(tmp_path / "g", tmp_path / "um", model=model, estimation="ML")
    assert calls[-1]["job"]["model"].startswith("F1 =~") and calls[-1]["job"]["estimation"] == "ML"
    assert "gsem_not_converged" in _codes(r)


def test_gsem_model_validates_before_r(traits, fake_r, tmp_path):
    calls, _ = fake_r
    gsem_ldsc(traits[:2], tmp_path / "g2")
    n = len(calls)
    with pytest.raises(GenorError) as e:
        gsem_model(tmp_path / "g2", tmp_path / "cf", common_factor=True)
    assert e.value.code == "gsem_model_not_identified"
    bad = tmp_path / "bad.lavaan"
    bad.write_text("F1 =~ BMI + MDD_sim\n")
    with pytest.raises(GenorError) as e:
        gsem_model(tmp_path / "g2", tmp_path / "um", model=bad)
    assert e.value.code == "gsem_unknown_names" and "BMI_sim, MDD_sim" in e.value.hint
    with pytest.raises(GenorError) as e:
        gsem_model(traits[0], tmp_path / "x", common_factor=True)
    assert e.value.code == "gsem_not_ldsc_run"
    assert len(calls) == n


def test_check_model_parses_lavaan_syntax():
    gsem.check_model("F1 =~ NA*A + 0.5*B + lab*C; F1 ~~ 1*F1\nF2 =~ A + B\nF2 ~ F1\nA ~~ B\nx := lab*2\nlab > 0", ["A", "B", "C"])
    with pytest.raises(GenorError, match="none of the traits"):
        gsem.check_model("F1 =~ F2\nF2 =~ F1", ["A"])


def test_gsem_r_failures_become_actionable(traits, fake_r, tmp_path):
    _, state = fake_r
    state["fail"] = "Your genetic covariance matrix includes traits estimated to have a negative heritability.\n"
    with pytest.raises(GenorError) as e:
        gsem_ldsc(traits, tmp_path / "g")
    assert e.value.code == "gsem_negative_h2"
    state["fail"] = "Error in something: unexpected\nExecution halted\n"
    with pytest.raises(GenorError) as e:
        gsem_ldsc(traits, tmp_path / "g3")
    assert e.value.code == "gsem_failed" and "Execution halted" in e.value.hint and "gsem_ldsc.log" in e.value.hint
    assert read_manifest(tmp_path / "g3")["status"] == "error"


def test_gsem_asks_for_prevalence_and_refuses_other_ancestries(traits, fake_r, example_dir, tmp_path):
    sumstats_load(example_dir / "mdd_sim.tsv.gz", "MDD_noK", example_dir / "mdd2", ancestry="EUR", plots=False)
    with pytest.raises(NeedsUserDecision):
        gsem_ldsc([traits[0], example_dir / "mdd2", traits[2]], tmp_path / "g")
    sumstats_load(example_dir / "bmi_sim.tsv.gz", "BMI_afr", example_dir / "afr", ancestry="AFR", plots=False)
    with pytest.raises(GenorError) as e:
        gsem_ldsc([example_dir / "afr", traits[0]], tmp_path / "g2")
    assert e.value.code == "no_ldscores_for_ancestry"
    sumstats_load(example_dir / "bmi_sim.tsv.gz", "BMI_eas", example_dir / "eas", ancestry="EAS", plots=False)
    with pytest.raises(GenorError) as e:
        gsem_ldsc([traits[0], example_dir / "eas"], tmp_path / "g3")
    assert e.value.code == "ancestry_mismatch"
    with pytest.raises(GenorError) as e:
        gsem_ldsc([traits[0]], tmp_path / "g4")
    assert e.value.code == "bad_param"


def test_prevalence_follows_the_n_definition():
    w = Warnings()
    m = TraitMeta("D", trait_type="binary", n_cases=10_000, n_controls=30_000, sample_prevalence=0.25,
                  population_prevalence=0.1)
    assert gsem.prevalence(TraitMeta("Q"), w) == (None, None, None)
    assert gsem.prevalence(TraitMeta(**{**m.__dict__, "n": 40_000}), w)[0] == 0.25
    assert gsem.prevalence(TraitMeta(**{**m.__dict__, "n": 30_000}), w)[0] == 0.5  # 4/(1/10k + 1/30k)
    assert not len(w)
    assert gsem.prevalence(TraitMeta(**{**m.__dict__, "n": 25_000}), w)[0] == 0.25
    assert w.to_list()[0]["code"] == "gsem_n_definition_ambiguous"


def test_gsem_needs_the_private_r(traits, tmp_path):
    with pytest.raises(GenorError) as e:
        gsem_ldsc(traits, tmp_path / "g")
    assert e.value.code == "backend_missing" and "genor setup r --yes" in e.value.hint


def test_setup_r_plan_and_doctor_without_r(monkeypatch):
    monkeypatch.setattr(backends, "platform_key", lambda: "linux-x86_64")
    monkeypatch.setattr(backends, "_has_avx2", lambda: False)
    monkeypatch.setattr(backends.shutil, "which", lambda x: None)
    p = bundles.plan(["r"])
    reg = backends.registry()
    assert [i["name"] for i in p["to_install"]] == ["micromamba", "r"]
    assert p["total_download"] == refdata.human_size(reg["micromamba"]["platforms"]["linux-x86_64"]["size"]
                                                     + reg["r"]["platforms"]["linux-x86_64"]["size"])
    assert "GPL-3" in p["ask_user"][0]["why"]
    d = doctor()
    r = next(b for b in d["backends"] if b["name"] == "r")
    assert r["available"] is False and "genor setup r --yes" in r["how_to_enable"]
    assert any("genor setup r" in x for x in d["blocked_until_setup"]["gsem.ldsc"])


# ------------------------------------------------------------------ the installer


def _tarball(commit: str) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tf:
        data = b"Package: GenomicSEM\nImports: plyr,mgsub,simsalapar\n"
        info = tarfile.TarInfo(f"GenomicSEM-{commit}/DESCRIPTION")
        info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    return buf.getvalue()


@pytest.fixture
def fake_install(monkeypatch, tmp_path):
    """micromamba 'downloaded', pooch and backends.run faked; the R environment is made of empty files."""
    import pooch

    from genor.config import bin_dir

    mm = bin_dir() / "micromamba" / "micromamba"
    mm.parent.mkdir(parents=True)
    mm.write_text("")
    commit = backends.entry("r")["genomicsem_commit"]
    calls: list[dict] = []

    def retrieve(url, known_hash, path, fname, progressbar):
        assert known_hash == f"sha256:{backends.entry('r')['genomicsem_sha256']}" and commit in url
        (Path(path) / fname).write_bytes(_tarball(commit))
        return str(Path(path) / fname)

    def run(name, args, cwd=None, log=None, timeout=None, env=None):
        prefix = Path(args[args.index("-p") + 1])
        calls.append({"name": name, "args": args, "env": env})
        if args[0] == "create":
            (prefix / "bin").mkdir(parents=True)
            (prefix / "bin" / "Rscript").write_text("")
        if "INSTALL" in args:
            calls[-1]["description"] = (Path(args[-1]) / "DESCRIPTION").read_text()

        class R:
            stdout = "R version 4.5.3 (2026-03-11)\n0.6.21\n0.0.5\n"
        return R()

    monkeypatch.setattr(pooch, "retrieve", retrieve)
    monkeypatch.setattr(backends, "run", run)
    monkeypatch.setenv("CONDA_PREFIX", "/somewhere/conda")
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", "/somewhere/mamba")
    monkeypatch.setenv("R_LIBS_USER", "/somewhere/Rlib")
    monkeypatch.setenv("R_PROFILE_USER", "/somewhere/.Rprofile")
    return calls


@pytest.mark.parametrize("plat,lock", [("darwin-arm64", "osx-arm64.lock"), ("linux-x86_64", "linux-64.lock")])
def test_install_r_builds_from_the_platform_lock_in_a_clean_environment(fake_install, monkeypatch, plat, lock):
    monkeypatch.setattr(backends, "platform_key", lambda: plat)
    monkeypatch.setattr(backends, "_has_avx2", lambda: False)
    prefix, root = backends.r_paths()
    (prefix / "lib").mkdir(parents=True)  # a half-built environment from an interrupted install
    (prefix / "lib" / "junk").write_text("")
    assert backends.find("r") is None
    out = backends.install("r")
    create, install, check = fake_install
    a = create["args"]
    assert a[:3] == ["create", "-y", "--no-rc"] and a[a.index("-r") + 1] == str(root)
    lock_text = (Path(backends.__file__).parent / "r_env" / lock).read_text()
    assert a[a.index("-f") + 1] == str(root / lock) and "@EXPLICIT" in lock_text
    env = create["env"]
    assert "CONDA_PREFIX" not in env and env["MAMBA_ROOT_PREFIX"] == str(root) and env["HOME"] == str(root)
    assert env["R_LIBS_USER"] != "/somewhere/Rlib" and env["R_PROFILE_USER"] != "/somewhere/.Rprofile"
    assert "simsalapar" not in install["description"] and "mgsub" in install["description"]
    assert install["args"][install["args"].index("-l") + 1] == str(prefix / "lib/R/library")
    assert check["args"][-3:-1] == ["--vanilla", "-e"]
    assert not (prefix / "lib" / "junk").exists() and not root.exists()
    rec = json.loads((prefix / "genor-r.json").read_text())
    assert rec["lock"] == lock and rec["lavaan_version"] == "0.6.21"
    assert out["path"] == str(prefix / "bin" / "Rscript") and backends.find("r") == prefix / "bin" / "Rscript"
    assert "GenomicSEM 0.0.5 @ da95d43" in out["version"]
    # another lock (a GeNor upgrade) makes the environment stale: not used, rebuilt on the next setup
    (prefix / "genor-r.json").write_text(json.dumps({**rec, "lock_sha256": "0" * 64}))
    assert backends.find("r") is None


def test_rscript_runs_vanilla_without_user_r_settings(monkeypatch, tmp_path):
    seen = {}
    monkeypatch.setenv("R_LIBS_USER", "/somewhere/Rlib")
    monkeypatch.setenv("CONDARC", "/somewhere/.condarc")
    monkeypatch.setattr(backends, "run", lambda name, args, **kw: seen.update(name=name, args=args, **kw))
    backends.rscript(tmp_path / "x.R", ["job.json"], cwd=tmp_path)
    assert seen["name"] == "r" and seen["args"] == ["--vanilla", str(tmp_path / "x.R"), "job.json"]
    assert "CONDARC" not in seen["env"] and seen["env"]["R_LIBS_USER"].endswith("no-user-files")
    assert seen["env"]["PATH"].startswith(str(backends.r_paths()[0] / "bin"))


def test_gsem_in_plan_and_report(traits, fake_r, tmp_path):
    from genor.commands import plan, report_build

    p = plan(traits, mode="automatic")
    e = {x["analysis"]: x for x in p["analyses"]}
    assert not e["gsem.ldsc"]["available"] and e["gsem.ldsc"]["cost"]["downloads"][0]["component"] == "r"
    assert not e["gsem.ldsc"]["selected"]  # opt-in: never in automatic mode
    assert any(x["analysis"] == "gsem.ldsc" for x in p["available_on_request"])
    assert "do three or more traits share a common genetic factor" in p["recommended_sets"]
    gsem_ldsc(traits, tmp_path / "g")
    gsem_model(tmp_path / "g", tmp_path / "cf", common_factor=True)
    report_build([*traits, tmp_path / "g", tmp_path / "cf"], tmp_path / "report.md")
    html = (tmp_path / "report.html").read_text()
    for needle in ("Genomic SEM", "Genetic correlations, rg (SE)", "Multivariable LDSC of", "CFI 0.980",
                   "standardised loadings BMI_sim 0.90"):
        assert needle in html, needle
