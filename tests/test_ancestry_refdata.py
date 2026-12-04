# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Reference data beyond EUR: registry entries, panel / LD-score choice by ancestry, refusals, setup."""

import gzip
import tomllib
from importlib import resources
from pathlib import Path

import pandas as pd
import pytest

from genor import backends, bundles, refdata
from genor.errors import GenorError, NeedsUserDecision, Warnings
from genor.methods import clump, ldsc
from genor.sumstats.load import TraitMeta

NEW = ["ldsc-ldscores-eas", "ldsc-weights-eas", "g1000-ieu", "ldsc-panukb"]


def _installed(name: str) -> Path:
    d = refdata.dataset_dir(name)
    d.mkdir(parents=True, exist_ok=True)
    refdata._marker(name).write_text("{}")
    return d


def test_new_entries_are_pinned_and_cited():
    reg = refdata.registry()
    cites = tomllib.loads(resources.files("genor").joinpath("citations.toml").read_text())
    for n in NEW:
        e = reg[n]
        assert e["hash"].startswith("sha256:") and len(e["hash"]) == 71
        assert e["size"] > 0 and e["disk"] > 0 and e["licence"] and e["build"] == "GRCh37"
        assert e["citation"] in cites
    assert reg["g1000-ieu"]["panels"] == ["AFR", "AMR", "EAS", "EUR", "SAS"]
    assert reg["g1000-ieu"]["disk"] > reg["g1000-ieu"]["size"]
    assert reg["ldsc-ldscores-eas"]["column"] == "baseL2"


@pytest.mark.parametrize("anc,panel", [("EUR", "g1000-eur"), ("EAS", "g1000-eas"), ("AFR", "g1000-ieu"),
                                       ("AMR", "g1000-ieu"), ("SAS", "g1000-ieu")])
def test_panel_follows_recorded_ancestry(anc, panel):
    assert clump.panel_for(TraitMeta(trait="t", ancestry=anc), None) == panel
    assert clump.panel_ancestry(refdata.entry(panel), anc) == anc


@pytest.mark.parametrize("anc", ["MID", "CSA"])
def test_no_panel_refuses_without_fallback(anc):
    with pytest.raises(GenorError) as e:
        clump.panel_for(TraitMeta(trait="t", ancestry=anc), None)
    assert e.value.code == "no_ld_panel_for_ancestry" and "genor setup clump-afr" in e.value.hint


def test_unknown_ancestry_asks_the_user():
    for anc in (None, "multi"):
        with pytest.raises(NeedsUserDecision):
            clump.panel_for(TraitMeta(trait="t", ancestry=anc), None)
        with pytest.raises(NeedsUserDecision):
            ldsc.refs_for(anc)


def test_explicit_panel_of_other_ancestry_is_refused():
    df = pd.DataFrame({"variant_id": ["rs1"], "chromosome": ["1"], "base_pair_location": [1], "p_value": [1e-9]})
    meta = TraitMeta(trait="t", ancestry="AFR", build="GRCh37")
    with pytest.raises(GenorError) as e:
        clump.plink_clump(df, meta, Path("."), 5e-8, 0.1, 250, "g1000-eur", Warnings())
    assert e.value.code == "ancestry_mismatch"


def test_multi_population_panel_runs_plink_per_chromosome(tmp_path, monkeypatch):
    d = _installed("g1000-ieu") / "1kg.v3"
    d.mkdir()
    for ext in ("bed", "bim", "fam"):
        (d / f"AFR.{ext}").write_text("")
    calls = []

    def run(name, args, log=None):
        calls.append(args)
        out = args[args.index("--out") + 1]
        Path(f"{out}.clumps").write_text("#CHROM\tPOS\tID\n1\t10\trs1\n")
    monkeypatch.setattr(backends, "require", lambda n: Path("/bin/plink2"))
    monkeypatch.setattr(backends, "run", run)
    df = pd.DataFrame({"variant_id": ["rs1", "rs2"], "chromosome": ["1", "X"],
                       "base_pair_location": [10, 20], "p_value": [1e-9, 1e-9]})
    w = Warnings()
    out, info = clump.plink_clump(df, TraitMeta(trait="t", ancestry="AFR", build="GRCh37"), tmp_path,
                                  5e-8, 0.1, 250, None, w)
    assert len(calls) == 1 and calls[0][:4] == ["--bfile", str(d / "AFR"), "--chr", "1"]
    assert info["panel"] == "g1000-ieu" and info["panel_population"] == "AFR" and list(out["variant_id"]) == ["rs1"]
    assert "chromosome_not_in_panel" in {x["code"] for x in w.to_list()}


def test_ldscores_follow_recorded_ancestry():
    assert ldsc.refs_for("EUR") == ("ldsc-ldscores-eur", "ldsc-weights-eur")
    assert ldsc.refs_for("EAS") == ("ldsc-ldscores-eas", "ldsc-weights-eas")
    for anc in ("AFR", "AMR", "SAS"):
        assert ldsc.refs_for(anc) == ("ldsc-panukb", "ldsc-panukb")
    for anc in ("CSA", "MID"):
        with pytest.raises(GenorError) as e:
            ldsc.refs_for(anc)
        assert e.value.code == "no_ldscores_for_ancestry" and "ldsc-eas" in e.value.hint and "ldsc-afr" in e.value.hint


def test_panukb_reads_one_genome_wide_file_per_population():
    d = _installed("ldsc-panukb") / "ld_scores"
    d.mkdir()
    for pop, l2 in (("AFR", 3.0), ("CSA", 7.0)):
        with gzip.open(d / f"UKBB.{pop}.rsid.l2.ldscore.gz", "wt") as f:
            f.write("CHR\tSNP\tBP\tL2\n" + "".join(f"{c}\trs{c}\t100\t{l2}\n" for c in range(1, 23)))
        (d / f"UKBB.{pop}.rsid.l2.M_5_50").write_text("9000\n")
    ld = ldsc.load_reference(*ldsc.refs_for("AFR"), "AFR")
    assert ld.ancestry == "AFR" and ld.M == 9000 and len(ld.ref_ld) == 22 and set(ld.w_ld["w"]) == {3.0}
    ld = ldsc.load_reference(*ldsc.refs_for("SAS"), "SAS")  # SAS reads the CSA scores
    assert ld.ancestry == "SAS" and set(ld.ref_ld["L2"]) == {7.0}
    with pytest.raises(GenorError) as e:
        ldsc.load_reference("ldsc-panukb", "ldsc-panukb", "AMR")
    assert e.value.code == "refdata_corrupt"


def test_eas_reference_reads_base_column_and_first_m():
    ref, w = _installed("ldsc-ldscores-eas"), _installed("ldsc-weights-eas") / "1000G_Phase3_EAS_weights_hm3_no_MHC"
    w.mkdir()
    for c in range(1, 23):
        row = f"{c}\trs{c}\t100"
        with gzip.open(ref / f"baseline.{c}.l2.ldscore.gz", "wt") as f:
            f.write(f"CHR\tSNP\tBP\tbaseL2\tCoding_UCSC.bedL2\n{row}\t5.0\t0.1\n")
        (ref / f"baseline.{c}.l2.M_5_50").write_text("100\t7\t8\n")
        with gzip.open(w / f"weights.EAS.hm3_noMHC.{c}.l2.ldscore.gz", "wt") as f:
            f.write(f"CHR\tSNP\tBP\tL2\n{row}\t1.0\n")
    ld = ldsc.load_reference(*ldsc.refs_for("EAS"))
    assert ld.ancestry == "EAS" and ld.M == 2200 and set(ld.ref_ld["L2"]) == {5.0} and set(ld.w_ld["w"]) == {1.0}


def test_setup_plan_shares_the_five_population_archive():
    p = bundles.setup(["clump-afr", "clump-amr", "clump-sas", "ldsc-eas"])
    names = [i["name"] for i in p["to_install"]]
    assert names.count("g1000-ieu") == 1 and names.count("plink2") <= 1
    assert {"ldsc-ldscores-eas", "ldsc-weights-eas"} <= set(names)
    assert all(bundles.COMPONENTS[f"clump-{a}"]["refdata"] == ["g1000-ieu"] for a in ("afr", "amr", "sas"))
    for a, c in clump.COMPONENTS.items():
        assert c in bundles.COMPONENTS and clump.PANELS[a] in bundles.COMPONENTS[c]["refdata"]
    for r, w, c in ldsc.REFS.values():
        assert bundles.COMPONENTS[c]["refdata"] == list(dict.fromkeys([r, w]))


def test_setup_offers_european_and_lists_other_ancestries_on_request_only():
    p = bundles.setup()
    comps = p["components"]
    defaults = [c for c in comps if c["default"]]
    assert comps[:len(defaults)] == defaults                       # European first
    assert {c["name"] for c in defaults} == {"ldsc", "ldsc-partitioned", "ldsc-cts", "clump-eur", "pleio"}  # European only
    assert not any(c["default"] for c in comps if c["ancestry"] is None)
    (q_components,) = p["ask_user"]                                # one question; other ancestries are not offered
    assert {"clump-eur", "liftover"} <= set(q_components["options"]) and "clump-afr" not in q_components["options"]
    want = sorted({c.get("ancestry") for c in bundles.COMPONENTS.values()} - {None, "EUR"})
    assert list(p["on_request"]["ancestries"]) == want == ["AFR", "AMR", "EAS", "SAS"]
    assert p["on_request"]["ancestries"]["EAS"] == ["ldsc-eas", "clump-eas"]
    assert p["on_request"]["ancestries"]["SAS"] == ["ldsc-sas", "clump-sas"]
    assert bundles.setup(["clump-afr"])["to_install"]              # still installable when asked for


def test_setup_default_never_sets_a_trait_ancestry():
    with pytest.raises(NeedsUserDecision):                        # still asked, not defaulted to EUR
        clump.panel_for(TraitMeta(trait="t", ancestry=None), None)


def test_ldsc_h2_on_sas_uses_csa_scores_with_a_serious_warning(tmp_path):
    import json

    import numpy as np

    from genor.commands import ldsc_h2
    from genor.sumstats.load import save_trait

    d = _installed("ldsc-panukb") / "ld_scores"
    d.mkdir()
    rng = np.random.default_rng(3)
    snp = [f"rs{c}_{i}" for c in range(1, 23) for i in range(40)]
    l2 = rng.uniform(5, 100, len(snp))
    with gzip.open(d / "UKBB.CSA.rsid.l2.ldscore.gz", "wt") as f:
        f.write("CHR\tSNP\tBP\tL2\n" + "".join(f"{s.split('_')[0][2:]}\t{s}\t{i}\t{x:.3f}\n"
                                               for i, (s, x) in enumerate(zip(snp, l2, strict=True))))
    (d / "UKBB.CSA.rsid.l2.M_5_50").write_text("8000000\n")
    z = np.sqrt(1 + 5e-3 * l2) * rng.choice([-1, 1], len(snp))
    save_trait(pd.DataFrame({"variant_id": snp, "effect_allele": "A", "other_allele": "G", "z": z, "n": 1e5}),
               TraitMeta(trait="T", build="GRCh37", ancestry="SAS", n=1e5), tmp_path / "t")
    r = ldsc_h2(tmp_path / "t", tmp_path / "h2")
    assert r["status"] == "ok"
    man = json.loads((tmp_path / "h2" / "manifest.json").read_text())
    assert [x["name"] for x in man["refdata"]] == ["ldsc-panukb"]
    w = next(x for x in man["warnings"] if x["code"] == "ldscores_proxy_population")
    assert w["severity"] == "serious" and "CSA" in w["message"]
    assert {"ldsc", "pan-ukb"} <= {c["key"] for c in man["citations"]} and "ldsc-ref-zenodo" not in str(man["citations"])
