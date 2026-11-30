# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

import numpy as np
import pandas as pd
import pytest

from genor.errors import GenorError, Warnings
from genor.sumstats.columns import build_from_headers, detect
from genor.sumstats.load import load
from genor.sumstats.qc import run_qc


def _df(n=400, seed=0, **over):
    rng = np.random.default_rng(seed)
    d = pd.DataFrame({
        "rsid": [f"rs{i}" for i in range(1, n + 1)], "chr": 1, "pos": np.arange(n) * 1000 + 10_000,
        "a1": rng.choice(list("AC"), n), "a2": "G", "eaf": rng.uniform(0.05, 0.95, n),
        "beta": rng.normal(0, 0.02, n), "se": 0.01, "N": 10_000})
    d["p"] = 2 * __import__("scipy.stats").stats.norm.sf(np.abs(d["beta"] / d["se"]))
    for k, v in over.items():
        d[k] = v
    return d


@pytest.mark.parametrize("name,canon,build", [
    ("Position_hg19", "base_pair_location", "GRCh37"), ("pos_hg38", "base_pair_location", "GRCh38"),
    ("BP_GRCh37", "base_pair_location", "GRCh37"), ("POS_b37", "base_pair_location", "GRCh37"),
    ("chr_hg19", "chromosome", "GRCh37"), ("Chromosome_GRCh38", "chromosome", "GRCh38"),
    ("position(hg19)", "base_pair_location", "GRCh37"), ("hg38_pos", "base_pair_location", "GRCh38"),
])
def test_build_suffix_headers_match(name, canon, build):
    mapping, _ = detect([name, "A1", "A2", "BETA", "SE", "P"])
    assert mapping[name] == canon
    assert build_from_headers(mapping) == build


def test_plain_headers_give_no_build_hint():
    mapping, _ = detect(["CHR", "BP", "A1", "A2", "BETA", "SE", "P"])
    assert build_from_headers(mapping) is None


def test_position_hg19_file_loads_all_rows_and_records_build(tmp_path):
    f = tmp_path / "a.tsv"
    _df().rename(columns={"pos": "Position_hg19"}).to_csv(f, sep="\t", index=False)
    df, meta, w = load(f, "t", tmp_path / "o")
    assert len(df) == 400 and "base_pair_location" in df
    assert meta.build == "GRCh37" and meta.build_inferred
    assert "build_from_header" in {i.code for i in w.items}


def test_header_build_never_overrides_user_build(tmp_path):
    f = tmp_path / "a.tsv"
    _df().rename(columns={"pos": "Position_hg19"}).to_csv(f, sep="\t", index=False)
    _, meta, w = load(f, "t", tmp_path / "o", build="GRCh38")
    assert meta.build == "GRCh38"
    assert "build_conflict" in {i.code for i in w.items}


def test_missing_position_column_is_flagged(tmp_path):
    f = tmp_path / "a.tsv"
    _df().rename(columns={"pos": "weird_coordinate"}).to_csv(f, sep="\t", index=False)
    _, _, w = load(f, "t", tmp_path / "o")
    assert "position_column_missing" in {i.code for i in w.items}


def _qc_input(tmp_path, frac_bad):
    d = _df(1000)
    d.loc[: int(1000 * frac_bad) - 1, "eaf"] = 0.001  # fails the MAF filter
    f = tmp_path / "a.tsv"
    d.to_csv(f, sep="\t", index=False)
    return load(f, "t", tmp_path / "o")[0]


def test_large_loss_warns_with_reasons(tmp_path):
    df = _qc_input(tmp_path, 0.6)
    w = Warnings()
    _, rep, _ = run_qc(df, "GRCh37", w=w)
    item = next(i for i in w.items if i.code == "qc_large_loss")
    assert item.severity == "serious" and "maf_lt_0.01: 600" in item.message
    assert rep["large_loss"] and "qc_removed_many" not in {i.code for i in w.items}   # one warning, not two


def test_moderate_loss_gives_only_qc_removed_many(tmp_path):
    w = Warnings()
    run_qc(_qc_input(tmp_path, 0.4), "GRCh37", w=w)
    assert {"qc_removed_many"} <= {i.code for i in w.items} and "qc_large_loss" not in {i.code for i in w.items}


def test_most_variants_lost_is_an_error_unless_allowed(tmp_path):
    df = _qc_input(tmp_path, 0.95)
    with pytest.raises(GenorError) as e:
        run_qc(df, "GRCh37")
    assert e.value.code == "qc_most_variants_lost" and "maf_lt_0.01" in e.value.hint
    w = Warnings()
    run_qc(df, "GRCh37", allow_large_loss=True, w=w)
    assert "qc_large_loss" in {i.code for i in w.items}


def test_small_loss_is_silent(tmp_path):
    w = Warnings()
    run_qc(_qc_input(tmp_path, 0.1), "GRCh37", w=w)
    assert not {"qc_large_loss"} & {i.code for i in w.items}


def test_load_command_asks_user_and_flag_is_wired(tmp_path):
    from genor.commands import sumstats_load
    d = _df(1000)
    d.loc[:599, "eaf"] = 0.001
    f = tmp_path / "a.tsv"
    d.to_csv(f, sep="\t", index=False)
    r = sumstats_load(f, "t", tmp_path / "o", plots=False)
    assert any("QC removed" in a["question"] for a in r["ask_user"])
    d.loc[:949, "eaf"] = 0.001
    d.to_csv(f, sep="\t", index=False)
    with pytest.raises(GenorError) as e:
        sumstats_load(f, "t", tmp_path / "o2", plots=False)
    assert e.value.code == "qc_most_variants_lost"
    r = sumstats_load(f, "t", tmp_path / "o3", plots=False, allow_large_loss=True)
    assert any(x["code"] == "qc_large_loss" for x in r["warnings"])


def test_chromosome_x_variants_are_kept(tmp_path):
    f = tmp_path / "a.tsv"
    d = _df(400)
    d["chr"] = ["chrX"] * 100 + ["X"] * 100 + ["23"] * 100 + ["25"] * 100
    d.to_csv(f, sep="\t", index=False)
    df, _, w = load(f, "t", tmp_path / "o")
    assert set(df["chromosome"]) == {"23", "25"}
    clean, rep, _ = run_qc(df, "GRCh37", w=w)
    assert rep["removed"].get("bad_chromosome", 0) == 0


def test_manhattan_labels_sex_chromosomes(tmp_path):
    from genor.report.plots import manhattan
    rng = np.random.default_rng(0)
    d = pd.concat([pd.DataFrame({"chromosome": str(c), "base_pair_location": rng.integers(5e7, 2e8, 50),
                                 "p_value": rng.uniform(0, 1, 50)}) for c in (1, 2, 23, 25)])
    import matplotlib.pyplot as plt
    seen = {}
    orig = plt.Axes.set_xticks

    def spy(self, ticks, labels=None, **k):
        seen.update(t=list(ticks), l=list(labels))
        return orig(self, ticks, labels, **k)

    plt.Axes.set_xticks = spy
    try:
        manhattan(d, tmp_path / "m.png")
    finally:
        plt.Axes.set_xticks = orig
    assert seen["l"] == ["1", "2", "X", "XY"]
    # ticks sit at the middle of each chromosome's data, not at offset + max/2
    assert all(b > a for a, b in zip(seen["t"], seen["t"][1:], strict=False))
