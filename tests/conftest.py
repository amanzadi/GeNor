# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

import json
from pathlib import Path

import pytest

GOLDEN = Path(__file__).parent / "golden"


@pytest.fixture(autouse=True)
def isolated_home(tmp_path, monkeypatch):
    """Every test gets its own GeNor data/config/jobs dirs."""
    monkeypatch.setenv("GENOR_HOME", str(tmp_path / "genor_home"))
    monkeypatch.delenv("GENOR_DATA_DIR", raising=False)
    monkeypatch.delenv("GENOR_CONFIG_DIR", raising=False)
    monkeypatch.delenv("GENOR_JOBS_DIR", raising=False)
    yield


@pytest.fixture(scope="session")
def expected_r():
    return json.loads((GOLDEN / "expected_r.json").read_text())


@pytest.fixture
def example_dir(tmp_path):
    from genor.commands import example

    example(tmp_path / "ex")
    return tmp_path / "ex"


@pytest.fixture
def loaded_pair(example_dir):
    from genor.commands import sumstats_load

    sumstats_load(example_dir / "bmi_sim.tsv.gz", "BMI_sim", example_dir / "bmi", ancestry="EUR", plots=False)
    sumstats_load(example_dir / "mdd_sim.tsv.gz", "MDD_sim", example_dir / "mdd", ancestry="EUR",
                  population_prevalence=0.15, plots=False)
    return example_dir / "bmi", example_dir / "mdd"


@pytest.fixture
def sldsc_ref():
    """A tiny S-LDSC reference 'installed' in the test home: 22 chromosomes x 12 SNPs, annotations base, A, B
    (A and B overlap) with .annot/.frq for 30 SNPs per chromosome (the 12 HapMap3 ones and 18 others),
    weights, a 2-annotation baseline for cts, and an .ldcts with two cell types. Returns the paths."""
    import gzip

    import numpy as np

    from genor import refdata

    rng = np.random.default_rng(7)

    def mark(name):
        refdata.dataset_dir(name).mkdir(parents=True, exist_ok=True)
        refdata._marker(name).write_text("{}")
        pre = refdata.dataset_dir(name) / refdata.entry(name)["prefix"]
        pre.parent.mkdir(parents=True, exist_ok=True)
        return str(pre)

    def write(path, header, rows):
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "wt") as f:
            f.write("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))

    bld, frq, wts, base = (mark(n) for n in ("ldsc-baselineld-eur", "ldsc-frq-eur", "ldsc-weights-eur", "ldsc-baseline-eur"))
    cts = Path(refdata.dataset_dir("ldsc-baseline-eur")).parent / "cts"
    cts.mkdir()
    for c in range(1, 23):
        n = 30
        snps = [f"rs{c}_{i}" for i in range(n)]
        a = (rng.random(n) < 0.3).astype(int)
        b = ((rng.random(n) < 0.3) | (a & (rng.random(n) < 0.5))).astype(int)
        maf = np.round(rng.uniform(0.01, 0.5, n), 4)
        write(f"{bld}{c}.annot.gz", ["CHR", "BP", "SNP", "CM", "base", "A", "B"],
              [(c, 100 * i, s, 0, 1, a[i], b[i]) for i, s in enumerate(snps)])
        Path(f"{frq}{c}.frq").write_text("CHR SNP A1 A2 MAF NCHROBS\n" + "".join(
            f"{c} {s} A G {maf[i]} 978\n" for i, s in enumerate(snps)))
        hm3 = range(0, n, 2)[:12]
        l2 = {i: (rng.uniform(5, 50), rng.uniform(0, 10), rng.uniform(0, 10)) for i in hm3}
        write(f"{bld}{c}.l2.ldscore.gz", ["CHR", "SNP", "BP", "baseL2", "AL2", "BL2"],
              [(c, snps[i], 100 * i, *np.round(l2[i], 3)) for i in hm3])
        Path(f"{bld}{c}.l2.M_5_50").write_text(f"{int((maf > .05).sum())}\t{int(a[maf > .05].sum())}\t{int(b[maf > .05].sum())}\n")
        write(f"{wts}{c}.l2.ldscore.gz", ["CHR", "SNP", "BP", "L2"], [(c, snps[i], 100 * i, round(l2[i][0], 3)) for i in hm3])
        write(f"{base}{c}.l2.ldscore.gz", ["CHR", "SNP", "BP", "baseL2", "BL2"],
              [(c, snps[i], 100 * i, round(l2[i][0], 3), round(l2[i][2], 3)) for i in hm3])
        Path(f"{base}{c}.l2.M_5_50").write_text("20\t6\n")
        # ctA is annotation A (not in the baseline), ctB and the control are unrelated LD scores
        for name, v in (("ctA", [l2[i][1] for i in hm3]), ("ctB", rng.uniform(0, 10, 12)), ("control", rng.uniform(0, 20, 12))):
            write(str(cts / f"{name}.{c}.l2.ldscore.gz"), ["CHR", "SNP", "BP", "L2"],
                  [(c, snps[i], 100 * i, round(x, 3)) for i, x in zip(hm3, v, strict=True)])
            (cts / f"{name}.{c}.l2.M_5_50").write_text("10\n")
    (cts / "test.ldcts").write_text("ctA\tctA.,control.\nctB\tctB.,control.\n")
    return {"baselineld": bld, "frq": frq, "ldcts": cts / "test.ldcts"}


@pytest.fixture
def sldsc_trait(tmp_path, sldsc_ref):
    """Writes a trait over the S-LDSC reference SNPs: make(name, ancestry=..., **meta) -> trait dir."""
    import numpy as np
    import pandas as pd

    from genor.sumstats.load import TraitMeta, save_trait

    ld = pd.concat(pd.read_csv(f"{sldsc_ref['baselineld']}{c}.l2.ldscore.gz", sep="\t") for c in range(1, 23))

    def make(name, ancestry="EUR", **meta):
        rng = np.random.default_rng(1)
        chi2 = 1 + 2e-3 * (ld["baseL2"] + 8 * ld["AL2"]).to_numpy()
        d = pd.DataFrame({"variant_id": ld["SNP"].to_numpy(), "effect_allele": "A", "other_allele": "G",
                          "z": np.sqrt(chi2) * rng.choice([-1, 1], len(ld)) * rng.uniform(0.6, 1.4, len(ld)),
                          "n": 50_000.0})
        save_trait(d, TraitMeta(trait=name, build="GRCh37", ancestry=ancestry, n=50_000, **meta), tmp_path / name)
        return tmp_path / name

    return make
