# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""The LD sign convention used for SuSiE, proven on the installed 1000 Genomes EUR panel.

Needs PLINK 2 and the g1000-eur panel (``genor setup clump-eur``, 288 MB download), so it
runs only with ``-m slow`` and GENOR_TEST_HOME pointing at a GeNor home that has both.
"""

import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genor.methods import susie as S

pytestmark = pytest.mark.slow


@pytest.fixture
def panel(monkeypatch):
    home = os.environ.get("GENOR_TEST_HOME")
    if not home:
        pytest.skip("set GENOR_TEST_HOME to a GeNor home with plink2 and g1000-eur installed")
    monkeypatch.setenv("GENOR_HOME", home)
    from genor import backends, refdata

    try:
        return refdata.plink_prefix("g1000-eur") + "22", str(backends.require("plink2"))
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"panel or plink2 missing: {e}")


def _subset(plink2: str, bfile: str, out: Path, ids: list[str], extra: list[str] = ()) -> str:
    (out.parent / "ids.txt").write_text("\n".join(ids) + "\n")
    subprocess.run([plink2, "--bfile", bfile, "--extract", str(out.parent / "ids.txt"), *extra,
                    "--make-bed", "--out", str(out)], check=True, capture_output=True)
    return str(out)


def _bim(prefix: str) -> pd.DataFrame:
    return pd.read_csv(f"{prefix}.bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"])


def _a1_dosage_corr(plink2: str, prefix: str, out: Path) -> tuple[list[str], np.ndarray]:
    """Correlation of A1-allele counts computed in numpy from dosages PLINK 2 exports."""
    subprocess.run([plink2, "--bfile", prefix, "--export", "A", "--out", str(out)], check=True, capture_output=True)
    raw = pd.read_csv(f"{out}.raw", sep="\t")
    a1 = _bim(prefix).set_index("id")["a1"]
    ids, cols = [], []
    for c in raw.columns[6:]:
        vid, counted = c.rsplit("_", 1)
        ids.append(vid)
        x = raw[c].to_numpy(float)
        cols.append(x if counted == a1[vid] else 2 - x)
    return ids, np.corrcoef(np.array(cols))


def test_ref_based_r_is_a1_dosage_correlation(panel, tmp_path):
    bfile, plink2 = panel
    bim = _bim(bfile)
    ids = list(bim[(bim.pos > 20_000_000) & bim.id.str.startswith("rs")].id.drop_duplicates(keep=False)[:40])
    sub = _subset(plink2, bfile, tmp_path / "sub", ids)
    (tmp_path / "ids2.txt").write_text("\n".join(ids) + "\n")
    rid, R, freq = S.plink_r(sub, tmp_path / "ids2.txt", tmp_path / "ld")
    did, C = _a1_dosage_corr(plink2, sub, tmp_path / "dos")
    assert rid == did
    np.testing.assert_allclose(R, C, atol=1e-12)
    assert (np.abs(R[np.triu_indices(len(rid), 1)]) > 0.3).sum() > 5  # region has real LD of both signs
    assert (R < -0.3).any() and (R > 0.3).any()
    # freq is the panel frequency of A1 (.bim column 5)
    raw = pd.read_csv(tmp_path / "dos.raw", sep="\t")
    a1 = _bim(sub).set_index("id")["a1"]
    for c in raw.columns[6:9]:
        vid, counted = c.rsplit("_", 1)
        f = raw[c].mean() / 2
        assert freq[vid] == pytest.approx(f if counted == a1[vid] else 1 - f, abs=1e-6)


def test_flipping_alleles_flips_row_sign_and_aligned_z(panel, tmp_path):
    bfile, plink2 = panel
    bim = _bim(bfile)
    ids = list(bim[(bim.pos > 20_000_000) & bim.id.str.startswith("rs")].id.drop_duplicates(keep=False)[:40])
    (tmp_path / "o").mkdir()
    orig = _subset(plink2, bfile, tmp_path / "o" / "sub", ids)
    ob = _bim(orig)
    rid, R0, _ = S.plink_r(orig, _ids(tmp_path / "o", ids), tmp_path / "o" / "ld")
    # pick a non-palindromic variant in LD with others; make its A1 (minor) allele the REF allele
    pal = (ob.set_index("id").loc[rid, "a1"] + ob.set_index("id").loc[rid, "a2"]).isin(["AT", "TA", "CG", "GC"])
    k = int(np.argmax(np.where(pal, -1, (np.abs(R0) > 0.3).sum(axis=1))))
    vk = rid[k]
    (tmp_path / "f").mkdir()
    (tmp_path / "f" / "ref.txt").write_text(f"{vk}\t{ob.set_index('id').loc[vk, 'a1']}\n")
    flipped = _subset(plink2, orig, tmp_path / "f" / "sub", ids, ["--ref-allele", "force", str(tmp_path / "f" / "ref.txt")])
    fb = _bim(flipped).set_index("id")
    assert fb.loc[vk, "a2"] == ob.set_index("id").loc[vk, "a1"]  # REF changed for that variant only
    _, R1, _ = S.plink_r(flipped, _ids(tmp_path / "f", ids), tmp_path / "f" / "ld")
    D = np.ones(len(rid))
    D[k] = -1
    np.testing.assert_allclose(R1, D[:, None] * R0 * D[None, :], atol=1e-12)
    # 'ref-based' matters: the default (major-allele) sign would not have changed
    subprocess.run([plink2, "--bfile", flipped, "--r-unphased", "square", "bin", "--out", str(tmp_path / "f" / "maj")],
                   check=True, capture_output=True)
    _, Rmaj = S.read_vcor_bin(tmp_path / "f" / "maj")
    np.testing.assert_allclose(Rmaj, R0, atol=1e-12)
    # a trait reported on the original A1 allele is aligned to each panel's A1: z flips with the row
    ob_i = ob.set_index("id").loc[rid]
    trait = pd.DataFrame({"variant_id": rid, "effect_allele": ob_i["a1"].to_numpy(),
                          "other_allele": ob_i["a2"].to_numpy(), "z": np.linspace(1, 3, len(rid)),
                          "effect_allele_frequency": 0.2})
    a0, _ = S.align_to_panel(trait, ob[["id", "a1", "a2"]], None)
    a1, _ = S.align_to_panel(trait, fb.reset_index()[["id", "a1", "a2"]], None)
    keep = [i for i, v in enumerate(rid) if not pal.iloc[i]]  # palindromes need frequencies; dropped here
    z0 = a0.set_index("variant_id").loc[[rid[i] for i in keep], "z"].to_numpy()
    z1 = a1.set_index("variant_id").loc[[rid[i] for i in keep], "z"].to_numpy()
    np.testing.assert_allclose(z1, D[keep] * z0)
    assert D[keep].min() == -1


def _ids(d: Path, ids: list[str]) -> Path:
    p = d / "ids_ld.txt"
    p.write_text("\n".join(ids) + "\n")
    return p
