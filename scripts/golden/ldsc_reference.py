# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

# Run in a folder holding bmi.sumstats and mdd.sumstats (gunzipped tests/golden/ldsc_*.sumstats.gz):
#   python ldsc_reference.py <ldsc checkout> <GeNor refdata dir>     (writes ./ldsc_expected.json)
# with numpy 1.26, pandas 2.2.3, scipy, bitarray (ldsc313 cannot read .annot.gz under pandas 3).
# The --h2-cts case uses a constructed .ldcts (see make_fake_cts); tests/test_ldsc_partitioned_golden.py
# builds the same files.

import inspect
import json
import os
import sys

import pandas as pd

sys.path.insert(0, sys.argv[1])
import ldsc
from ldscore import sumstats as S

parser = ldsc.parser
R = sys.argv[2]
W = f"{R}/ldsc-weights-eur/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
# two baselineLD v2.2 annotations that are not in baseline v1.2 stand in for cell types, a third for the control
FAKE_CTS = {"Villar_enhancer": "Human_Enhancer_Villar", "Villar_promoter": "Human_Promoter_Villar",
            "control": "GERP.RSsup4"}


def make_fake_cts(baselineld_prefix, dst):
    os.makedirs(dst, exist_ok=True)
    names = list(pd.read_csv(f"{baselineld_prefix}1.l2.ldscore.gz", sep="\t", nrows=0).columns[3:])
    for c in range(1, 23):
        d = pd.read_csv(f"{baselineld_prefix}{c}.l2.ldscore.gz", sep="\t")
        m = open(f"{baselineld_prefix}{c}.l2.M_5_50").read().split()
        for name, col in FAKE_CTS.items():
            d[["CHR", "SNP", "BP", col + "L2"]].rename(columns={col + "L2": "L2"}).to_csv(
                f"{dst}/{name}.{c}.l2.ldscore.gz", sep="\t", index=False)
            open(f"{dst}/{name}.{c}.l2.M_5_50", "w").write(m[names.index(col + "L2")] + "\n")
    with open(f"{dst}/fake.ldcts", "w") as f:
        for name in ("Villar_enhancer", "Villar_promoter"):
            f.write(f"{name}\t{name}.,control.\n")


out = {}
for mode, val in (("h2", "bmi.sumstats"), ("rg", "bmi.sumstats,mdd.sumstats")):
    args = parser.parse_args([f"--{mode}", val, "--ref-ld-chr", f"{R}/ldsc-ldscores-eur/LDscore/LDscore.",
        "--w-ld-chr", W, "--out", f"g_{mode}"])
    log = ldsc.Logger(f"g_{mode}.log")
    if mode == "h2":
        h = S.estimate_h2(args, log)
        out["h2"] = {"h2": float(h.tot), "se": float(h.tot_se), "intercept": float(h.intercept), "intercept_se": float(h.intercept_se)}
    else:
        r = S.estimate_rg(args, log)[0]
        out["rg"] = {"rg": float(r.rg_ratio), "se": float(r.rg_se), "h2_1": float(r.hsq1.tot), "h2_1_se": float(r.hsq1.tot_se),
                     "h2_2": float(r.hsq2.tot), "h2_2_se": float(r.hsq2.tot_se), "gencov": float(r.gencov.tot),
                     "gencov_se": float(r.gencov.tot_se), "gencov_intercept": float(r.gencov.intercept)}

# partitioned h2, baselineLD v2.2, as in the LDSC wiki "Partitioned Heritability" tutorial
args = parser.parse_args(["--h2", "bmi.sumstats", "--ref-ld-chr", f"{R}/ldsc-baselineld-eur/baselineLD.",
    "--w-ld-chr", W, "--overlap-annot", "--frqfile-chr", f"{R}/ldsc-frq-eur/1000G_Phase3_frq/1000G.EUR.QC.",
    "--print-coefficients", "--out", "g_part"])
h = S.estimate_h2(args, ldsc.Logger("g_part.log"))
t = pd.read_csv("g_part.results", sep="\t")
out["partitioned"] = {"h2": float(h.tot), "se": float(h.tot_se), "intercept": float(h.intercept),
                      "intercept_se": float(h.intercept_se), "table": t.to_dict(orient="list")}

# cell-type-specific (LDSC-SEG) on baseline v1.2
# ldsc313 fails here with any pandas (`.loc[:,1:]` on string column labels); bulik/ldsc had `.ix[:,1:]`,
# i.e. every column after SNP. Patch that one expression to the positional `.iloc[:,1:]` it meant.
exec(inspect.getsource(S.cell_type_specific).replace(".loc[:,1:]", ".iloc[:,1:]"), S.__dict__)
make_fake_cts(f"{R}/ldsc-baselineld-eur/baselineLD.", "cts")
os.chdir("cts")
args = parser.parse_args(["--h2-cts", "../bmi.sumstats", "--ref-ld-chr", f"{R}/ldsc-baseline-eur/baseline_v1.2/baseline.",
    "--ref-ld-chr-cts", "fake.ldcts", "--w-ld-chr", W, "--out", "../g_cts"])
S.cell_type_specific(args, ldsc.Logger("../g_cts.log"))
os.chdir("..")
out["cts"] = pd.read_csv("g_cts.cell_type_results.txt", sep="\t").to_dict(orient="list")
# ldsc.py logs to stdout, so the result goes to a file; NaN (Enrichment_p of `base`) becomes null
with open("ldsc_expected.json", "w") as f:
    f.write(json.dumps(out, indent=1).replace("NaN", "null"))
