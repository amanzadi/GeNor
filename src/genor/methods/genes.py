# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Loci to genes, their names and functions, and the tissue expression of those genes.

Positional mapping only: the nearest protein-coding gene to each index variant (Ensembl).
The GTEx table is shown as is (median TPM); GeNor computes no enrichment statistic from it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from genor.errors import GenorError
from genor.lookup import services as S
from genor.methods.coloc import credible_set, parse_region


def _distance(gene: dict[str, Any], pos: int) -> int:
    """Base pairs from a position to the gene body (0 inside the gene)."""
    return 0 if gene["start"] <= pos <= gene["end"] else min(abs(pos - gene["start"]), abs(pos - gene["end"]))


def nearest_genes(loci: pd.DataFrame, build: str, window_kb: int) -> pd.DataFrame:
    """One row per locus: the nearest protein-coding gene within ``window_kb`` of the index variant."""
    rows: list[dict[str, Any]] = []
    for _, r in loci.iterrows():
        chrom, pos = str(r["chromosome"]), int(r["base_pair_location"])
        genes = [g for g in S.genes_in_region(chrom, max(1, pos - window_kb * 1000), pos + window_kb * 1000, build)
                 if g["biotype"] == "protein_coding"]
        row: dict[str, Any] = {"locus": r.get("variant_id") or f"{chrom}:{pos}", "chromosome": chrom,
                               "base_pair_location": pos, "p_value": r.get("p_value"),
                               "gene": None, "gene_id": None, "distance_bp": None,
                               "n_protein_coding_in_window": len(genes)}
        if genes:
            d, g = min(((_distance(g, pos), g) for g in genes), key=lambda x: x[0])
            row.update(gene=g["symbol"] or g["gene_id"], gene_id=g["gene_id"], distance_bp=d)
        rows.append(row)
    return pd.DataFrame(rows)


ANNOTATION_COLUMNS = ["gene", "gene_id", "name", "biotype", "function"]


def annotate(genes: pd.DataFrame, build: str | None, warn: Any) -> pd.DataFrame:
    """Name and biotype (Ensembl) and the UniProt function summary (Open Targets) of each gene.

    Two batched requests at most per service. A service that fails leaves its columns empty and
    calls ``warn(service, error)``; the gene step goes on."""
    g = genes.dropna(subset=["gene"]).drop_duplicates("gene")
    out = pd.DataFrame({"gene": g["gene"].astype(str), "gene_id": g["gene_id"] if "gene_id" in g else None,
                        "name": None, "biotype": None, "function": None}).reset_index(drop=True)
    has_id = out["gene_id"].notna()
    try:
        rows = S.gene_lookup(ids=list(out.loc[has_id, "gene_id"]), build=build or "GRCh38")
        if (~has_id).any():  # user-supplied symbols: current names on GRCh38
            rows += S.gene_lookup(symbols=list(out.loc[~has_id, "gene"]), build="GRCh38")
    except GenorError as err:
        warn("Ensembl", err)
    else:
        by_id = {r["gene_id"]: r for r in rows}
        by_sym = {r["symbol"]: r for r in rows if r["symbol"]}
        for i, r in out.iterrows():
            hit = by_id.get(r["gene_id"]) if pd.notna(r["gene_id"]) else by_sym.get(r["gene"])
            if hit:
                out.loc[i, ["gene_id", "name", "biotype"]] = [hit["gene_id"], hit["description"], hit["biotype"]]
    ids = list(out["gene_id"].dropna())
    if ids:
        try:
            fn = S.ot_functions(ids)
        except GenorError as err:
            warn("Open Targets", err)
        else:
            out["function"] = out["gene_id"].map(fn)
    return out[ANNOTATION_COLUMNS]


def gtex_expression(gct: Path, genes: pd.DataFrame) -> pd.DataFrame:
    """Median TPM per tissue for the genes (matched on Ensembl ID, else on symbol). Index: gene symbol."""
    g = pd.read_csv(gct, sep="\t", skiprows=2)
    g["gene_id"] = g["Name"].str.split(".").str[0]
    by_id = g.drop_duplicates("gene_id").set_index("gene_id")
    by_sym = g.drop_duplicates("Description").set_index("Description")
    tissues = [c for c in g.columns if c not in ("Name", "Description", "gene_id")]
    out = {}
    for _, r in genes.drop_duplicates("gene").iterrows():
        if pd.notna(r.get("gene_id")) and r["gene_id"] in by_id.index:
            out[r["gene"]] = by_id.loc[r["gene_id"], tissues]
        elif r["gene"] in by_sym.index:
            out[r["gene"]] = by_sym.loc[r["gene"], tissues]
    return pd.DataFrame(out).T.rename_axis("gene") if out else pd.DataFrame(columns=tissues).rename_axis("gene")


def hpa_cell_types(tsv: Path, genes: pd.DataFrame) -> pd.DataFrame:
    """Expression per cell type (Human Protein Atlas single-cell type table) for the genes, matched on
    Ensembl ID, else on symbol. Index: gene symbol; columns: cell types. ``attrs["unit"]`` is the
    value column of the file (nCPM from v24 on, nTPM before)."""
    head = pd.read_csv(tsv, sep="\t", nrows=0).columns
    unit = next((u for u in ("nCPM", "nTPM") if u in head), None)
    if unit is None or not {"Gene", "Gene name", "Cell type"} <= set(head):
        raise GenorError(f"{tsv} has no Gene / Gene name / Cell type / nCPM (or nTPM) columns", code="refdata_corrupt",
                         hint="Fetch the dataset again: genor refdata fetch hpa-single-cell-type")
    ids, syms = set(genes["gene_id"].dropna()), set(genes["gene"].dropna())
    keep, types = [], set()
    for ch in pd.read_csv(tsv, sep="\t", usecols=["Gene", "Gene name", "Cell type", unit], chunksize=500_000):
        types |= set(ch["Cell type"].unique())  # every cell type stays a column, as when the whole table is pivoted
        keep.append(ch[ch["Gene"].isin(ids) | ch["Gene name"].isin(syms)])
    h = pd.concat(keep)
    wide = h.pivot_table(index=["Gene", "Gene name"], columns="Cell type", values=unit, aggfunc="first")
    wide = wide.reindex(columns=sorted(types))
    by_id = wide.droplevel("Gene name")
    by_sym = wide.droplevel("Gene")
    by_sym = by_sym[~by_sym.index.duplicated()]
    out = {}
    for _, r in genes.drop_duplicates("gene").iterrows():
        if pd.notna(r.get("gene_id")) and r["gene_id"] in by_id.index:
            out[r["gene"]] = by_id.loc[r["gene_id"]]
        elif r["gene"] in by_sym.index:
            out[r["gene"]] = by_sym.loc[r["gene"]]
    res = pd.DataFrame(out).T.rename_axis("gene") if out else pd.DataFrame(columns=wide.columns).rename_axis("gene")
    res.attrs["unit"] = unit
    return res


# ----------------------------------------------------------------- gene mapping (several evidence types)

# protein-coding consequences from most to least severe; synonymous and non-coding terms are not evidence here
CODING = ("stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant", "stop_lost",
          "start_lost", "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant")


def candidates(locus: pd.Series, finemaps: list[tuple[Path, dict[str, Any]]]) -> tuple[pd.DataFrame, str]:
    """Candidate causal variants of one locus, best posterior first, and where they came from: the SuSiE
    credible sets of fine-mapping runs covering the index variant, else the ABF credible set of one that does,
    else the index variant alone (``posterior`` is empty then)."""
    chrom, pos = str(locus["chromosome"]), int(locus["base_pair_location"])
    cols = ["variant_id", "chromosome", "base_pair_location", "posterior"]

    def covers(m: dict[str, Any]) -> bool:
        c, a, b = parse_region(m["summary"]["region"])
        return c == chrom and a <= pos <= b

    def susie(d: Path, m: dict[str, Any]) -> pd.DataFrame:
        v = pd.read_csv(d / "susie_variants.tsv", sep="\t", dtype={"chromosome": str})
        return v[v["cs"].notna()].assign(posterior=v["pip"])[cols]

    def abf(d: Path, m: dict[str, Any]) -> pd.DataFrame:
        t = pd.read_csv(d / "finemap.tsv", sep="\t", dtype={"chromosome": str})
        ids = set(credible_set((t["PP"] / t["PP"].sum()).to_numpy(), t["variant_id"].to_numpy(),
                               m["summary"]["credible_set_level"]))
        return t[t["variant_id"].isin(ids)].assign(posterior=t["PP"])[cols]

    for cmd, read, name in (("finemap.susie", susie, "susie"), ("finemap.abf", abf, "abf")):
        got = [read(d, m) for d, m in finemaps if m["command"] == cmd and covers(m)]
        got = [g for g in got if len(g)]
        if got:
            return pd.concat(got).drop_duplicates("variant_id").sort_values("posterior", ascending=False), name
    return pd.DataFrame([{"variant_id": locus["variant_id"], "chromosome": chrom, "base_pair_location": pos,
                          "posterior": None}]), "index_variant"


def coding_consequence(vep_rows: list[dict[str, Any]]) -> dict[str, tuple[str, str]]:
    """Ensembl gene ID -> (most severe coding consequence, rsID) over the VEP rows; genes without one are absent."""
    best: dict[str, tuple[int, str, str]] = {}
    for r in vep_rows:
        for g in r["gene_consequences"]:
            for t in g["terms"]:
                if t in CODING and (g["gene_id"] not in best or CODING.index(t) < best[g["gene_id"]][0]):
                    best[g["gene_id"]] = (CODING.index(t), t, r["id"])
    return {k: (v[1], v[2]) for k, v in best.items()}
