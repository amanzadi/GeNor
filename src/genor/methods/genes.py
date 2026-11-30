# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Loci to genes, and the tissue expression of those genes.

Positional mapping only: the nearest protein-coding gene to each index variant (Ensembl).
The GTEx table is shown as is (median TPM); GeNor computes no enrichment statistic from it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from genor.lookup import services as S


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
    """nTPM per cell type (Human Protein Atlas single-cell type table) for the genes, matched on
    Ensembl ID, else on symbol. Index: gene symbol; columns: cell types."""
    h = pd.read_csv(tsv, sep="\t", usecols=["Gene", "Gene name", "Cell type", "nTPM"])
    wide = h.pivot_table(index=["Gene", "Gene name"], columns="Cell type", values="nTPM", aggfunc="first")
    by_id = wide.droplevel("Gene name")
    by_sym = wide.droplevel("Gene")
    by_sym = by_sym[~by_sym.index.duplicated()]
    out = {}
    for _, r in genes.drop_duplicates("gene").iterrows():
        if pd.notna(r.get("gene_id")) and r["gene_id"] in by_id.index:
            out[r["gene"]] = by_id.loc[r["gene_id"]]
        elif r["gene"] in by_sym.index:
            out[r["gene"]] = by_sym.loc[r["gene"]]
    return pd.DataFrame(out).T.rename_axis("gene") if out else pd.DataFrame(columns=wide.columns).rename_axis("gene")
