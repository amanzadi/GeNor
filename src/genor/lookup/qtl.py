# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""eQTL Catalogue: the dataset table and region queries over tabix-indexed summary statistics.

The files are read in place over HTTPS (pysam/htslib range requests); only the small ``.tbi`` index is
downloaded, into the GeNor data directory. All coordinates are GRCh38. Open access, no account.
"""

from __future__ import annotations

import io
import time
from typing import Any

import pandas as pd

from genor.config import data_dir
from genor.errors import GenorError
from genor.lookup import http as H
from genor.lookup import services as S
from genor.lookup.http import request

TABLE_URL = ("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/"
             "tabix_ftp_paths.tsv")
MAX_AGE_DAYS = 30
MAX_REGION_BP = 1_000_000
# the files have no header line; this is the column order documented in the eQTL-Catalogue-resources repository
FILE_COLUMNS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "variant", "ma_samples", "maf", "pvalue",
                "beta", "se", "type", "ac", "an", "r2", "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"]
OUT_COLUMNS = ["variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
               "standard_error", "p_value", "effect_allele_frequency", "n", "molecular_trait_id", "gene_id"]
CHROM_OUT = {"X": "23"}  # GeNor codes X as 23 (load.CHROM_MAP)
_last = 0.0


def _polite() -> None:
    """EBI treats frequent tabix requests as denial-of-service and blocks the address: one every 2 s."""
    global _last
    if H.TRANSPORT is None and (dt := time.monotonic() - _last) < 2:
        time.sleep(2 - dt)
    _last = time.monotonic()


def _dir():
    p = data_dir() / "eqtl-catalogue"
    p.mkdir(parents=True, exist_ok=True)
    return p


def datasets(study: str | None = None, tissue: str | None = None, method: str | None = None,
             refresh: bool = False) -> list[dict[str, Any]]:
    """The uniformly processed, tabix-indexed datasets. ``study`` and ``tissue`` are case-insensitive text
    matches (tissue also searches the sample group and condition); ``method`` is the quantification method
    (ge, exon, tx, txrev, leafcutter, microarray, aptamer). The table is cached for 30 days."""
    f = _dir() / "tabix_ftp_paths.tsv"
    if refresh or not f.exists() or time.time() - f.stat().st_mtime > MAX_AGE_DAYS * 86400:
        f.write_bytes(request("GET", TABLE_URL, raw=True))
    t = pd.read_csv(f, sep="\t", dtype=str)
    t["url"] = t["ftp_path"].str.replace("ftp://", "https://", regex=False)  # same host and path; https is what htslib handles best
    t["sample_size"] = pd.to_numeric(t["sample_size"], errors="coerce").astype("Int64")
    keep = pd.Series(True, index=t.index)
    if study:
        keep &= t["study_label"].str.contains(study, case=False, regex=False) | (t["study_id"] == study)
    if tissue:
        keep &= (t[["tissue_label", "sample_group", "condition_label"]].apply(
            lambda c: c.str.contains(tissue, case=False, regex=False)).any(axis=1))
    if method:
        keep &= t["quant_method"] == method
    t = t[keep].rename(columns={"study_label": "study", "tissue_label": "tissue", "condition_label": "condition"})
    return t[["dataset_id", "study", "study_id", "tissue", "sample_group", "condition", "quant_method",
              "sample_size", "url"]].to_dict("records")


def dataset(dataset_id: str) -> dict[str, Any]:
    rows = [d for d in datasets() if d["dataset_id"] == dataset_id]
    if not rows:
        raise GenorError(f"No eQTL Catalogue dataset {dataset_id}", code="unknown_dataset",
                         hint="List them with: genor lookup qtl-datasets --study <text> --tissue <text>")
    return rows[0]


def _index(url: str):
    """The .tbi of a dataset file, cached. Handed to htslib as a local file: given a remote index it would
    save a copy in the current directory."""
    p = _dir() / "tbi" / (url.rsplit("/", 1)[1] + ".tbi")
    if not p.exists():
        p.parent.mkdir(exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(request("GET", url + ".tbi", raw=True))
        tmp.replace(p)
    return p


def lift38(chrom: pd.Series, pos: pd.Series) -> tuple[pd.Series, pd.Series]:
    """GRCh37 -> GRCh38 with the chain file of ``genor setup liftover``; unmapped entries are NA."""
    from genor import refdata
    from genor.sumstats.liftover import lift, load_chain

    return lift(load_chain(refdata.file_in("chain-hg19-to-hg38")), chrom, pos)


def to_grch38(chrom: str, start: int, end: int, build: str | None) -> tuple[str, int, int]:
    """A region on the stated build as GRCh38 (lifted, end by end, if GRCh37). The build is never assumed."""
    from genor.errors import NeedsUserDecision
    from genor.guards import norm_build

    b = norm_build(build)
    if b is None:
        raise NeedsUserDecision("The genome build of the coordinates is not stated.",
                                "Which genome build are the coordinates on?", ["GRCh37", "GRCh38"])
    if b == "GRCh38":
        return chrom, start, end
    c, p = lift38(pd.Series([chrom, chrom]), pd.Series([start, end]))
    if p.isna().any() or c.nunique() != 1:
        raise GenorError(f"{chrom}:{start}-{end} does not lift cleanly from GRCh37 to GRCh38.", code="liftover_failed",
                         hint="Give the region on GRCh38, or move its ends off unmapped sequence.")
    return str(c.iloc[0]), int(p.min()), int(p.max())


def region(dataset_id: str, chrom: str, start: int, end: int, gene: str | None = None,
           variant: str | None = None) -> pd.DataFrame:
    """Rows of one dataset in chrom:start-end (GRCh38, 1-based, inclusive) in GeNor's column names.
    ``gene``: Ensembl ID or symbol; ``variant``: rsID. effect_allele is the alt allele (the file's), its
    frequency is ac/an and n is an/2 (an counts alleles; exact for autosomes)."""
    import pysam

    if end < start or end - start + 1 > MAX_REGION_BP:
        raise GenorError(f"Region {chrom}:{start}-{end} is {end - start + 1:,} bp; the limit is {MAX_REGION_BP:,}.",
                         code="region_too_large", hint="Query the locus (a few hundred kb) or one gene's window.")
    d = dataset(dataset_id)
    if gene and not gene.startswith("ENSG"):
        hit = S.gene_lookup(symbols=[gene], build="GRCh38")
        if not hit:
            raise GenorError(f"Gene {gene} not found in Ensembl", code="not_found", hint="Use a HGNC symbol or Ensembl gene ID.")
        gene = hit[0]["gene_id"]
    c = str(chrom).replace("chr", "")
    c = {"23": "X"}.get(c, c)
    idx = str(_index(d["url"]))
    for attempt in range(1, 6):
        _polite()
        try:
            with pysam.TabixFile(d["url"], index=idx) as f:
                if c not in f.contigs:
                    raise GenorError(f"Chromosome {chrom} is not in dataset {dataset_id}.", code="bad_region",
                                     hint="Use 1-22 or X, without 'chr'.")
                lines = list(f.fetch(c, max(start - 1, 0), end))
            break
        except (OSError, ValueError) as e:  # EBI sometimes serves a handle without range support ("iteration failed"); retry
            if attempt == 5:
                raise GenorError(f"Could not read {d['url']}: {e}", code="remote_unavailable",
                                 hint="The EBI server may be down, or rate-limiting tabix requests (it asks for one every "
                                      "couple of seconds). Wait a few minutes and retry.") from e
            if H.TRANSPORT is None:
                time.sleep(2)
    df = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", names=FILE_COLUMNS, header=None, dtype=str,
                     na_values=["NA"], keep_default_na=False) if lines else pd.DataFrame(columns=FILE_COLUMNS)
    if gene:
        df = df[df["gene_id"] == gene]
    if variant:
        df = df[df["rsid"] == variant]
    df = df.drop_duplicates(["variant", "molecular_trait_id"])  # a variant with several rsIDs has a row each
    num = {c: pd.to_numeric(df[c]) for c in ("position", "pvalue", "beta", "se", "ac", "an")}
    out = pd.DataFrame({
        "variant_id": df["rsid"].fillna(df["variant"]), "chromosome": df["chromosome"].replace(CHROM_OUT),
        "base_pair_location": num["position"], "effect_allele": df["alt"], "other_allele": df["ref"],
        "beta": num["beta"], "standard_error": num["se"], "p_value": num["pvalue"],
        "effect_allele_frequency": num["ac"] / num["an"], "n": num["an"] / 2,
        "molecular_trait_id": df["molecular_trait_id"], "gene_id": df["gene_id"]})
    return out.reset_index(drop=True)[OUT_COLUMNS]


def lookup(dataset_id: str, region_: str | None = None, variant: str | None = None, gene: str | None = None,
           build: str | None = None, n: int = 25) -> dict[str, Any]:
    """Region or single-variant query for an agent: the n rows with the smallest p and the count."""
    from genor.methods.coloc import parse_region

    if bool(region_) == bool(variant):
        raise GenorError("Give either a region (chr:start-end) or a variant (rsID or chr:pos).", code="bad_param")
    if region_ or ":" in str(variant):
        c, a, z = parse_region(region_ or f"{variant}-{str(variant).split(':')[1]}")
        c, a, z = to_grch38(c, a, z, build)
    else:  # an rsID: its GRCh38 position from Ensembl
        v = S.vep([variant])[0]
        c, a = v["location"].split(":")
        a = z = int(a)
    df = region(dataset_id, c, a, z, gene=gene, variant=variant if variant and not variant.count(":") else None)
    top = df.nsmallest(n, "p_value")
    return {"dataset": dataset(dataset_id), "region_grch38": f"{c}:{a}-{z}", "n_rows": len(df),
            "rows": top.to_dict("records"),
            "note": f"The {len(top)} rows with the smallest p of {len(df)}; coordinates are GRCh38."}
