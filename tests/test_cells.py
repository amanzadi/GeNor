# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

"""Cell-type expression of mapped genes (Human Protein Atlas single-cell type table)."""

import pandas as pd
import pytest

from genor import bundles, refdata
from genor.commands import genes_run
from genor.errors import GenorError
from genor.lookup import http as H
from genor.methods import genes as G

from .test_mcp_and_lookups import _transport

HPA = ("Gene\tGene name\tCell type\tnCPM\n"
       "ENSG00000169174\tPCSK9\tHepatocytes\t50.5\nENSG00000169174\tPCSK9\tT-cells\t0.1\n"
       "ENSG00000130164\tLDLR\tHepatocytes\t30\nENSG00000130164\tLDLR\tT-cells\t5\n"
       "ENSG00000084674\tAPOB\tHepatocytes\t900\nENSG00000084674\tAPOB\tT-cells\t0\n")


@pytest.fixture
def hpa(tmp_path, monkeypatch):
    f = tmp_path / "hpa.tsv"
    f.write_text(HPA.replace("\\t", "\t").replace("\\n", "\n"))
    monkeypatch.setattr(refdata, "is_installed", lambda n: n == "hpa-single-cell-type")
    monkeypatch.setattr(refdata, "file_in", lambda n: f)
    monkeypatch.setattr(refdata, "info_for_manifest", lambda n: {"licence": "test"})
    return f


def test_table_shape_and_id_then_symbol_matching(hpa):
    genes = pd.DataFrame({"gene": ["PCSK9", "LDLR", "APOB", "NOPE"],
                          "gene_id": ["ENSG00000169174", None, "ENSG_WRONG", None]})
    t = G.hpa_cell_types(hpa, genes)
    assert t.index.name == "gene" and list(t.index) == ["PCSK9", "LDLR", "APOB"]   # ID, symbol, symbol fallback
    assert set(t.columns) == {"Hepatocytes", "T-cells"}
    assert t.loc["APOB", "Hepatocytes"] == 900 and t.loc["LDLR", "T-cells"] == 5


def test_value_column_is_nCPM_or_nTPM(hpa, tmp_path):
    genes = pd.DataFrame({"gene": ["APOB"], "gene_id": ["ENSG00000084674"]})
    assert G.hpa_cell_types(hpa, genes).attrs["unit"] == "nCPM"
    old = tmp_path / "v23.tsv"
    old.write_text(HPA.replace("nCPM", "nTPM"))
    t = G.hpa_cell_types(old, genes)
    assert t.attrs["unit"] == "nTPM" and t.loc["APOB", "Hepatocytes"] == 900
    bad = tmp_path / "bad.tsv"
    bad.write_text(HPA.replace("nCPM", "value"))
    with pytest.raises(GenorError) as e:
        G.hpa_cell_types(bad, genes)
    assert e.value.code == "refdata_corrupt"


def test_genes_run_writes_cells_and_summary(hpa, tmp_path, monkeypatch):
    monkeypatch.setattr(H, "TRANSPORT", _transport())
    r = genes_run(tmp_path / "g", gene=["PCSK9", "LDLR", "APOB"])
    assert r["summary"]["cell_types"] == {"source": "Human Protein Atlas v25 single-cell type nCPM",
                                          "unit": "nCPM", "n_genes_matched": 3, "n_cell_types": 2}
    c = pd.read_csv(tmp_path / "g" / "cells.tsv", sep="\t")
    assert list(c.columns) == ["gene", "Hepatocytes", "T-cells"] and c["gene"].tolist() == ["PCSK9", "LDLR", "APOB"]
    assert "hpa_cells_not_installed" not in {w["code"] for w in r["warnings"]}


def test_warning_when_not_installed(tmp_path, monkeypatch):
    monkeypatch.setattr(H, "TRANSPORT", _transport())
    monkeypatch.setattr(refdata, "is_installed", lambda n: False)
    r = genes_run(tmp_path / "g", gene=["PCSK9", "LDLR"])
    w = next(w for w in r["warnings"] if w["code"] == "hpa_cells_not_installed")
    assert w["severity"] == "info" and "genor setup genes --yes" in w["message"] and "16.3 MB" in w["message"]
    assert "cell_types" not in r["summary"] and not (tmp_path / "g" / "cells.tsv").exists()


def test_genes_component_lists_the_dataset():
    assert "hpa-single-cell-type" in bundles.COMPONENTS["genes"]["refdata"]
    names = [i["name"] for i in bundles.setup(["genes"])["to_install"] if True]
    assert "hpa-single-cell-type" in names
    e = refdata.entry("hpa-single-cell-type")
    assert e["hash"].startswith("sha256:") and e["unpack"] == "zip" and e["provides"] == ["genes.cell_types"]
