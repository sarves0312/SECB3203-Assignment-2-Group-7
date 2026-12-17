"""Visible tests: a few clear cases. The hidden tests use YOUR group's data and other values as well."""
import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset, clean_expression


def table():
    return pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [1.0, 2.0, 3.0, 4.0],
            "gene_B": [4.0, 3.0, 2.0, 9.0],
        }
    )


def test_clean_expression_normalises_labels_and_ids():
    raw = pd.DataFrame({"sample": ["s1 ", "S2"], "condition": ["Treated", "control "], "gene_A": [1.0, 2.0]})
    out, log = clean_expression(raw)
    assert list(out["sample"]) == ["S1", "S2"]
    assert list(out["condition"]) == ["treated", "control"]
    assert log["rows_in"] == 2 and log["rows_out"] == 2


def test_dataset_accepts_a_valid_table():
    ds = ExpressionDataset(table())
    assert len(ds) == 4
    assert ds.genes == ["gene_A", "gene_B"]
    assert ds.matrix().shape == (2, 4)


def test_dataset_rejects_an_unknown_condition():
    bad = table()
    bad.loc[0, "condition"] = "unknown"
    with pytest.raises(ValueError):
        ExpressionDataset(bad)


def test_cpm_columns_add_up_to_one_million():
    cpm = ExpressionDataset(table()).cpm()
    assert np.allclose(cpm.matrix().sum(axis=0), 1_000_000)


def test_rank_genes_has_the_expected_columns():
    ranking = ExpressionDataset(table()).rank_genes()
    assert list(ranking.columns) == ["rank", "gene", "mean_treated", "mean_control", "log2_fold_change", "t_stat"]
