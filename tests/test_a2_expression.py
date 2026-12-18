import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset


def _make_dataset(scale: str = "raw") -> ExpressionDataset:
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [1.0, 3.0, 5.0, 7.0],
            "gene_B": [2.0, 2.0, 4.0, 4.0],
        }
    )
    return ExpressionDataset(table, scale=scale)


def test_rank_genes_hand_check_values():
    ds = _make_dataset()
    ranking = ds.rank_genes()

    first = ranking.iloc[0]
    assert first["gene"] == "gene_A"
    assert round(first["mean_treated"], 4) == 6.0
    assert round(first["mean_control"], 4) == 2.0
    assert round(first["log2_fold_change"], 4) == 1.5850
    assert round(first["t_stat"], 4) == 2.8284

    second = ranking.iloc[1]
    assert second["gene"] == "gene_B"
    assert second["t_stat"] == 0.0


def test_rank_genes_top_n():
    ds = _make_dataset()
    ranking = ds.rank_genes(top_n=1)
    assert len(ranking) == 1
    assert ranking.iloc[0]["gene"] == "gene_A"


def test_rank_genes_rejects_zscore():
    ds = _make_dataset(scale="zscore")
    with pytest.raises(ValueError):
        ds.rank_genes()


def test_rank_genes_rejects_single_sample_group():
    table = pd.DataFrame(
        {
            "sample": ["C1", "T1", "T2"],
            "condition": ["control", "treated", "treated"],
            "gene_A": [1.0, 5.0, 7.0],
        }
    )
    ds = ExpressionDataset(table, scale="raw")
    with pytest.raises(ValueError):
        ds.rank_genes()


def test_rank_genes_rejects_bad_top_n():
    ds = _make_dataset()
    with pytest.raises(ValueError):
        ds.rank_genes(top_n=0)
