import pandas as pd
import pytest

from a2_expression import ExpressionDataset, export_ranking


def test_with_metadata_valid_and_extra_rows():
    df = pd.DataFrame(
        {"sample": ["S1", "S2"], "condition": ["control", "treated"], "gene_A": [1.0, 2.0]}
    )
    ds = ExpressionDataset(df)
    meta = pd.DataFrame(
        {"sample": ["S1", "S2", "S3_EXTRA"], "batch": ["B1", "B2", "B3"]}
    )
    merged = ds.with_metadata(meta)
    assert len(merged) == 2
    assert list(merged["batch"]) == ["B1", "B2"]


def test_with_metadata_errors():
    df = pd.DataFrame(
        {"sample": ["S1", "S2"], "condition": ["control", "treated"], "gene_A": [1.0, 2.0]}      
    )
    ds = ExpressionDataset(df)
    with pytest.raises(ValueError):
        ds.with_metadata(pd.DataFrame({"batch": ["B1", "B2"]}))
    with pytest.raises(ValueError):
        ds.with_metadata(pd.DataFrame({"sample": ["S1", "S1"], "batch": ["B1", "B2"]}))
    with pytest.raises(ValueError):
        ds.with_metadata(pd.DataFrame({"sample": ["S1"], "batch": ["B1"]}))


def test_group_summary_condition_and_batch():
    df = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "condition": ["treated", "control", "treated", "control"],
            "gene_A": [10.0, 2.0, 14.0, 4.0],
        }
    )
    ds = ExpressionDataset(df)
    summary = ds.group_summary("condition")
    assert list(summary.columns) == ["condition", "gene_A_mean", "gene_A_std", "gene_A_count"]
    assert list(summary["condition"]) == ["control", "treated"]
    assert summary.loc[0, "gene_A_mean"] == pytest.approx(3.0)
    assert summary.loc[1, "gene_A_mean"] == pytest.approx(12.0)

    meta = pd.DataFrame({"sample": ["S1", "S2", "S3", "S4"], "batch": ["B1", "B1", "B2", "B2"]})
    by_batch = ds.group_summary("batch", meta)
    assert list(by_batch["batch"]) == ["B1", "B2"]

    with pytest.raises(ValueError):
        ds.group_summary("nonexistent_col", meta)


def test_to_csv_and_export_ranking(tmp_path):
    df = pd.DataFrame(
        {"sample": ["S1", "S2"], "condition": ["control", "treated"], "gene_A": [1.0, 2.0]}
    )
    ds = ExpressionDataset(df)
    out_csv = ds.to_csv(tmp_path / "nested" / "table.csv")
    assert out_csv.exists()
    assert list(pd.read_csv(out_csv).columns) == ["sample", "condition", "gene_A"]

    ranking = pd.DataFrame({"rank": [1], "gene": ["gene_A"], "t_stat": [1.234567]})
    out_rank = export_ranking(ranking, tmp_path / "rank" / "r.csv", decimals=2)
    assert out_rank.exists()
    assert pd.read_csv(out_rank).loc[0, "t_stat"] == 1.23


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
