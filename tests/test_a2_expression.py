import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset, counts_to_dataset, export_ranking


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


# ---- Member 3 (paan): NumPy normalisation tests -------------------------------------------


def _norm_dataset(scale: str = "raw") -> ExpressionDataset:
    # Column totals are 100 and 300 per sample pair, so CPM values are easy to check by hand.
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [10.0, 30.0, 50.0, 70.0],
            "gene_B": [90.0, 70.0, 50.0, 30.0],
            "gene_C": [5.0, 5.0, 5.0, 5.0],
        }
    )
    return ExpressionDataset(table, scale=scale)


def test_counts_to_dataset_transposes_and_labels_halves():
    counts = pd.DataFrame(
        {"gene": ["gene_1", "gene_2"], "S1": [1, 2], "S2": [3, 4], "S3": [5, 6], "S4": [7, 8]}
    )
    ds = counts_to_dataset(counts)
    assert ds.scale == "raw"
    assert ds.samples == ["S1", "S2", "S3", "S4"]
    assert ds.genes == ["gene_1", "gene_2"]
    assert list(ds.table["condition"]) == ["control", "control", "treated", "treated"]
    assert ds.matrix().tolist() == [[1, 3, 5, 7], [2, 4, 6, 8]]


def test_counts_to_dataset_errors():
    with pytest.raises(ValueError):
        counts_to_dataset(pd.DataFrame({"name": ["gene_1"], "S1": [1], "S2": [2]}))
    with pytest.raises(ValueError):
        counts_to_dataset(pd.DataFrame({"gene": ["bad_1"], "S1": [1], "S2": [2]}))


def test_cpm_values_and_state():
    cpm = _norm_dataset().cpm()
    assert cpm.scale == "cpm"
    # sample C1 total = 10 + 90 + 5 = 105
    assert cpm.matrix()[0, 0] == pytest.approx(10 / 105 * 1_000_000)
    assert np.allclose(cpm.matrix().sum(axis=0), 1_000_000)
    with pytest.raises(ValueError):
        cpm.cpm()


def test_cpm_rejects_zero_total():
    table = pd.DataFrame(
        {"sample": ["C1", "T1"], "condition": ["control", "treated"], "gene_A": [0.0, 1.0]}
    )
    with pytest.raises(ValueError):
        ExpressionDataset(table).cpm()


def test_log2_values_and_state():
    ds = _norm_dataset()
    out = ds.log2(pseudocount=2.0)
    assert out.scale == "log2"
    assert out.matrix()[0].tolist() == pytest.approx(np.log2([12.0, 32.0, 52.0, 72.0]).tolist())
    assert ds.log2().matrix()[2, 0] == pytest.approx(np.log2(6.0))  # default pseudocount 1
    assert ds.cpm().log2().scale == "log2"


def test_log2_state_and_pseudocount_errors():
    ds = _norm_dataset()
    with pytest.raises(ValueError):
        ds.log2().log2()
    with pytest.raises(ValueError):
        ds.zscore().log2()
    with pytest.raises(ValueError):
        ds.log2(pseudocount=0)
    with pytest.raises(ValueError):
        ds.log2(pseudocount=-1.0)


def test_zscore_values_constant_gene_and_state():
    ds = _norm_dataset()
    out = ds.zscore()
    assert out.scale == "zscore"
    mat = out.matrix()
    # gene_A = 10,30,50,70: mean 40, population std sqrt(500)
    assert mat[0].tolist() == pytest.approx(((np.array([10, 30, 50, 70]) - 40) / np.sqrt(500)).tolist())
    assert np.allclose(mat.mean(axis=1), 0.0)
    assert mat[0].std(ddof=0) == pytest.approx(1.0)
    assert mat[2].tolist() == [0.0, 0.0, 0.0, 0.0]  # zero-variance gene
    with pytest.raises(ValueError):
        out.zscore()


def test_zscore_constant_gene_with_float_noise():
    table = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1"],
            "condition": ["control", "control", "treated"],
            "gene_A": [0.1, 0.1, 0.1],
            "gene_B": [1.0, 2.0, 3.0],
        }
    )
    assert ExpressionDataset(table).zscore().matrix()[0].tolist() == [0.0, 0.0, 0.0]


def test_transformations_do_not_modify_the_original():
    ds = _norm_dataset()
    before = ds.table
    ds.cpm()
    ds.log2()
    ds.zscore()
    ds.filter_genes(1.0, 1)
    pd.testing.assert_frame_equal(ds.table, before)
    assert ds.scale == "raw"


def test_filter_genes_keeps_order_and_raw_values():
    ds = _norm_dataset()
    # Every sample totals 105, so gene_C is 47,619 CPM everywhere while gene_A and gene_B
    # reach at least 285,714 CPM in 3+ samples. A 100,000 cut-off drops only gene_C.
    kept = ds.filter_genes(min_cpm=100_000, min_samples=2)
    assert kept.scale == "raw"
    assert kept.genes == ["gene_A", "gene_B"]
    assert kept.matrix().tolist() == [[10.0, 30.0, 50.0, 70.0], [90.0, 70.0, 50.0, 30.0]]
    assert kept.samples == ds.samples


def test_filter_genes_min_samples_counts_samples():
    ds = _norm_dataset()
    # At 500,000 CPM gene_A passes only in T2 (666,667) but gene_B passes in C1 and C2.
    assert ds.filter_genes(min_cpm=500_000, min_samples=1).genes == ["gene_A", "gene_B"]
    assert ds.filter_genes(min_cpm=500_000, min_samples=2).genes == ["gene_B"]


def test_filter_genes_errors():
    ds = _norm_dataset()
    with pytest.raises(ValueError):
        ds.filter_genes(1.0, 0)
    with pytest.raises(ValueError):
        ds.filter_genes(1.0, 5)  # more than the 4 samples
    with pytest.raises(ValueError):
        ds.filter_genes(10_000_000, 1)  # no gene can pass
    with pytest.raises(ValueError):
        ds.cpm().filter_genes(1.0, 1)  # needs raw counts