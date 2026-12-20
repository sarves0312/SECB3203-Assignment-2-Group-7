import numpy as np
import pandas as pd
import pytest

from a2_expression import (
    ExpressionDataset,
    clean_expression,
    counts_to_dataset,
    export_ranking,
    gene_columns,
)

# ---- Member 1: Cleaning & ExpressionDataset contract tests ----------------


def _base_table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_a": [10.0, 20.0, 30.0, 40.0],
            "gene_b": [5.0, 15.0, 25.0, 35.0],
            "extra_col": ["x", "y", "z", "w"],
        }
    )


def test_gene_columns_order_and_prefix():
    df = pd.DataFrame(
        {
            "sample": ["s1"],
            "gene_2": [1],
            "other": [2],
            "gene_1": [3],
            123: [4],
        }
    )
    assert gene_columns(df) == ["gene_2", "gene_1"]


def test_clean_expression_rules_log_and_input_unmodified():
    raw = pd.DataFrame(
        {
            "sample": [" s1 ", "S1", " s2 ", " s3 ", " s4 "],
            "condition": [" CONTROL ", "Control", " Treated ", "invalid", "treated"],
            "gene_a": ["10", "NA", "20", "30", "-5"],
            "gene_b": ["NA", "NA", "bad", "40", "50"],
        }
    )
    raw_snapshot = raw.copy(deep=True)

    cleaned, log = clean_expression(raw)

    # Input DataFrame is never modified
    pd.testing.assert_frame_equal(raw, raw_snapshot)

    assert log == {
        "rows_in": 5,
        "rows_out": 2,
        "duplicates_removed": 1,
        "invalid_removed": 2,
        "missing_filled": 2,
    }
    assert list(cleaned["sample"]) == ["S1", "S2"]
    assert list(cleaned["condition"]) == ["control", "treated"]
    assert list(cleaned["gene_a"]) == [10.0, 20.0]


def test_clean_expression_median_fill_and_tie_breaking():
    raw = pd.DataFrame(
        {
            "sample": ["s1", "s1", "s2", "s3"],
            "condition": ["control", "control", "treated", "control"],
            "gene_1": ["10", "100", "20", "NA"],
            "gene_2": ["NA", "999", "10", "30"],
        }
    )
    raw_snapshot = raw.copy(deep=True)

    cleaned, log = clean_expression(raw)
    pd.testing.assert_frame_equal(raw, raw_snapshot)

    # Row 1 (0 missing) beats row 0 (1 missing) for S1
    assert list(cleaned["sample"]) == ["S1", "S2", "S3"]
    assert cleaned.loc[cleaned["sample"] == "S3", "gene_1"].iloc[0] == 60.0
    assert cleaned.loc[cleaned["sample"] == "S1", "gene_2"].iloc[0] == 999.0
    assert log["duplicates_removed"] == 1
    assert log["missing_filled"] == 1


def test_expression_dataset_valid_properties_and_copies():
    tbl = _base_table()
    tbl_snapshot = tbl.copy(deep=True)
    log = {
        "rows_in": 4,
        "rows_out": 4,
        "duplicates_removed": 0,
        "invalid_removed": 0,
        "missing_filled": 0,
    }

    ds = ExpressionDataset(tbl, scale="raw", cleaning_log=log)
    pd.testing.assert_frame_equal(tbl, tbl_snapshot)

    assert len(ds) == 4
    assert ds.samples == ["S1", "S2", "S3", "S4"]
    assert ds.genes == ["gene_a", "gene_b"]
    assert ds.scale == "raw"
    assert ds.cleaning_log == log
    assert "ExpressionDataset(samples=4, genes=2, scale='raw')" in repr(ds)

    # Returned copies do not mutate internal state
    returned_tbl = ds.table
    returned_tbl.loc[0, "gene_a"] = 999999.0
    assert ds.table.loc[0, "gene_a"] == 10.0

    mat = ds.matrix()
    assert mat.shape == (2, 4)
    assert mat.dtype == float
    np.testing.assert_allclose(mat[0], [10.0, 20.0, 30.0, 40.0])
    np.testing.assert_allclose(mat[1], [5.0, 15.0, 25.0, 35.0])
    mat[0, 0] = -123.0
    assert ds.matrix()[0, 0] == 10.0


def test_expression_dataset_from_raw():
    raw = pd.DataFrame(
        {
            "sample": [" a1 ", " a2 "],
            "condition": [" CONTROL ", " TREATED "],
            "gene_x": ["1", "2"],
        }
    )
    raw_snapshot = raw.copy(deep=True)
    ds = ExpressionDataset.from_raw(raw)
    pd.testing.assert_frame_equal(raw, raw_snapshot)
    assert ds.samples == ["A1", "A2"]
    assert ds.genes == ["gene_x"]
    assert ds.scale == "raw"
    assert ds.cleaning_log["rows_out"] == 2


def test_expression_dataset_invalid_inputs():
    with pytest.raises(TypeError):
        ExpressionDataset("not a dataframe")  # type: ignore[arg-type]

    valid = _base_table()

    # Invalid scale
    with pytest.raises(ValueError):
        ExpressionDataset(valid, scale="invalid_scale")

    # Missing required columns
    with pytest.raises(ValueError):
        ExpressionDataset(valid.drop(columns=["condition"]))

    # Empty table or no gene columns
    with pytest.raises(ValueError):
        ExpressionDataset(valid.iloc[0:0])
    with pytest.raises(ValueError):
        ExpressionDataset(valid.drop(columns=["gene_a", "gene_b"]))

    # Duplicate or missing sample IDs
    dup_samples = valid.copy()
    dup_samples.loc[1, "sample"] = "S1"
    with pytest.raises(ValueError):
        ExpressionDataset(dup_samples)

    na_samples = valid.copy()
    na_samples.loc[0, "sample"] = np.nan
    with pytest.raises(ValueError):
        ExpressionDataset(na_samples)

    # Invalid condition
    bad_cond = valid.copy()
    bad_cond.loc[0, "condition"] = "baseline"
    with pytest.raises(ValueError):
        ExpressionDataset(bad_cond)

    # Non-numeric or NaN gene values
    nan_gene = valid.copy()
    nan_gene.loc[0, "gene_a"] = np.nan
    with pytest.raises(ValueError):
        ExpressionDataset(nan_gene)

    # Negative values disallowed for 'raw', allowed for 'log2' and 'zscore'
    neg_gene = valid.copy()
    neg_gene.loc[0, "gene_a"] = -1.0
    with pytest.raises(ValueError):
        ExpressionDataset(neg_gene, scale="raw")

    ds_log2 = ExpressionDataset(neg_gene, scale="log2")
    assert ds_log2.scale == "log2"


# ---- Metadata, summaries, export, and ranking tests -----------------------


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


# ---- Member 3: NumPy normalisation tests ----------------------------------


def _norm_dataset(scale: str = "raw") -> ExpressionDataset:
    # Column totals are 105 across C1/C2/T1/T2 in this fixture.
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
    assert mat[0].tolist() == pytest.approx(
        ((np.array([10, 30, 50, 70]) - 40) / np.sqrt(500)).tolist()
    )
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
    kept = ds.filter_genes(min_cpm=100_000, min_samples=2)
    assert kept.scale == "raw"
    assert kept.genes == ["gene_A", "gene_B"]
    assert kept.matrix().tolist() == [[10.0, 30.0, 50.0, 70.0], [90.0, 70.0, 50.0, 30.0]]
    assert kept.samples == ds.samples


def test_filter_genes_min_samples_counts_samples():
    ds = _norm_dataset()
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
