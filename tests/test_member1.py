import numpy as np
import pandas as pd
import pytest

from a2_expression import ExpressionDataset, clean_expression, gene_columns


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
