"""Assignment 2 - expression analysis toolkit (synthetic teaching data only).

Clean a dirty expression table, wrap it in a validated ExpressionDataset, merge metadata,
summarise groups, normalise counts with NumPy and rank genes by log2 fold change and a
Welch t-statistic (NumPy only). Nothing here is a real experiment.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE_PREFIX = "gene_"
CONDITIONS = ("control", "treated")
SCALES = ("raw", "cpm", "log2", "zscore")
SIGNED_SCALES = ("log2", "zscore")
CPM_FACTOR = 1_000_000
CLI_ARGUMENTS = 2


def gene_columns(df: pd.DataFrame) -> list[str]:
    """Names of the gene columns (they start with GENE_PREFIX), in table order."""
    return [col for col in df.columns if isinstance(col, str) and col.startswith(GENE_PREFIX)]


def clean_expression(raw: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Return (cleaned copy, log). The input is never modified.

    Rules, in this order:
1. sample ids: strip and upper-case; condition labels: strip and lower-case.
2. gene columns are converted to numbers (text such as 'NA' becomes missing).
3. a repeated sample id keeps the row with the fewest missing gene values
         (the first such row on a tie).
4. rows with a negative gene value or a condition other than control or treated are dropped.
5. remaining missing gene values are filled with that gene's median.
    Rows stay in file order. The log has the keys rows_in, rows_out, duplicates_removed,
    invalid_removed and missing_filled (all ints).
    """
    df = raw.copy()
    rows_in = len(df)
    g_cols = gene_columns(df)

    # 1. sample ids: strip and upper-case; condition labels: strip and lower-case.
    if "sample" in df.columns:
        df["sample"] = df["sample"].astype("string").str.strip().str.upper()
    if "condition" in df.columns:
        df["condition"] = df["condition"].astype("string").str.strip().str.lower()

    # 2. gene columns are converted to numbers (text such as 'NA' becomes missing).
    for col in g_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # 3. a repeated sample id keeps the row with the fewest missing gene values
    #    (the first such row on a tie).
    duplicates_removed = 0
    if g_cols and "sample" in df.columns and len(df) > 0:
        missing_counts = df[g_cols].isna().sum(axis=1)
        df = df.assign(_na_count=missing_counts)
        df_sorted = df.sort_values("_na_count", kind="mergesort")
        kept_indices = df_sorted.drop_duplicates(subset=["sample"], keep="first").index
        duplicates_removed = len(df) - len(kept_indices)
        df = df.loc[df.index.isin(kept_indices)].drop(columns=["_na_count"])

    # 4. rows with a negative gene value or a condition other than control or treated are dropped.
    invalid_mask = pd.Series(False, index=df.index)
    if "condition" in df.columns:
        invalid_mask = invalid_mask | (~df["condition"].isin(CONDITIONS))
    if g_cols:
        has_negative = (df[g_cols] < 0).any(axis=1)
        invalid_mask = invalid_mask | has_negative

    invalid_removed = int(invalid_mask.sum())
    df = df.loc[~invalid_mask].copy()

    # 5. remaining missing gene values are filled with that gene's median.
    missing_filled = 0
    for col in g_cols:
        na_before = int(df[col].isna().sum())
        if na_before > 0:
            median_val = df[col].median()
            df[col] = df[col].fillna(median_val)
            missing_filled += na_before

    df = df.reset_index(drop=True)
    log = {
        "rows_in": int(rows_in),
        "rows_out": int(len(df)),
        "duplicates_removed": int(duplicates_removed),
        "invalid_removed": int(invalid_removed),
        "missing_filled": int(missing_filled),
    }
    return df, log


class ExpressionDataset:
    """A validated samples x genes expression table. Instances are never changed after creation.

    The table has the columns sample, condition and at least one gene column. The constructor
    raises ValueError unless: both required columns exist, there is at least one sample and one
    gene column, sample ids are unique and not missing, every condition is control or treated,
    every gene column is numeric with no missing values, scale is one of SCALES, and gene values
    are not negative unless the scale is log2 or zscore. It raises TypeError if table is not a
    DataFrame. The table passed in is copied, never modified.
    """

    def __init__(
        self, table: pd.DataFrame, *, scale: str = "raw", cleaning_log: dict | None = None
    ):
        if not isinstance(table, pd.DataFrame):
            raise TypeError("table must be a pandas DataFrame")
        if scale not in SCALES:
            raise ValueError(f"Invalid scale '{scale}'; expected one of {SCALES}")

        df = table.copy()
        if "sample" not in df.columns or "condition" not in df.columns:
            raise ValueError("table must contain 'sample' and 'condition' columns")

        genes = gene_columns(df)
        if len(df) == 0 or len(genes) == 0:
            raise ValueError("table must contain at least one sample row and one gene column")

        if df["sample"].isna().any() or not df["sample"].is_unique:
            raise ValueError("'sample' column must contain non-missing, unique values")

        if not df["condition"].isin(CONDITIONS).all():
            raise ValueError(f"'condition' values must be in {CONDITIONS}")

        for g in genes:
            if not pd.api.types.is_numeric_dtype(df[g]) or df[g].isna().any():
                raise ValueError(f"Gene column '{g}' must be numeric with no missing values")

        if scale not in SIGNED_SCALES:
            if (df[genes].to_numpy() < 0).any():
                raise ValueError(f"Negative gene values are not allowed for scale '{scale}'")

        self._table = df.reset_index(drop=True)
        self._genes = genes
        self._scale = scale
        self._log = dict(cleaning_log) if cleaning_log is not None else {}

    @classmethod
    def from_raw(cls, raw: pd.DataFrame) -> "ExpressionDataset":
        """Clean a raw table with clean_expression and keep the cleaning log."""
        cleaned, log = clean_expression(raw)
        return cls(cleaned, scale="raw", cleaning_log=log)

    @property
    def table(self) -> pd.DataFrame:
        """A copy of the table, so callers cannot change the dataset by accident."""
        return self._table.copy()

    @property
    def samples(self) -> list[str]:
        return list(self._table["sample"])

    @property
    def genes(self) -> list[str]:
        return list(self._genes)

    @property
    def scale(self) -> str:
        return self._scale

    @property
    def cleaning_log(self) -> dict:
        return dict(self._log)

    def __len__(self) -> int:
        return len(self._table)

    def __repr__(self) -> str:
        return (
            f"ExpressionDataset(samples={len(self)}, genes={len(self._genes)}, "
            f"scale={self._scale!r})"
        )

    def matrix(self) -> np.ndarray:
        """Float array with one row per gene and one column per sample (a copy)."""
        return self._table[self._genes].to_numpy(dtype=float, copy=True).T

    def _rebuild(self, values: np.ndarray, scale: str) -> "ExpressionDataset":
        table = self.table
        table[self.genes] = values.T
        return ExpressionDataset(table, scale=scale, cleaning_log=self._log)

    def cpm(self) -> "ExpressionDataset":
        """Counts per million, per sample. Needs scale 'raw'; ValueError if a sample total is 0."""
        if self._scale != "raw":
            raise ValueError(f"cpm() requires scale 'raw', got '{self._scale}'")
        mat = self.matrix()
        totals = mat.sum(axis=0, keepdims=True)
        if np.any(totals == 0):
            raise ValueError("Cannot compute CPM when a sample total is 0")
        cpm_mat = (mat / totals) * CPM_FACTOR
        return self._rebuild(cpm_mat, "cpm")

    def log2(self, pseudocount: float = 1.0) -> "ExpressionDataset":
        """log2(value + pseudocount). Needs scale 'raw' or 'cpm'; pseudocount must be > 0."""
        if self._scale not in ("raw", "cpm"):
            raise ValueError(f"log2() requires scale 'raw' or 'cpm', got '{self._scale}'")
        if not pseudocount > 0:
            raise ValueError("pseudocount must be greater than 0")
        return self._rebuild(np.log2(self.matrix() + pseudocount), "log2")

    def zscore(self) -> "ExpressionDataset":
        """Standardise each gene across samples (population std, ddof=0).

        A gene with zero variance becomes all 0.0. ValueError if already scale 'zscore'.
        """
        if self._scale == "zscore":
            raise ValueError("zscore() cannot be applied to data that is already scale 'zscore'")
        mat = self.matrix()
        mean = mat.mean(axis=1, keepdims=True)
        std = mat.std(axis=1, ddof=0, keepdims=True)
        # A constant gene has no spread; test the range, not std, to avoid rounding noise.
        constant = np.ptp(mat, axis=1, keepdims=True) == 0
        safe_std = np.where(constant, 1.0, std)
        z = np.where(constant, 0.0, (mat - mean) / safe_std)
        return self._rebuild(z, "zscore")

    def filter_genes(self, min_cpm: float, min_samples: int) -> "ExpressionDataset":
        """Keep genes with CPM >= min_cpm in at least min_samples samples (raw counts needed).

        The kept genes keep their original column order and their original (raw) values.

        Raises:
            ValueError: if min_samples is below 1 or above the number of samples, or no gene passes.
        """
        if self._scale != "raw":
            raise ValueError(f"filter_genes() requires scale 'raw', got '{self._scale}'")
        if min_samples < 1 or min_samples > len(self):
            raise ValueError(f"min_samples must be between 1 and {len(self)}, got {min_samples}")
        passing = (self.cpm().matrix() >= min_cpm).sum(axis=1) >= min_samples
        if not passing.any():
            raise ValueError("No gene passes the CPM filter")
        dropped = [gene for gene, keep in zip(self._genes, passing, strict=True) if not keep]
        return ExpressionDataset(
            self.table.drop(columns=dropped), scale="raw", cleaning_log=self._log
        )

    def with_metadata(self, metadata: pd.DataFrame) -> pd.DataFrame:
        """Merge sample metadata onto the table (one row per sample on both sides).

        Extra metadata rows are ignored.

        Raises:
            ValueError: if metadata has no 'sample' column, repeats a sample id, or lacks a
                sample of the dataset.
        """
        if "sample" not in metadata.columns:
            raise ValueError("metadata must contain a 'sample' column")
        if metadata["sample"].duplicated().any():
            raise ValueError("metadata contains duplicate sample IDs")
        missing = set(self.samples) - set(metadata["sample"])
        if missing:
            raise ValueError(f"metadata is missing samples: {sorted(missing)}")
        return self.table.merge(metadata, on="sample", how="left", validate="one_to_one")

    def group_summary(
        self, by: str = "condition", metadata: pd.DataFrame | None = None
    ) -> pd.DataFrame:
        """Mean, sample standard deviation (ddof=1) and count of every gene per group.

        One row per group (sorted), first column `by`, then <gene>_mean, <gene>_std, <gene>_count.
        If `by` is not a column of the table, metadata is merged first.

        Raises:
            ValueError: if `by` cannot be found.
        """
        df = self.table
        if by not in df.columns:
            if metadata is None:
                raise ValueError(f"Column '{by}' not found and no metadata provided")
            df = self.with_metadata(metadata)
            if by not in df.columns:
                raise ValueError(f"Column '{by}' not found in metadata")

        grouped = df.groupby(by, sort=True)
        out = pd.DataFrame({by: list(grouped.groups.keys())})

        for g in self._genes:
            out[f"{g}_mean"] = grouped[g].mean().to_numpy()
            out[f"{g}_std"] = grouped[g].std(ddof=1).to_numpy()
            out[f"{g}_count"] = grouped[g].count().to_numpy()

        return out

    def rank_genes(self, top_n: int | None = None) -> pd.DataFrame:
        """Rank genes by |Welch t| (treated versus control), largest first, ties by gene name.

        Columns: rank (from 1), gene, mean_treated, mean_control, log2_fold_change, t_stat.
        t = (mean_t - mean_c) / sqrt(var_t / n_t + var_c / n_c) with var using ddof=1; t is 0.0
        when the denominator is 0. log2_fold_change is mean_t - mean_c when scale is 'log2',
        otherwise log2(mean_t / mean_c).

        Raises:
            ValueError: if scale is 'zscore', a group has fewer than 2 samples, top_n < 1,
                or a group mean is not positive when a ratio is needed.
        """
        if self._scale == "zscore":
            raise ValueError("rank_genes() does not support scale 'zscore'")
        if top_n is not None and top_n < 1:
            raise ValueError("top_n must be >= 1")

        conds = self._table["condition"].to_numpy()
        t_mask = conds == "treated"
        c_mask = conds == "control"
        n_t = int(t_mask.sum())
        n_c = int(c_mask.sum())
        if n_t < 2 or n_c < 2:
            raise ValueError("Each group ('treated' and 'control') must have at least 2 samples")

        mat = self.matrix()
        t_vals = mat[:, t_mask]
        c_vals = mat[:, c_mask]

        mean_t = t_vals.mean(axis=1)
        mean_c = c_vals.mean(axis=1)
        var_t = t_vals.var(axis=1, ddof=1)
        var_c = c_vals.var(axis=1, ddof=1)

        if self._scale == "log2":
            lfc = mean_t - mean_c
        else:
            if np.any(mean_t <= 0) or np.any(mean_c <= 0):
                raise ValueError("Group means must be positive to compute log2 fold change ratio")
            lfc = np.log2(mean_t / mean_c)

        denom = np.sqrt(var_t / n_t + var_c / n_c)
        t_stat = np.divide(
            mean_t - mean_c, denom, out=np.zeros_like(denom), where=denom != 0
        )

        rows = []
        for idx, gene in enumerate(self._genes):
            rows.append(
                {
                    "gene": gene,
                    "mean_treated": float(mean_t[idx]),
                    "mean_control": float(mean_c[idx]),
                    "log2_fold_change": float(lfc[idx]),
                    "t_stat": float(t_stat[idx]),
                    "_abs_t": abs(float(t_stat[idx])),
                }
            )

        rows.sort(key=lambda r: (-r["_abs_t"], r["gene"]))
        if top_n is not None:
            rows = rows[:top_n]

        ranked = []
        for rank_num, r in enumerate(rows, start=1):
            ranked.append(
                {
                    "rank": rank_num,
                    "gene": r["gene"],
                    "mean_treated": r["mean_treated"],
                    "mean_control": r["mean_control"],
                    "log2_fold_change": r["log2_fold_change"],
                    "t_stat": r["t_stat"],
                }
            )

        return pd.DataFrame(
            ranked,
            columns=["rank", "gene", "mean_treated", "mean_control", "log2_fold_change", "t_stat"],
        )

    def to_csv(self, path) -> Path:
        """Write the table to a CSV file (no index column); parent folders are created."""
        out_path = Path(path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        self._table.to_csv(out_path, index=False)
        return out_path


def counts_to_dataset(counts: pd.DataFrame) -> ExpressionDataset:
    """Turn a genes x samples count table (first column 'gene') into a raw ExpressionDataset.

    The first half of the sample columns are 'control', the second half 'treated'.

    Raises:
        ValueError: if the 'gene' column is missing or a gene name does not start with GENE_PREFIX.
    """
    if "gene" not in counts.columns:
        raise ValueError("counts must contain a 'gene' column")
    names = [str(name) for name in counts["gene"]]
    bad = [name for name in names if not name.startswith(GENE_PREFIX)]
    if bad:
        raise ValueError(f"gene names must start with '{GENE_PREFIX}': {bad}")
    if len(set(names)) != len(names):
        raise ValueError("gene names must be unique")

    sample_cols = [col for col in counts.columns if col != "gene"]
    half = len(sample_cols) // 2
    table = pd.DataFrame(counts[sample_cols].to_numpy(dtype=float).T, columns=names)
    table.insert(0, "condition", ["control"] * half + ["treated"] * (len(sample_cols) - half))
    table.insert(0, "sample", [str(col) for col in sample_cols])
    return ExpressionDataset(table, scale="raw")

def export_ranking(ranking: pd.DataFrame, path, decimals: int = 4) -> Path:
    """Write a ranking table to CSV: numbers rounded to `decimals`, no index, parents created."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ranking.round(decimals).to_csv(out_path, index=False)
    return out_path


def load_params(path) -> dict:
    """Read the group parameters (data/params.json) into a dict."""
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def main(argv: list[str] | None = None) -> int:
    """Command line: python src/a2_expression.py DATA_DIR OUT_DIR."""
    args = sys.argv[1:] if argv is None else argv
    if len(args) != CLI_ARGUMENTS:
        print("usage: python src/a2_expression.py data results")
        return 2
    data, out = Path(args[0]), Path(args[1])
    params = load_params(data / "params.json")

    dataset = ExpressionDataset.from_raw(pd.read_csv(data / "expression_raw.csv"))
    dataset.to_csv(out / "cleaned_expression.csv")
    metadata = pd.read_csv(data / "sample_metadata.csv")
    summary = dataset.group_summary("condition")
    summary.round(4).to_csv(out / "group_summary.csv", index=False)
    by_batch = dataset.group_summary("batch", metadata)
    by_batch.round(4).to_csv(out / "group_summary_batch.csv", index=False)
    export_ranking(dataset.rank_genes(params["top_n"]), out / "ranking_expression.csv")

    counts = counts_to_dataset(pd.read_csv(data / "counts_matrix.csv"))
    kept = counts.filter_genes(params["min_cpm"], params["min_samples"])
    logged = kept.cpm().log2(params["pseudocount"])
    export_ranking(logged.rank_genes(params["top_n"]), out / "ranking_counts.csv")
    logged.zscore().to_csv(out / "counts_zscore.csv")

    print("cleaning log:", dataset.cleaning_log)
    print(f"genes kept after the CPM filter: {len(kept.genes)} of {len(counts.genes)}")
    print(dataset)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
