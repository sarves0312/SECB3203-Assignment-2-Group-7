# Expression Analysis Toolkit (SECB3203 Assignment 2)

> Replace the text in this template. The README must let a stranger install, run and test the
> project with the exact commands below. All data are synthetic teaching data, not experimental data.

## Group

- Group ID: Group 07
- Members: <full name (matric)>, AFINA SOLEHA BATRISYIA BINTI MOHD HISAFUDIN (A24CS0034), <full name (matric)>, <full name (matric)>

## What this project does

This toolkit cleans dirty gene-expression tables by written rules (standardising sample IDs and condition labels, converting gene columns to numeric, deduplicating by fewest missing values, dropping negative or invalid rows, and imputing remaining missing values with the column median). It wraps the cleaned table in an `ExpressionDataset` class that validates data on creation and protects its internal state by copying data in and out so instances are never mutated. The pipeline merges sample metadata, summarises groups, normalises a count matrix with NumPy (`cpm`, `log2`, `zscore`), filters low-count genes, ranks genes by log2 fold change and a NumPy Welch t-statistic, and writes six CSV result files to `results/`.

## Set up

```bash
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate

pip install -r requirements.txt
```

## Run

python src/a2_expression.py data results

results:
cleaned_expression.csv: the cleaned expression table produced by clean_expression.

group_summary.csv: mean, sample standard deviation (ddof=1), and count of each gene grouped by condition.

group_summary_batch.csv: mean, sample standard deviation (ddof=1), and count of each gene grouped by batch (merged with sample_metadata.csv).

ranking_expression.csv: top-ranked genes by absolute Welch t-statistic from the cleaned expression table.

ranking_counts.csv: top-ranked genes from the count matrix after filter_genes → cpm → log2.

counts_zscore.csv: z-score normalised expression table from the filtered, CPM-normalised, log2-transformed counts.

## Test and lint

```
python -m pytest
ruff check src
```

## Our parameters

Our pseudocount, min_cpm, min_samples and top_n are in data/params.json ("min_cpm": 15000,
  "min_samples": 4,
  "pseudocount": 2.0,
  "top_n": 5).
They are read by main() and passed to the methods; they are not typed into the methods.

## Design

ExpressionDataset validates all inputs in its constructor and stores a copy of the table, while properties (table, cleaning_log) and matrix() return copies so nothing outside can mutate the object. Transformation methods (cpm, log2, zscore, filter_genes) return a new ExpressionDataset via _rebuild() and leave the original unchanged. Pandas is used for table cleaning, metadata merging, group summaries, and CSV I/O, while NumPy is used for vectorised normalisation (cpm, log2, zscore) and the Welch t-statistic ranking.

## Results and interpretation

See docs/interpretation.md for the full analysis of our results.

## Limitations

All data are synthetic teaching data and do not represent real biological or experimental results.

The count matrix only has 4 samples per group (control vs. treated), so group means and fold changes have high uncertainty.

The ranking provides no p-values and no multiple-testing correction, so large fold changes cannot be treated as statistically significant evidence.

## Who did what

| Member | Main contributions | Commits |
|---|---|---|
| AFINA | with_metadata, group_summary, export_ranking, tests/test_a2_expression.py, README.md | 3 |
| XU JIALU (X26EC0002) | rank_genes statistics, hand-checked tests, interpretation notes | 1 |
| <name> | <files or methods> | <number> |

## AI use

See AI_USE_LOG.md for the complete Level 2 prompt log and member signatures. AI was used to assist with drafting code, tests, and documentation, and all outputs were reviewed, tested with pytest, and checked with ruff before committing.
