# Interpretation - Expression Analysis Toolkit

Run the pipeline on YOUR data first (python src/a2_expression.py data results) and answer from YOUR numbers.
Write in your own words. Short, precise answers (3 to 6 sentences each) are better than long ones.
This file is marked by the lecturer. Group ID: <your group id>

## 1. What the cleaning did

Copy your cleaning log here (rows_in, rows_out, duplicates_removed, invalid_removed, missing_filled).
Which ONE cleaning decision could change the results most (for example how duplicates are resolved or how gaps are filled), and why?

## 2. The cleaned expression table

From results/group_summary.csv: which gene differs most between treated and control (difference of the two group means)?
Give the two means and the difference. Then look at results/group_summary_batch.csv: do the batches look balanced? What would you check next?

## 3. The counts pipeline

Give the number of genes before and after your CPM filter (min_cpm and min_samples from your params). Why do we filter low-count genes before ranking?
List your top three genes from results/ranking_counts.csv with log2_fold_change and t_stat. Is the gene with the largest |t| also the gene with the largest fold change? Why can the two differ?

## 4. A large fold change with few samples

Your counts data have only 4 samples per group. Your top gene has a large log2 fold change.
What does that tell you, and what does it NOT tell you? Mention (a) how stable a mean of 4 values is, (b) what the t-statistic adds,
(c) why a p-value and a correction for many genes are not in this toolkit and why that matters, and (d) what you would do next.

## 5. Two tables, two answers

The cleaned expression table has many more samples per group than the counts table. How should that change how much you trust each ranking?

## 6. Limits of this work

Name at least two limits (data, method, code) and one thing a reviewer should NOT conclude from your results.
