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

A large log2 fold change from only four samples per group shows that the average expression is higher in one group, but it does not prove a reliable or biologically real difference. With only four values, the group mean is unstable: one outlier or noisy sample can move the mean a lot, and a single large value can inflate the fold change. The t-statistic adds something the fold change misses: it weighs how spread the values are inside each group, so a difference is treated as stronger only when the within-group variation is small. This toolkit reports no p-value and no correction for testing many genes, so we cannot say how likely the ranking is to appear by chance, and genes with small noisy differences can still rise to the top. The next step would be to add more samples per group, check the raw values for outliers, and run a proper test with multiple-testing correction before calling any gene differentially expressed.

## 5. Two tables, two answers

The cleaned expression table has many more samples per group than the counts table, so its ranking should be trusted more. A mean built from more samples is less affected by any single noisy or outlying sample, and the t-statistic is more stable when group sizes are larger. The counts table, with only a few samples per group, gives a ranking that can swing easily if one sample changes, so its top genes should be treated as leads to check rather than confident results. When the two tables disagree, the expression table with more samples is the stronger signal, but neither should be read as a confirmed finding without further validation.
## 6. Limits of this work

One limit is the data: the counts set has only four samples per group and the data are synthetic teaching data, so results do not reflect a real biological study. A second limit is the method: the toolkit computes a fold change and a simple t-statistic but does not produce p-values or correct for testing many genes, and it does not adjust for possible batch effects. A code-related limitation is that some helper methods were still placeholders at this stage, so the full pipeline was not run end to end. A reviewer should NOT conclude that the top-ranked genes are genuinely differentially expressed or that the fold changes are statistically significant; this ranking is only an exploratory first pass.
