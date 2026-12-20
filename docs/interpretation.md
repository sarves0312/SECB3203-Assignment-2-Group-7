# Interpretation - Expression Analysis Toolkit

Run the pipeline on YOUR data first (python src/a2_expression.py data results) and answer from YOUR numbers.
Write in your own words. Short, precise answers (3 to 6 sentences each) are better than long ones.
This file is marked by the lecturer. Group ID: <group 7>

## 1. What the cleaning did

Cleaning log: rows_in = 41, rows_out = 39, duplicates_removed = 1, invalid_removed = 1, missing_filled = 3.

The step I think changes the results most is filling the gaps. When a missing value is replaced by the mean of its own group, that sample is pushed to the middle of the group, so the group mean is no longer the real mean and the gap between treated and control shrinks. Here 3 of the 39 rows got a filled value. If those three are not spread evenly over the two conditions, only one side gets pulled. gene_A shows why this matters: its two means are only 0.24 apart, so a small pull is enough to change which gene looks most different. Dropping the duplicate is less risky, because that only removes one row instead of rewriting numbers that every mean is built from.

## 2. The cleaned expression table

gene_D is the one that differs most in results/group_summary.csv. Control mean is 4.8667, treated is 7.9095, so treated is 3.0428 higher. The others are small: gene_A -0.2373, gene_C -0.2048, gene_B +0.1246. Only gene_D has a real gap.

The batch file shows each batch has 13 samples, so the sizes are even. The levels are not. gene_D is 7.1538 in B1, 5.3154 in B2 and 7.0462 in B3, and gene_B is higher in B3 (8.4231) than in B1 and B2 (both 7.9308). So B2 sits below the other two for some genes. Next I would count how the conditions are spread over the batches. In the cleaned table B1 has 4 control and 9 treated, B2 has 10 control and 3 treated, and B3 has 4 control and 9 treated. Batch and condition are mixed together that way, so part of the gene_D gap could be batch and not treatment. I would compare gene_D inside each batch before I believe the 3.0428.

## 3. The counts pipeline

min_cpm is 15000 and min_samples is 4. After the filter 16 of the 20 genes were left.

Low-count genes get filtered out because CPM is counts divided by library size. A gene with a few reads gives a ratio that jumps around, and a change of two or three reads turns into a big fold change. If those genes stayed in, the top of the list would be noise, not biology.

Top three from results/ranking_counts.csv: gene_20 with log2_fold_change 1.6181 and t_stat 58.9156, gene_10 with -0.2033 and -12.3124, gene_05 with -0.3113 and -11.0426.

The largest |t| is also the largest fold change here, gene_20, but they do not have to match, and my own list already shows a split. gene_10 has a smaller fold change than gene_05 (-0.2033 against -0.3113) but a bigger |t| (12.31 against 11.04). t divides the mean difference by the spread inside each group, so a small difference that is very consistent can beat a bigger difference that is noisy. Fold change only compares the two means. t also tells you whether that comparison holds up.

## 4. A large fold change with few samples

A log2 fold change from four samples per group only says the two averages are apart. It does not say the difference is real. With four numbers the mean moves easily: one odd sample pulls it up or down, and one high value can make the fold change look big. t adds the spread inside the groups, so a difference counts for more only when the samples in a group agree with each other. There is no p-value here and no correction for testing many genes, so I cannot say how often this ranking would happen by chance. Before calling anything differentially expressed I would collect more samples, check the raw values for outliers, and run a proper test with correction.

## 5. Two tables, two answers

The expression table has far more samples per group than the counts table, so I trust its ranking more. With more samples one bad value cannot move the mean much, and t is steadier too. The counts ranking rests on a few samples, so one changed sample can reorder the list, and those top genes are leads rather than answers. Where the two tables disagree, the expression table is the one I would follow, but neither is a confirmed result yet.

## 6. Limits of this work

Two of the limits come from the data. The counts set has only four samples per group, and all of it is synthetic teaching data, so nothing here is real biology. The third comes from the method: there is a fold change and a simple t, but no p-values, no correction for many genes and no batch adjustment. The filter and the pseudocount were also picked by hand and never checked against another tool, so a bug in the code would not have shown up. A reviewer should not read the top genes as truly differentially expressed, or the fold changes as significant. This is a first pass.
