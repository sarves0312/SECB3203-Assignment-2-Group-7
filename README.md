# Expression Analysis Toolkit (SECB3203 Assignment 2)

> Replace the text in this template. The README must let a stranger install, run and test the
> project with the exact commands below. All data are synthetic teaching data, not experimental data.

## Group

- Group ID: <your group id>
- Members: <full name (matric)>, <full name (matric)>, <full name (matric)>

## What this project does

<Three or four sentences: what the toolkit cleans, what ExpressionDataset guarantees, what the pipeline writes.>

## Set up

```
python -m venv .venv
<activate command for your system>
pip install -r requirements.txt
```

## Run

<Write the exact command. The course command is: python src/a2_expression.py data results>
<List the files that appear in results/ and say what each one contains.>

## Test and lint

```
python -m pytest
ruff check src
```

## Our parameters

Our pseudocount, min_cpm, min_samples and top_n are in data/params.json (<write the values here>).
They are read by main() and passed to the methods; they are not typed into the methods.

## Design

<Two or three sentences: why ExpressionDataset never changes its data, which methods return a new object, and
which parts use NumPy and which use pandas.>

## Results and interpretation

<Link to docs/interpretation.md and give the top gene of your counts ranking in one sentence.>

## Limitations

<At least two honest limitations, for example: four samples per group, synthetic data, no p-values.>

## Who did what

| Member | Main contributions | Commits |
|---|---|---|
| XU JIALU (X26EC0002) | rank_genes statistics, hand-checked tests, interpretation notes | 1 |
| <name> | <files or methods> | <number> |

## AI use

<One sentence: see AI_USE_LOG.md. Say what AI was used for and how you checked it.>
