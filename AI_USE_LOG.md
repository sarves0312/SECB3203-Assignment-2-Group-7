# AI USE LOG

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: Assignment 2
- Student name: SARVESWARI A/P VASUTHEVAN, AFINA SOLEHA BATRISYIA BINTI MOHD HISAFUDIN
- Matric no: A24CS0185, A24CS0034
- Group ID: 7
- AI level: 2
- Tools cited: Google (2026). Gemini. Retrieved 18 December 2026 from https://gemini.google.com, 

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [/] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: 2026-12-18
- Tool: Google (2026). Gemini. Retrieved 18 December 2026 from https://gemini.google.com
- Purpose: hint
- Prompt: guide me through this assignment for member1's part
- Output: Guided through the assignment requirements step by step, explaining the expected behavior, edge cases, and how to check each part. Used for guidance and learning rather than direct code generation.
- Verified by: Read the assignment specification and docstrings, ran pytest, and checked with ruff.
- My change: Followed the walkthrough to structure my own work, checked edge cases and test outcomes myself, and refined the final implementation and tests to fit the requirements.
- Used in: src/a2_expression.py and tests/test_member1.py (walkthrough and step-by-step guidance)


## Entry 2

- Date: 2026-12-19
- Tool: Google (2026). Gemini. Retrieved 19 December 2026 from https://gemini.google.com
- Purpose: code drafting, debugging, and documentation
- Prompt: guide me step by step what should i do for member 2's tasks (with_metadata, group_summary, export_ranking, tests, README.md, GROUP_CONTRACT.md)
- Output: Provided Git setup steps, draft implementations for with_metadata, group_summary, and export_ranking, unit test drafts, and template text for README.md.
- Verified by: Checked all code against the assignment specifications and docstrings, fixed typos/syntax issues (missing imports, `exists()` typo, unclosed Markdown code block), ran `python -m pytest tests/test_a2_expression.py`, and checked style with `ruff check src`.
- My change: Integrated the code into `src/a2_expression.py`, created `tests/test_a2_expression.py` with my own imports and fixes, and filled in my details, parameters from `data/params.json`, and documentation in `README.md` and `GROUP_CONTRACT.md`.
- Used in: src/a2_expression.py, tests/test_a2_expression.py, README.md, GROUP_CONTRACT.md


## Entry 3

- Date: 2026-12-19
- Tool: Doubao (2026). Retrieved 19 December 2026 from https://www.doubao.com
- Purpose: guidance on the assignment, tests, and git steps
- Prompt: help me understand what my part of the assignment is, what the test should check, how to run it in VS Code, and what commit and push mean and how to do them.
- Output: Explained my tasks in simple terms, suggested which test cases to try, told me how to run the tests, and walked through the git add, commit, and push steps.
- Verified by: I ran the tests myself, worked out the expected numbers by hand on a small example, and checked the test file before committing.
- My change: Wrote my own test file tests/test_a2_expression.py using the suggested cases, and kept the numbers I calculated myself.
- Used in: tests/test_a2_expression.py

<!-- Copy the whole 'Entry' block for each extra interaction: ## Entry 2, ## Entry 3 ... -->

- Course: SECB3203
- Assessment: Assignment 2
- Student name: MOHAMAD FARHAN BIN MOHAMAD HARIRI
- Matric no: A24CS0114
- Group ID: 7
- AI level: 2
- Tools cited: Google (2026). Gemini. Retrieved 18 December 2026 from https://gemini.google.com

Here are the updated entries with all dates changed to **19 December 2026** (`2026-12-19`):

## Entry 1

* Date: 2026-12-19
* Tool: Anthropic (2026). Claude Sonnet 5.5. Retrieved 19 December 2026 from [https://claude.ai](https://claude.ai)
* Purpose: guidance
* Prompt: Shared the group task list and my assignment files, asking for guidance on what edge cases and requirements Member 3 still needed to cover.
* Output: A breakdown of the docstring requirements, hints on handling validation, scale rules, zero-variance genes, and filter errors, and feedback on potential mistakes to watch out for in `src/a2_expression.py`.
* Verified by: Checked the hints against each method's docstring, ran `python -m pytest` (32 passed) and `python -m ruff check src` [confirm: All checks passed].
* My change: Wrote and edited `counts_to_dataset`, `log2`, `zscore`, and `filter_genes` in `src/a2_expression.py` myself using the guidance, tested each function, and committed each method separately.
* Used in: src/a2_expression.py (counts_to_dataset, log2, zscore, filter_genes)

## Entry 2

* Date: 2026-12-19
* Tool: Anthropic (2026). Claude Sonnet 5.5. Retrieved 19 December 2026 from [https://claude.ai](https://claude.ai)
* Purpose: hint
* Prompt: Same conversation as Entry 1; asked for guidance on what edge cases and scenarios should be covered in the Member 3 unit tests (normalisation values, state rules, immutability, filter errors).
* Output: Suggestions for 12 test scenarios covering `counts_to_dataset`, `cpm`, `log2`, `zscore`, and `filter_genes`, plus tips on designing small tables whose expected values can be verified by hand.
* Verified by: Ran `python -m pytest` and confirmed all tests pass; [confirm: checked at least one expected value by hand, e.g. the gene_A z-scores or the CPM of sample C1].
* My change: Wrote the pytest functions myself at the bottom of `tests/test_a2_expression.py`, added the `numpy` and `counts_to_dataset` imports, and verified the expected outputs.
* Used in: tests/test_a2_expression.py (Member 3 section)

## Entry 3

* Date: 2026-12-19
* Tool: Anthropic (2026). Claude Sonnet 5.5. Retrieved 19 December 2026 from [https://claude.ai](https://claude.ai)
* Purpose: error checking
* Prompt: Asked for step-by-step guidance with file locations, splitting the work into several Git commits, activating the virtual environment, and troubleshooting the pytest import errors and the "ruff not recognized" error.
* Output: Step-by-step troubleshooting advice for file placement, making separate Git commits, running pytest and ruff from inside the project folder, and resolving the VS Code import squiggle.
* Verified by: Followed the steps in my own terminal and confirmed pytest and ruff ran correctly.
* My change: Ran all commands myself, set up the `.venv`, fixed the environment issues, and made the Git commits under my own name.
* Used in: Project setup and Git workflow (no code copied from this entry)

## Group signatures

- Signed: SARVESWARI A/P VASUTHEVAN, A24CS0185, 2026-12-18
- Signed: AFINA SOLEHA BATRISYIA BINTI MOHD HISAFUDIN, A24CS0034, 2026-12-19
- Signed: MOHAMAD FARHAN BIN MOHAMAD HARIRI, A24CS0114, 2026-12-19
- Signed: XU JIALU, X26EC0002, 2026-12-19
