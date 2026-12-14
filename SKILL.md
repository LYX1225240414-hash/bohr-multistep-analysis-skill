---
name: multistep-scientific-analysis
description: Run a whole multi-step analysis on a research table and return reproducible artifacts. Use when a case ships raw tabular data plus a question (group differences, associations, descriptive summaries) and expects a cleaned table, statistics, figures and a report whose numbers can be recomputed. Standard library only, no imputation, no randomness, no network.
---

# Multi-step scientific analysis

One command takes a case bundle from raw table to auditable result: field
profiling, cleaning with flags, descriptives, assumption-gated group tests with
effect sizes and multiplicity control, correlations, SVG figures, and a report
whose every number is re-read from the written files and reconciled.

## When to use, when not

Use it when the case gives tabular data plus a question about group differences,
associations, or how the data should be summarised and reported.

Not for: study design, power analysis, causal inference, text mining, image
data, or database administration. Those are out of scope; running this pipeline
there only consumes the budget.

## Runtime contract

| Item | Value |
|---|---|
| Skill install path | `/skills/weekly-skill` |
| Case payload | `/input/case.json` (the file the harness provides) |
| Work directory | `/app/work` |
| Required final artifact | `/app/output/result.json` |
| Other artifacts | same directory as `result.json` |
| Budget | 64 model requests, 900 s wall clock, 16384 tokens per response |
| Dependencies | Python 3.8+, standard library only |
| Determinism | no clock, no random seed, no network; two runs are byte-identical |

## Invocation

```bash
python3 /skills/weekly-skill/scripts/multistep_pipeline.py \
    --input /input/case.json --out /app/output
```

Optional flags: `--group <column>` forces the grouping factor; `--table <name>`
analyses one table only when the payload carries several.

Exit codes: `0` artifacts written (`status` may still be `partial`), `2` no or
unreadable `case.json`, `3` no table with at least one row was detected. In all
three cases `result.json` exists.

## Input contract

The payload is read as a whole; nothing is assumed about key names.

| Source | How it is found |
|---|---|
| Record lists | any list of objects whose key path does not sit under `rules`, `qc`, `check`, `dict`, `schema`, `field`, `contract`, `instruction`, `workorder`, `policy`, `glossary`, `rubric` |
| Inline CSV text | a string value of at least two lines whose delimiter is constant: comma, tab, semicolon or pipe |
| CSV files | a string ending in `.csv`/`.tsv` that resolves relative to the case file |
| SQLite | a string ending in `.db`/`.sqlite`/`.sqlite3`; every non-system table becomes a frame |

Field dictionary: a dict whose values are dicts carrying `unit`/`type`/
`description`/`range`/`allowed`, or whose key is named `data_dictionary`,
`dictionary`, `fields`, `schema`, `columns`, `codebook`, `variables`. It is used
for provenance only — no unit conversion is applied, so every statistic stays in
the unit of the source cell.

`output_contract`: a dict named `output_contract`, `contract`, `output_schema`,
`required_fields` or `outputs`. Its keys become the keys of `outputs` in
`result.json`; values are copied verbatim into `contract_fields`. When it is
absent, the fallback names `cleaned_table`, `statistics`, `figures`, `report`,
`status` are used and `contract_source` is `fallback`.

`case_id` is copied verbatim from `case_id`, `caseId`, `caseID`, `id` or `case`;
if none exists, the file stem of the payload is used.

## Output contract

Every file is written with `\n` newlines and UTF-8, in this order:

| Order | File | Content |
|---|---|---|
| 1 | `result.json` | provisional record, `status=partial`, so a later crash still leaves a readable result |
| 2 | `cleaned_<table>.csv` | one row per input row: `__row_id`, every original column verbatim, `__duplicate_of`, `__flags` |
| 3 | `stats.json` | every number the report quotes, plus the values used to compute it |
| 4 | `fig_<table>_groups.svg` | one panel per numeric column: points, quartile box, median, whiskers |
| 5 | `fig_<table>_corr.svg` | strongest numeric pair, least squares line, r and n printed |
| 6 | `report.md` | readable report, numbers injected then re-read |
| 7 | `result.json` | final record, `status` from the reconciliation |
| 8 | `run_log.json` | step log, input fingerprint, versions |

### result.json fields

| Field | Type | Meaning |
|---|---|---|
| `case_id` | string | identifier of the case, verbatim from the payload |
| `status` | `ok` \| `partial` \| `failed` | `ok` only when the report reconciliation passed |
| `table` | string | table analysed |
| `contract_source` | `declared` \| `fallback` | whether `output_contract` existed |
| `contract_fields` | object of string | contract key → its declared description, verbatim |
| `outputs` | object | contract key → artifact path(s); arrays when a key maps to several figures |
| `artifacts` | object | `cleaned`, `stats`, `figures` (array), `report`, `log` |
| `summary.rows` | integer | rows in the cleaned table, duplicates included |
| `summary.columns` | integer | columns in the source table |
| `summary.numeric_columns` | integer | columns classified numeric |
| `summary.group_column` | string or null | column used as grouping factor |
| `summary.groups` | integer | usable levels of that column |
| `summary.tests` | integer | group tests run |
| `summary.significant_after_holm` | integer | tests with adjusted p ≤ 0.05 |
| `summary.correlations` | integer | numeric pairs tested |
| `summary.figures` | integer | SVG files written |
| `summary.imputed_cells` | integer | always 0; the pipeline never imputes |
| `summary.dropped_rows` | integer | always 0; no row is deleted |
| `key_results` | array | one record per test: `value`, `group`, `test`, `p`, `p_holm`, `n` (level → count), `levels`, `effect` (`name`, `value`, optional `ci_low`/`ci_high`) |
| `sources` | array | `file`, `sha256_16` of the payload, `case_id` |
| `uncertainty` | array of string | every reason the result is conditional |
| `reconciliation` | object | `checked` (numbers re-read), `ok` (boolean), `mismatches` (array of string) |
| `change_log` | array | `version`, `note` |
| `reproduce` | string | the command that regenerates the artifacts |

`p`, `p_holm` are probabilities in [0, 1]. Means, medians, quartiles and
intervals carry the unit of the source column, unchanged. `effect.value` is
Hedges g for two-group tests, eta squared for ANOVA, epsilon squared for
Kruskal-Wallis.

### stats.json fields

`table`, `rows`, `n_columns`, `columns` (name, kind, `n_present`, `n_missing`,
`n_unparseable`, `n_sentinel`, `n_outlier`, `n_distinct`), `duplicate_rows`,
`descriptives` (per numeric column: `n`, `mean`, `sd`, `median`, `q1`, `q3`,
`iqr`, `min`, `max`, `skew`, `kurtosis`), `group_column`, `group_levels`,
`group_descriptives` (`"<value> by <group>"` → level → `n`, `mean`, `sd`,
`median`), `tests` (the full record of each test: `welch`, `mann_whitney`,
`anova`, `kruskal_wallis`, `hedges_g`, `min_n`, `max_abs_skew`, `reason`),
`pairwise`, `correlations`, `policy` (`imputation`, `row_deletion`,
`duplicates`, `test_choice`, `multiplicity`, `confidence`, `alpha`,
`p_report_floor`).

### cleaned table fields

`__row_id` 1-based source position; every original column verbatim, never
rewritten; `__duplicate_of` holds the `__row_id` of the first identical row or
is empty; `__flags` is a `;`-joined list of `<column>:missing`,
`<column>:sentinel`, `<column>:unparseable`, `duplicate_of_<id>`.

## Decision rules

| Situation | Rule applied |
|---|---|
| Missing cell | flagged `missing`, excluded from statistics, never imputed; the row stays |
| Sentinel (`-999`, `-9999`, `-99999`, `-999999`, `-1111`, `-8888`) | flagged `sentinel`, excluded from statistics, never replaced |
| Unparsable cell | flagged `unparseable`, excluded, the raw text stays in the table |
| Number formats accepted | plain, `1.234,5`, `(12.3)` as negative, `3×10^4`, `2.9e4`, leading `+`, trailing spaces |
| Duplicate row | first occurrence kept, the rest linked through `__duplicate_of`, excluded from statistics so no observation is counted twice |
| Column is numeric | at least three fifths of its cells parse as numbers and it has more than one distinct value |
| Outliers | flagged only for numeric columns with at least 8 usable values and 6 distinct values, robust z = \|v − median\| / (1.4826 × MAD) > 3.5; flagging never removes a value |
| Grouping column | categorical with 2–12 levels, at least 2 usable values per level; name hints (`group`, `arm`, `cohort`, `treatment`, `class`, `label`, `category`, `condition`, `species`, `type`, `level`, `site`, `batch`, `grade`, `material`, `method`, `variant`) win, then fewer levels |
| Test, two levels | Welch t when both groups have ≥ 8 values and every \|skew\| ≤ 1; otherwise Mann-Whitney U is primary. Both are always reported |
| Test, three or more levels | one-way ANOVA under the same screen, otherwise Kruskal-Wallis; both reported |
| Pairwise follow-up | only when the primary multi-level adjusted p ≤ 0.05; Mann-Whitney with Holm |
| Multiplicity | Holm within each family (group tests, then pairwise, then correlations) |
| Confidence interval | 95 %, t based, analytic (no resampling, so no random seed) |
| Correlation | Pearson and Spearman for pairs with ≥ 5 complete rows; association only, no causal claim |
| Report number | rendered from `stats.json` through one formatter, then re-read from the written file and matched back; any mismatch sets `status=partial` |
| p value below 1e-4 | printed as `< 0.0001`; the floor is declared in `policy.p_report_floor` |

## Failure handling

| Failure | Behaviour |
|---|---|
| No `case.json` | `result.json` with `status=failed`, `error`, `searched`; exit 2 |
| Unreadable JSON | `result.json` with `status=failed` and the parser message; exit 2 |
| No table, or table with zero rows | `result.json` with `status=partial`, `error`, `tables_detected`, `dict_candidates`; exit 3 |
| Figure raises | logged in `run_log.json`, that figure is skipped, the rest still written |
| Report reconciliation fails | `status=partial`, `reconciliation.mismatches` lists the offending tokens |
| No numeric column | report stops at the quality inventory, figure states it in one line, `status` stays `ok` |
| No eligible grouping column | no test is run, `uncertainty` says so |

`status=failed` is only used when no analysis was possible. A partial result
always names what is missing in `uncertainty`.

## Resources

Package layout (all paths relative to the skill root):

| Path | Purpose |
|---|---|
| `SKILL.md` | this contract |
| `SUBMISSION.md` | task choice, design and measured effect, three sections |
| `GITHUB_URL.txt` | line 1: public repository; line 2: entry file |
| `scripts/multistep_pipeline.py` | the whole chain, Python 3.8+, standard library only, version 1.0.0 |
| `example/case_mini.json` | 19-row curing experiment, 3 groups, one missing cell, one duplicate |
| `example/case_dirty.json` | comma decimals, parentheses, scientific notation, a sentinel, a missing key, CJK headers |
| `example/case_single.json` | one row, no grouping factor |
| `example/case_empty.json` | zero rows, used to check the partial path |
| `example/case_inline.json` | table delivered as inline CSV text |
| `example/case_nogroup.json` | two numeric columns, no grouping factor |

Installation: none. No package is installed, no data file is downloaded, no
environment variable is read. Version 1.0.0 of the script is the only version;
it is authored for this submission and carries no third-party code.

## Minimal example

Input `example/case_mini.json` (abridged):

```json
{"case_id": "case-mini-001",
 "measurements": [{"specimen": "S01", "cure": "air", "age_d": 7, "strength_mpa": 28.4},
                  {"specimen": "S13", "cure": "air", "age_d": 14, "strength_mpa": ""}],
 "output_contract": {"cleaned_table": "csv", "statistics": "json",
                     "figures": "svg", "report": "md", "status": "ok | partial"}}
```

```bash
python3 scripts/multistep_pipeline.py --input example/case_mini.json --out out
```

Illustrative output (this run, not a benchmark score):

```
rows=19 cols=4 tests=2 corr=1 figures=2 reconcile=ok status=ok
```

```json
{"case_id": "case-mini-001", "status": "ok",
 "outputs": {"cleaned_table": "cleaned_measurements.csv",
             "statistics": "stats.json",
             "figures": ["fig_measurements_groups.svg", "fig_measurements_corr.svg"],
             "report": "report.md", "status": "ok"},
 "summary": {"rows": 19, "columns": 4, "group_column": "cure", "groups": 3,
             "tests": 2, "imputed_cells": 0, "dropped_rows": 0},
 "reconciliation": {"checked": 96, "ok": true, "mismatches": []}}
```

## Limits

- Independent observations are assumed. Paired or repeated-measures designs
  need the pairing handled by the caller; the tests here are conservative then.
- Normality is screened with skewness and group size, not with a formal test,
  so a mildly non-normal large sample may still take the parametric branch.
- One table is analysed per run; extra tables are logged, not analysed.
- Units are never converted, so columns in different units are not comparable
  through the correlation block.
- No causal claim, no multiple-imputation, no survival or mixed models.
