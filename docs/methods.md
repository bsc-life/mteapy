# Methods

| Framework | Original code | Description |
| --- | --- | --- |
| **CellFie** | [LewisLabUCSD/CellFie](https://github.com/LewisLabUCSD/CellFie) | Normalised expression (e.g. TPM) to a gene activity score with user-defined thresholds, projected onto reactions; a metabolic score per task and sample. |
| **TIDE** | [csbl/iCardio](https://github.com/csbl/iCardio) | Differential expression (log-FC) projected onto reactions; a score per task for one control-sample pair, with a permutation p-value. |
| **TIDE-essential** | this package | TIDE with essential genes; legacy, kept in the CLI only. |
| **TAS** (Task Activity Score) | this package | Expression projected straight through each task's GPR (AND = min, OR = max or sum), with no percentile-threshold transform and no permutation test; reactions aggregated by min, median or mean. |

## Mapping strategies

- `classic`: each task has one fixed set of reactions.
- `context-aware`: every enumerated alternative route of a task is scored, reactions are resolved at the level of enzyme
  complexes, and the best-supported route wins for each sample.

## Evidence classes (context-aware)

Each reaction of a route is classified as `NO_GPR`, `NO_EVIDENCE` (every candidate complex scores 0), `AMBIGUOUS`
(alternative complexes tie for the top score, usually because they share the limiting subunit), `NO_DATA` (the genes are
missing from the expression table) or `SUPPORTED`. A task is *complete* when none of its winning route's reactions has
no evidence; see {doc}`scoring-options` for how ties and missing data are treated.
