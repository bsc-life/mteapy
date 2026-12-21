# Models and task lists

MTEApy ships **two generations** of Human-GEM data. They are different model versions on purpose, and which one a run
uses depends on the scoring mode. This matters when you compare results with the paper.

| | Classic mode (default) | Context-aware mode (`--mapping-strategy context-aware`) |
|---|---|---|
| Methods | TAS, CellFie, TIDE, TIDE-essential | TAS, CellFie, TIDE |
| Model | `data/HumanGEM.xml.gz`, older Human-GEM | `Human-GEM-2.0.1-gpr1`, Human-GEM 2.0.1 with three corrected GPRs |
| Size | 13,085 reactions, 2,897 genes, 8,499 metabolites | 12,877 reactions, 2,848 genes, 8,460 metabolites |
| Tasks | 187 tasks (`task_metadata.tsv`) | task list of your choice: `HumanGEM-Full` (257) or `CellFie` (193) |
| Alternative routes | not used | enumerated in advance and stored in `routes.db` |
| Reproduces the paper | yes (model of the paper) | no, a newer model and a different route-based score |

## What the paper used

The paper ([Benedicto *et al.*, 2025](citation.md)) analysed the AGS data with **Human-GEM 1.18**: 2,897 genes, 11,364
metabolic reactions plus 1,721 exchange fluxes (13,085 in total) and 8,499 metabolites. The classic model bundled with
MTEApy has exactly those numbers, so it is the model of the paper. The exact Human-GEM commit it was taken from is not
recorded in the repository, which is why we say "the model of the paper" and not "Human-GEM 1.18" without caveats.

## What this version of the tool uses

- **Classic mode** keeps the paper's model, so TIDE runs with the paper's options on the paper's data reproduce its
  results as closely as a newer MTEApy allows. Compared with the published TIDE scores of the PI3K-inhibitor condition,
  the scores have a Spearman correlation of 0.97 over the 187 tasks (many are identical), but they are not guaranteed to
  be identical: the library has changed since, and p-values come from random permutations.
- **Context-aware mode** uses **Human-GEM 2.0.1**, with the GPRs of three reactions (MAR06914, MAR13081, MAR06916)
  corrected so that COX7B2 and ATP5MGL are OR alternatives. Its routes are enumerated against exactly this file
  (checked by `sha256`). Because the model and the way a task is scored are different, **do not expect the same numbers
  as the paper**, and do not mix the two modes in one comparison.
- The two models differ in genes: the classic one has 2,897, the newer 2,848, and the union is 2,937. A gene table
  trimmed to one model's genes can change the other's scores; if you shrink an expression or differential-expression
  table to make it small, keep the genes of both (the example `examples/ags-dea-PI3Ki.tsv` does).

## Which should I use?

- To **reproduce the paper** or compare with it: classic mode, the paper's options (see the
  [TIDE tutorial](tutorials.md)).
- For **new analyses**, to know which route and which enzyme complex support each task, or to use the web visualizer:
  context-aware mode.

`run-mtea models list` shows the models, task lists and file checks available on your machine, and the exact provenance of
every file is in `src/mteapy/data/PROVENANCE.md` in the repository.
