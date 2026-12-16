# Provenance of bundled data

mteapy ships two independent generations of Human-GEM data, for its two
independent scoring methods. They are deliberately different model
versions -- see `run-mtea tasks enumerate-routes`'s docstring for why
the newer generation doesn't try to reproduce the older one's numbers.

## TIDE / CellFie generation (older)

`HumanGEM.xml.gz`, `HumanGEM_genes.tsv`, `HumanGEM_essential_genes_matrix.tsv`,
`task_structure_matrix.tsv`, `task_metadata.tsv`.

- sha256(`HumanGEM.xml.gz`) = `9120ded91ff2830593d5a2f160aa313a321fa8378252a6ee6a99ab6fd86ee08d`
- Exact originating Human-GEM commit/tag is not recorded anywhere in this
  repo's history; these files predate the provenance-tracking convention
  below. Known only from mteapy's own docstrings: ~13085 reactions, the
  model version the original TIDE/CellFie reproduction and the AGS-TIDE
  paper (github.com/bsc-life/ags-paper) were validated against.

## Context-aware scoring generation (newer)

`models/HumanGEM/HumanGEM_v201_gpr1.xml`, `models/HumanGEM/routes.db` (the whole folder is described by its `manifest.json`).

- sha256(`models/HumanGEM/HumanGEM_v201_gpr1.xml`) = `73e8221e43b173df9b488c70b25e0721a29409e497fdaf487170a3debdfc09be`
  (12877 reactions, 2848 genes -- this exact hash is also recorded in
  `models/HumanGEM/routes.db`'s own `models` table, so the database's routes are
  independently verifiable as having been computed against this file and
  no other).
- Origin: Human-GEM's `model/Human-GEM.xml` at the **`v2.0.1` tag** (verified: the earlier file of this project,
  sha256 `6ce49b62...c66fa5e`, was byte-identical to it) with a **GPR-only change** to three reactions (MAR06914,
  MAR13081, MAR06916: COX7B2 and ATP5MGL as OR alternatives), made on branch `gpr-curation-2.0.1` of
  `bsc-life/Human-GEM` (commit `04886e2f`; reasons, GTEx evidence and references in that repo's `model/MODEL_CHANGES.md`). Reactions,
  metabolites, stoichiometry, bounds and genes are identical to v2.0.1, so the enumerated routes were not recomputed:
  the stored database only had its `models.sha256` and `version` (now `2.0.1-gpr1`) updated, and the routes
  fingerprints of both task lists are unchanged. The sibling `Human-GEM/` checkout used for task-list curation is
  *not* the source of this model (its `main` is past v2.0.1 and `upstream/main` is v2.1.1, a different reaction set).
- `models/HumanGEM/routes.db` is a schema-v2 task + route database
  (`mteapy.taskdb`): its `task_lists` table records, per list (e.g.
  `HumanGEM-Full`, `CellFie`), the exact task-list file path, its sha256,
  and (when available) the origin repo URL and git commit it was read
  from -- populated automatically by `run-mtea tasks import`. The task
  definitions themselves are stored in the database.

## Going forward

Any future regeneration of the bundled model/routes DB should record, at
minimum, the exporting script's own `git rev-parse HEAD` (of whichever
repo the source model came from) at export time -- exactly what
`run-mtea tasks import`'s `_git_provenance()` helper does
automatically for the task-list file already. Retrofit the model export
step the same way if it's ever automated.
