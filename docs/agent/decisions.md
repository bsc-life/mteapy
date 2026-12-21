# Decisions and why

Newest first. Each entry is here because the reasoning isn't obvious
from the diff alone -- if you're about to "simplify" or "fix" one of
these, read the entry first.

## Extended output: all tied routes and winning complexes, one pass (2026-12-21)

Asked by the `metabolic-variability` study (wishlist item 1): with `--complete_ties allow` 68% of task x sample cells have
several tied routes (median ~8-10), so a single `chosen_route` cannot compare route usage between tissues. `--extended_output
FILE.npz` (TAS, context-aware) writes, from the same pass as the scores, (1) every tied winning route id per cell (ragged:
offsets + flat int32, cell = `task_index * n_samples + sample_index`) with the route to reaction mapping and a sha256 of the
routes (`routes_fingerprint`, also the database's own fingerprint in `params`), and (2) per reaction x sample an evidence code
and the winning/tied complexes as indices into the reaction's candidate complexes (listed in the file). `--only_flexible`
restricts (2) to reactions with two or more candidate complexes; `--samples` / `--tasks` restrict the run to listed ids.
Why in the scoring pass: `_score_sample_block` already holds each sample's reaction assessments (`reaction_cache`), so
recording costs no second computation and scores cannot differ (checked: TSVs and `--evidence_output` byte-identical, and
the `.npz` equals a direct `assess_reaction` / `score_tasks_report` recomputation on real GTEx samples). Not done: the
runner-up margin (item 1.3), CellFie. Flexible-reaction counts, reconciled with the study (2026-12-21): they count only the tasks with two or more routes (218 on
HumanGEM-Full, 145 on CellFie; same task counts here) and get 962 / 627 reactions with two or more candidate complexes;
`--only_flexible` counts the reactions of every scored task (1057 / 707), because a one-route task can still show which
complex wins. Restricted to the tasks with two or more routes we get 963 / 628, one more than theirs in each list (not
traced; possibly one reaction treated differently). To get their set, pass `--tasks` with the multi-route task ids.

## Route evidence counts, route ranking, OR as a sum and the expression scale: all opt-in (2026-12-17)

Asked by the `metabolic-variability` study (its `wishlist.md`, items 7, 8, 9) after finding `tas_complete` unusable as an
activity call. Every default is unchanged; a regression run on 40 real GTEx samples gives byte-identical TSVs with the
options off (before the default flip above: `tas_complete.tsv` now differs), and identical scores with threshold,
`--complete_ties` and `--evidence_output` on.

- **`--complete_ties` is a switch, not a redefinition.** The request said "redefine `is_complete`" and also "defaults and
  scores must not change"; both cannot hold. `is_complete` stays strict; `is_complete_with_ties` (AMBIGUOUS counts as
  supported) is what `--complete_ties allow` writes to `tas_complete.tsv`, and the `.npz` carries both.
  **Update, same day:** after reviewing 200 real samples (strict 71.7%, with ties 85.2%; dNTP tasks 13-17 from 0% to
  98%) the study asked to flip the default, since the branch is unmerged and ties are structural. Now `allow` is the
  default (CLI and library), `tas_complete.tsv` is the tie-allowing flag, and the strict flag is always written as
  `tas_unambiguous.tsv` (`score_tasks_report` returns it as `unambiguous`; `compute_TAS(return_unambiguous=True)`).
  Scores are unchanged; only `tas_complete.tsv` differs from before, and a new file appears. NO_DATA keeps
  *not* counting against completeness, as in the strict definition (the request listed it as counting; use `n_nodata`
  from the `.npz` to require none). Route ties keep the old rule: every tied route must be complete.
- **Scale is applied to the data, not inside the scoring**, so AND/OR/aggregation/thresholds all live in the scaled
  units. `or_func="sum"` is the one place that needs the scale: it takes complex scores back to linear, adds, and
  puts the result back. Which complex wins (SUPPORTED vs AMBIGUOUS) is decided on the complexes' own scores, not on the
  sum. CellFie with a log scale computes percentiles directly on the scaled values (as `log_transformed=True`), which
  cannot be combined with it. A log scale refuses negative values. CellFie's OR stays max (its gene activity levels are
  not expression, so "sum in linear units" has no clear meaning); TIDE (signed) has neither option.
- **Only the exact scheme `maxmin` keeps all tied routes as winners.** Every other scheme, even `lexi:maxmin`, breaks
  ties deterministically (most reactions at or above the threshold, then smallest route id) and reports the tie size in
  `n_tied_routes`. `chosen_route` is the route counts are reported for under any scheme (for the default scheme with
  tied routes, the same tie-break).
- **Coverage** = reactions at or above the threshold over reactions with a gene association *and data* (NO_GPR left
  out, NO_DATA neither for nor against; 0 when none is evaluable). Counts without a threshold treat every positive
  score as above.
- **`knee` is experimental and rarely applies.** Front = routes no other route beats on (score, coverage); axes
  rescaled to 0..1 (score as log(1 + score)); knee = farthest above the line between the front's ends; fallback to
  `maxmin` when the front has under 3 distinct points. With `min` aggregation any route whose reactions are all above
  the threshold has coverage 1 and dominates every route with a lower score, so fronts are short: on 40 GTEx samples
  with the CellFie list, threshold 1 TPM, it fell back in 100% of task-sample cells. (Ties between routes at the top
  score, by contrast, are 68% of cells under the default ranking.)
- Evidence arrays are int16 counts, int32 route ids, float32 coverage, uint8 flags: ~25 arrays x tasks x samples, so a
  full GTEx v10 run on `HumanGEM-Full` is a few hundred MB in memory before compression. Designed so item 1 of the
  wishlist (winning route and complex per sample) can add arrays without changing the format.

## Bundled model is Human-GEM 2.0.1 with three corrected GPRs, key `Human-GEM-2.0.1-gpr1` (2026-12-16)

`MAR06914`, `MAR13081` (complex IV) and `MAR06916` (ATP synthase) AND-ed a tissue-restricted paralog (`COX7B2`: >1 TPM
in 1/68 GTEx v10 tissues; `ATP5MGL`: max 0.24 TPM) with the ubiquitous subunit it substitutes for (`COX7B`,
`ATP5MG`), so oxidative phosphorylation, which almost every task route contains, scored as off in nearly every tissue.
They are now `(COX7B or COX7B2)` and `(ATP5MG or ATP5MGL)`. Done as a **model fix, not a scoring option**: the change
lives in the fork (`bsc-life/Human-GEM`, branch `gpr-curation-2.0.1`, from the `v2.0.1` tag, with
`model/MODEL_CHANGES.md`, which lists every change to the model by kind with the reasons, GTEx evidence and references), and the bundled SBML is that branch's
`Human-GEM.xml` (the earlier file was byte-identical to the v2.0.1 tag's). Why not the fork's `main`: it is past
v2.0.1 and `upstream/main` is v2.1.1 with a different reaction set (12748 vs 12877), which would invalidate the routes.

GPRs do not enter the routes or their fingerprint (they hash reaction sets), so `routes.db` was **not recomputed**:
only `models.sha256` and `models.version` were updated (`2.0.1-gpr1`), the manifest points at
`HumanGEM_v201_gpr1.xml` with the new sha256, and both task lists' routes fingerprints were checked unchanged.
The model key changed (`Human-GEM-2.0.1` -> `Human-GEM-2.0.1-gpr1`), so results files saved before are refused
(model hash) and `--model Human-GEM-2.0.1` in scripts/notebooks must be updated; outputs must be regenerated.
Effect (TAS, GTEx v10 tissue medians): zero cells 89.0% -> 30.8% on `HumanGEM-Full` and 25.3% -> 7.1% on `CellFie`.
Open: the ATP synthase c subunits `ATP5MC1/2/3` (and pseudogene `ATP5F1EP2`) are still ANDed in `MAR06916`;
literature references and an upstream issue are still to do; the `.mat`/`.xlsx` in the fork still have the old GPRs.
If Human-GEM 2.1.1 is ever adopted, routes must be re-enumerated and this fix re-checked against it.

## One results file for the CLI and the web app (2026-11-04)

`mteapy.results` holds what both front ends do -- `score_run` (score a task list with TAS/CellFie/TIDE, context-aware)
and the `mteapy-results` bundle (`build_bundle`, `write_bundle`/`read_bundle`; JSON, gzip when the name ends in `.gz`).
The webapp's `Save results` and `run-mtea analyze {TAS,CellFie,TIDE} --bundle FILE` write the same file (the CLI adds a
`source.command`), and the visualizer loads either. JSON, not XML: the browser reads it natively and it is already the
format; the file holds the scoring *signal*, never a per-task network, so networks/evidence are rebuilt by the
installed code and a file cannot disagree with the rules that read it. Parquet was not added: a browser needs a JS
reader library for it (an extra dependency, and the web page has to work offline), and gzip JSON is small enough.
`--bundle` requires `--mapping-strategy context-aware`. TIDE-essential is legacy (superseded by route enumeration plus
context-aware scoring): kept in the CLI, not in the results file or the GUI.

## Missing genes: one rule for every method, `exclude` by default (2026-10-27)

"Missing" means a gene the data has no value for (no row, or NaN) -- not a gene
measured at 0. Every method takes `missing_genes` (`exclude` default | `zero`):
`exclude` is classic CellFie's rule: a complex with an unknown subunit is
unknown, OR ignores unknown alternatives, and a reaction with no known complex
is left out of the task aggregate (new evidence class `NO_DATA`, like `NO_GPR`:
not counted against completeness). `zero` is the old context-aware/TIDE
behaviour (absent gene = 0; classic CellFie gets GAL 0 for absent GPR genes).
It applies to the observed score and to every permutation (shuffling keeps
absent genes absent), to TIDE-essential (unknown essential genes are skipped),
and to the network view (unknown genes/complexes are `null`, drawn dashed).
Why default `exclude`: absence from the data is not evidence of inactivity, and
it is what the original CellFie does. Front ends report coverage with
`inputcheck.check_gene_coverage`: any missing gene is a warning, 10% or more of
the genes the routes need is an `ALERT:` (shown large in the GUI, boxed in the
CLI), 50% or more says most of the model cannot be scored. The webapp keeps a
NaN fold change missing (was: 0) unless `zero` is chosen. Impact on GTEx
medians (TAS, min; few genes are absent there): Full all-zero tasks 11 -> 1,
CellFie list 4 -> 0.

## Reactions without a GPR are left out of a route's aggregate (2026-10-27)

`score_task` used to give a no-GPR reaction (transporter, spontaneous) a score
of 0.0 and aggregate it with the rest, so one such reaction pinned every
"min" at 0 and dragged every "mean". 221 of 236 Human-GEM-Full tasks had one
in every route and scored 0 in every GTEx tissue under TAS. They are now
excluded from the aggregate (still reported, `NO_GPR`, and still not counted
against completeness); a route of only such reactions scores 0. Classic
CellFie already did this (its docstring); the *context-aware* CellFie path did
not, because it goes through `score_task`, so this change affects it, TAS and
context-aware TIDE alike. Classic TIDE (`calculate_TIDE_scores` and its
permutations) was changed the same way afterwards, so no method counts a
no-GPR reaction as a 0 any more (TIDE-essential has no reactions). Measured impact on GTEx medians (min): Full all-zero
tasks 221 -> 11, zero cells 94% -> 89%; CellFie list 93 -> 4 tasks, 52% -> 27%.
What remains in Full is mostly two oxidative-phosphorylation reactions
(MAR06914 complex IV, MAR06916 ATP synthase) whose GPRs AND in tissue-restricted
paralogs (COX7B2, ATP5MGL) -- a Human-GEM GPR issue, not changed here: dropping
them as well takes Full to 33% zero cells / 64% complete. Earlier outputs of
TAS/CellFie-context-aware (e.g. in metabolic-variability) predate this and
need regenerating.

## Model folders + manifest registry; method specs; GUI runs

Nothing model-specific is hard-coded any more. A model is a folder with a
`manifest.json` (name, version, model/database files with sha256, task lists,
annotation tables, gene-id type, license) -- `mteapy.registry` finds,
validates and integrity-checks them (modified model file, database built
against a different model, a task list whose hash differs from the one the
database was imported from). A model that fails is *listed* with its
`problems`, not hidden, so the CLI (`models list`) and GUI can say why. This
is for Recon2.2/Recon3D later (the user keeps their own copies precisely to
avoid the CellFie GPL question) -- adding a model should be a folder, not a
code change. Manifest paths must be relative and stay inside the folder.
The remote `index.json` / `models fetch` and forked-repo model sources were
discussed and deliberately deferred; the bundled model stays in the wheel.
The `routes.db` is now at `data/models/HumanGEM/routes.db` (LFS pattern in
`.gitattributes` updated; the old `routes_human2.db` is removed). The
classic/TIDE path's files (`HumanGEM.xml.gz`, `task_structure_matrix.tsv`,
essential genes, `task_metadata.tsv`) stay in `data/` for now. The user
suggested deriving "classic" from each task's first (pFBA) route instead of
the matrix; measured on the CellFie list, route 0 equals the matrix row for
only 102/185 tasks (median similarity 1.0, mean 0.78), so it is a good
definition but would not reproduce legacy classic results -- to be done with
an explicit `route_rank` column (0 = reference), since "first route" is only
implicit (lowest route_id) today.

Scoring methods are described once, declaratively (`mteapy.methods`:
`Param`/`Method`), and both front ends render from it: the CLI builds its
argparse options from the spec (a test pins the CLI to it) and the GUI builds
its parameter form from `GET /api/methods`. The GUI "Run" scores every task
against *every* sample in a worker thread (a matrix, not one sample at a
time), with progress/cancel; results are in memory only so far. TIDE is not in
the registry (it needs a differential-expression table and permutations).
Decided but not built yet: saved results embed the model-relevant expression
subset (~2.8k genes) so a result is viewable and reproducible on its own.

## Schema v2: self-contained task + route database, integer keys

The legacy database stored routes keyed by `(source, task_id, model_id)`
strings and kept task definitions only in external task files, so a
database could not be read (or trusted) without the exact files it was
built from, and "source" vs "task_list" was two overlapping notions. v2
(`mteapy.taskdb`): one DB per model; model reactions/metabolites stored
once and referenced by integer key (route rows are two integers + a flux,
and the importer verifies every task against the model); a named
`task_lists` row per list; every task's full definition in the DB;
`route_reactions.flux NOT NULL`. 102 MB -> ~30 MB with identical content
(all 17,616 migrated routes' reaction sets and fluxes verified equal to the
legacy ones; TAS scores through the CLI match the old code exactly).
The user's reasoning: users should get one file that carries tasks, routes
and fluxes, with the model verified by hash rather than embedded (46 MB of
XML buys nothing). Task lists are **immutable** once imported -- changing a
task means a new list name -- which makes the old resume-time
definition-hash guard unnecessary (routes can't outlive their definition).
`taskdb.connect` refuses legacy databases; `cmds/migrate_db.py` converts
them. Not yet done: the `HumanGEM/` model-folder layout + manifest/registry
(config instead of hardcoded names), and the remote model/DB fetch.

The legacy `tasks.definition_hash` was NULL for most tasks (registered
before the column existed), so migration derives the expected hash from the
task file the legacy DB recorded (sha256 verified) rather than treating
NULL as "changed" -- the first attempt did the latter and dropped ~16k
routes by mistake.

**Future idea (user):** the enumerator should always save the flux, not
just the reaction support. `mteapy.enumeration` already returns
`RouteResult.fluxes` and the v2 recorder requires them; what still emits
supports only is the older MN5 greasy pipeline (`csmemo`'s
`run_one_task.py`), whose output `cmds/import_routes.py` has to re-solve.
Porting that job to mteapy's enumerator removes the re-solve.

## 24 "Full" degradation tasks had all-zero lower bounds: corrected

Task 31/32 (fructose/galactose) and 77-97, 99 (amino-acid degradation)
in `metabolicTasks_Full.txt` had every IN/OUT lower bound 0, so "do
nothing" was a feasible zero-reaction solution and no expression data
could ever make them score above zero (the "always-zero tasks" case in
`debugging.md`). The CellFie versions of the same tasks force the
substrate (`1 1`). Testing on the full model: forcing the substrate alone
is infeasible (O2 UB was 1, one alanine needs several), substrate `1 1` +
O2 UB 1000 works for 23/25, and also swapping the odd `urate[e]` output
for `urea[e]` makes 24/25 feasible (arginine needs it; I judged the urate
a template typo from the CellFie versions -- an inference, not
documented). Applied in the Human-GEM checkout's task file (uncommitted
edit at the time of writing; tasks' COMMENTS record the change). **Task
246 (PAP degradation)** stays infeasible when forced -- its outputs don't
balance for PAPS -- so it is flagged `INVALID:` in its COMMENTS (becomes
`valid = 0` on import) pending curation. Their routes were re-enumerated
on MN5 (greasy, `gp_debug`, CPLEX) and 23 imported (task 31 timed out with no
routes; 12 of the 23 have duplicate supports in the raw output, so fewer
distinct routes than the cap -- see `current-state.md`); the legacy empty
routes for those 24 tasks were not migrated.

## TAS (Task Activity Score) added as a third scoring method

`mteapy.context_scoring.score_tasks_matrix` already did raw
expression-through-GPR projection with configurable aggregation
(min/median/mean) -- it just wasn't exposed as a first-class, CLI-facing
method the way CellFie/TIDE are. It was promoted to one (`compute_TAS`,
`run-mtea analyze TAS`) specifically to answer a methodological question
that came up in the GTEx analysis: when a task scores as inactive under
CellFie, is that because the expression signal is genuinely low, or
because CellFie's own percentile-threshold transform is responsible?
TAS has no threshold step at all, so re-scoring with it directly tests
that. (It genuinely resolved one such case in downstream use -- a set of
amino-acid-degradation tasks that turned out to be always-zero for a
reason unrelated to either method: a task-definition bounds issue in
the task list being scored, not a scoring artifact in either method.)

Named after `TaskActivityReport` (the dataclass `score_task` already
returned) rather than inventing new vocabulary -- considered "RTS" (Raw
Task Score) and "TGES" (Task Gene Expression Score) first; TAS won
because it's literally the CLI-facing name for data that already existed
under that name internally.

## `task_sources.task_list` grouping added; `cellfie_consensus` retired

*(Superseded by schema v2 above -- `task_lists` replaces `task_sources`; kept for the history.)*

Found via a double-counting bug: `full`, `cellfie_consensus`, and
`cellfie_consensus_gurobi` all coexisted as sources in the routes
database, and callers' own `load_multiroute_tasks`-style helpers
summed across all of them with no source filter -- 220(full) +
145(cellfie_consensus) + 145(cellfie_consensus_gurobi) = 510+
"multi-route tasks", double-counting the same CellFie list twice under
two different solvers and blending incompatible task_id namespaces from
`full` and `cellfie` together.

Fix was two-part: (1) add `task_list` as an explicit grouping column on
`task_sources` so a caller can select "the cellfie task list" by name
without knowing which specific `source` backs it right now, with
`get_sources_for_task_list` deliberately raising rather than silently
picking one if more than one source is ever registered under the same
`task_list` -- ambiguity there means the database's classification needs
fixing, not a silent pick. (2) The user's explicit call on the duplicate
CellFie variants: "we don't want duplicate cellfie sub families, either
consolidate them or keep gurobi ones" -- kept Gurobi, retired the other
via `reset_source` (which deletes routes/route_reactions/
enumeration_runs for that source+model but leaves `tasks`/`models`
alone, in case anything else still references the task rows).

## `register_task_source`'s optional fields use COALESCE, not overwrite

Self-inflicted bug, caught in the same session it was introduced: while
backfilling `task_list` for existing sources, a call to
`register_task_source` without recomputing `origin_repo`/`origin_ref`
(implicit `None`) wiped those fields, because the original SQL used
unconditional `excluded.origin_repo` on conflict instead of
`COALESCE(excluded.origin_repo, task_sources.origin_repo)`. Fixed for
both those fields and the new `task_list` field from the start. **Any
new optional column added to `task_sources` (or similar upsert-pattern
tables) needs the same COALESCE treatment**, or a caller that
legitimately doesn't have a value for it will erase a previously-good one.

## 18 long-stalled `full` tasks got a pFBA-only route, not a deeper fix

These 18 tasks (amino-acid/nucleotide uptake, membrane lipid de novo
synthesis, a few others) hit a hard enumeration timeout at ~9000s with
zero routes recorded. Confirmed via an independent MN5 run (a dedicated
2-hour-per-task retry pass, run separately from this session) that more
time alone doesn't fix it -- this is a genuine combinatorial bottleneck
in the full alternate-route search for these specific tasks, not a
stale-code artifact (an earlier hypothesis -- a known performance fix in
`set_min_total_flux_objective` -- was checked and ruled out: the single
reference-route LP alone solves in under a second for these tasks, the
blow-up is specifically in the cardinality-cut recursion).

Decision: give each one just its single pFBA reference route (the same
solve TIDE/CellFie-style scoring would use regardless), recorded with
`truncated=True` so `is_exhaustive` stays `False` -- a future `--mode
resume` can still search harder. This is explicitly a partial result,
not a claim that no alternates exist. Raised "full" task coverage from
220/257 to 238/257 tasks with >=1 route.

## CellFie's two bugs: fixed after the user set the certainty bar

Two divergences from the original MATLAB CellFie were found by reading
`CellFie.m`/`selectGeneFromGPR_all.m`/`findUsedGenesLevels_all.m`
directly:

1. **Percentile-threshold space**: original MATLAB computes
   `10^prctile(log10(x), p)` (log-space then exponentiate); this
   codebase computed `np.quantile(x, p)` directly (linear space). Fixed
   with a `log_transformed` flag (default `False`, matching MATLAB's
   assumption that input is raw/linear expression) rather than silently
   reinterpreting existing callers' data -- the user's own instruction:
   "for the fix I think the safe [option] would be to have a flag
   indicating whether that expression data is already log-transformed."
2. **Missing-gene propagation**: original MATLAB uses an explicit `-1`
   "no data" sentinel that propagates through AND(min)/OR(max)
   naturally, and excludes a task's all-missing reactions from its score
   average entirely. This codebase defaulted missing genes to `0.0` and
   zero-filled missing reactions into task averages. Fixed to propagate
   `None`/`NaN` instead. The user asked for 100% certainty before this
   one specifically (it's the riskier fix, changing more call sites) --
   confirmed by re-reading the MATLAB source precisely before touching
   `map_gpr_w_names`/`calculate_RAL`/`calculate_CellFie_scores`.

## Git LFS adopted for `routes_human2.db`; full history rewrite, with consent

The database grew large enough (tens of MB, climbing) to need LFS.
`git lfs migrate import --everything` rewrites **every** commit
reachable from **every** ref it finds `.gitattributes` relevant to from
the root commit forward, not just the commits that touch the tracked
file -- this silently rewrote all of `main`'s history (57 commits), not
just the 9 commits on the feature branch being worked on at the time.
Caught before pushing; the user was given the full consequence (new
hashes for everything, tags becoming historically detached, anyone with
an existing clone needing to re-clone) and explicitly chose to proceed
anyway ("I manage this repo and I'm leader and currently only active
developer"). Local tags got silently remapped by the same migration and
had to be force-reset to match the untouched remote tags afterward.

## CellFie model/task import from the original repo: deferred, not decided

The original goal (let a user pick which model "flavor" -- Human-GEM vs.
CellFie's own bundled model -- to run analysis against, importing
CellFie's model/tasks the same way Human-GEM's are handled) stalled on a
real licensing question: CellFie's original repo is GPLv3; mteapy is
MIT. Converting `.mat` -> SBML/`.txt` does not escape GPL copyleft --
copyleft attaches to the derivative content, not the file syntax. The
user asked to pause and think about this rather than proceed ("let me
think about this and let's move back to the scientific part"). **This is
still open**, not abandoned -- don't restart the import work without
first resolving the licensing question with the user.

## Repeated supports mark a run truncated; saved results are bound to the model and routes

Two decisions from the review of the 24-task import. (1) The 12 tasks whose MN5
output repeated supports keep only their distinct routes and are **not**
recomputed for now: a repeating enumerator most likely means solver numerical
noise left a cut unapplied, which is a property of the solve, not of the task.
Instead the *store* path is guarded: `taskdb.record_enumeration_result` warns
and records `truncated=True, hit_cap=False` for any batch with repeated
supports, so the enumerator's own `degenerate_duplicate` stop and imported
output are treated alike and a resume revisits those tasks. (2) Saved GUI
results (`mteapy-results` v1 JSON) embed the scoring signal restricted to the
genes the task list's routes reach, and are accepted on load only against the
same model sha256 and the same `task_list_routes_fingerprint`. CellFie results
embed the gene activity levels, not the expression, because CellFie thresholds
depend on the whole dataset; they load as scores (and networks) only.

## TIDE in the GUI: one comparison per run, input checked before it runs

TIDE's input is a differential-expression table, so it reuses the dataset upload
(every numeric column is offered) and two `column` parameters pick the log-FC and
optional p-value columns; one run scores one comparison (what the CLI does). A
log-FC column with no negative values is *warned about, not blocked* (the user
may know better, e.g. a one-sided contrast), through `mteapy.inputcheck` --
shared by the GUI's `/api/runs/check` and the CLI, so both say the same thing --
while data that cannot be scored at all (missing column, constant column,
p-values outside [0, 1], no model gene) is an error that disables Run. Expression
methods get the mirror check (negative values look like fold changes) except TAS
with `or_func=absmax`, the signed-signal setting. Scores keep their sign and the
network uses a second hue for negative ones; the table's p-value `0` is shown as
`< 1/permutations`. Results saved from a TIDE run embed the *masked* fold-change
column and load as scores only (like CellFie), since the p-value column used to
mask is not part of the file.
