# Scoring options

Context-aware TAS and CellFie options. Every default leaves the results as they were, except where a behaviour change is dated.

**Many samples.** `--n_cpus N` (TAS and CellFie, context-aware) spreads the samples over `N` processes; every sample is
scored on its own, so the results do not depend on `N`.

**TAS and CellFie scoring options** (context-aware; every default leaves the results as they were):

- `--expression_scale {linear,log2p1,log10p1}`: score log2(1 + x) or log10(1 + x) of the expression instead of x. The
  input table stays linear (TPM); 0 stays 0. With AND = min and OR = max a monotone scale changes no winning complex or
  route, only the values and the units of any threshold; it matters for mean/median aggregation, sum ORs and CellFie's
  percentiles (taken directly on the scaled values; do not combine it with `--log_transformed`).
- `--or_func sum` (TAS): alternative complexes of a reaction add up instead of the best one winning. The addition is
  always in linear units. Which complex "wins" (and so SUPPORTED versus AMBIGUOUS) is still decided by the largest
  complex, so ties become rare only because the sum itself rarely ties between routes.
- `--expression_threshold X`: a reaction counts as expressed when its score is at or above `X` (units of the scored
  table). It changes no score by itself.
- `--route_ranking SCHEME`: how a task's winning route is chosen. `maxmin` (default) is the best weakest link and keeps
  every tied route; `coverage` takes the route with the highest fraction of its reactions at or above the threshold;
  `lexi:A,B[,C]` orders lexicographically by `maxmin`, `coverage`, `core` (reactions every route of the task shares) or
  `short` (fewest reactions); `knee` is **experimental** (knee of the Pareto front of weakest link and coverage; it
  depends on each sample's own routes, so samples become less comparable; it falls back to `maxmin` when the front has
  fewer than 3 points, which is the usual case with `min` aggregation). Everything but `maxmin` can pick a route that
  is not the best scoring, so the task score is that route's. Ties are broken by the most reactions at or above the
  threshold, then the smallest route id. `coverage`, `knee` and `core` need `--expression_threshold`.
- `--complete_ties {allow,strict}` (default `allow`): **behaviour change of 2026-12-17** (before, the only definition was
  `strict`). With `allow`, `tas_complete.tsv` counts a reaction whose alternative complexes tie as supported (its score
  is well defined; only which complex earned it is not; alternative complexes that share the limiting subunit tie
  structurally). A reaction with no evidence still makes the task incomplete, and a reaction with no data does not count
  against it (use `n_nodata` from the `.npz` to require none). `tas_unambiguous.tsv`, written on every TAS run, always
  has the strict flag, so the tie information never depends on this option. Scores do not change.
- `--evidence_output FILE.npz`: from the same pass, per task x sample integer counts in one compressed file: for the
  chosen winning route (`win_*`) and for the task's core (`core_*`), `n_gpr`, `n_above`, `n_below`, `n_zero`,
  `n_nodata`; plus `chosen_route`, `cov_max` and `cov_route` (the best coverage over all routes), `n_tied_routes`,
  `n_ambiguous`, `complete_strict`, `complete_ties` and `knee_fallback`. Load it with `numpy.load`.

Each run writes `mteapy_params.txt` next to its results with the options it used.
