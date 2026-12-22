# Changelog

## Unreleased

- Package metadata: link to the documentation.

## 0.3.0 (2026-12-22)

- TAS: `--extended_output FILE.npz` (every tied winning route per task x sample, with the route to reaction mapping and a
  fingerprint of the routes used; the winning and tied complexes per reaction x sample), `--only_flexible`, `--samples FILE`
  and `--tasks FILE`. Same pass as the scores, which do not change.
- `--citation` prints the DOI of the published paper.
- Documentation: tutorials with a worked TIDE example on the paper's AGS data (`examples/ags-dea-PI3Ki.tsv`), a page on
  the models and task lists, and the citation of the published paper.

## 0.2.0 (2026-12-21)

- Context-aware scoring: every alternative route and enzyme complex of a task is scored (`--mapping-strategy
  context-aware`), with a route database per model and a local web visualizer.
- TAS and CellFie: `--n_cpus`, `--expression_scale`, `--or_func sum` (TAS), `--expression_threshold`, `--route_ranking`,
  `--evidence_output`, and a `mteapy_params.txt` next to each run's results.
- **Behaviour change (2026-12-17):** `--complete_ties` defaults to `allow`, so `tas_complete.tsv` counts ties between
  complexes as supported. The strict flag is always written as `tas_unambiguous.tsv`. Scores are unchanged.
- Bundled model `Human-GEM-2.0.1-gpr1` (GPR fix for COX7B2 and ATP5MGL).
- Python 3.10 or newer is required; `cobra-netgraph` is declared by name.
- The local visualizer is now part of the package (`mteapy.webapp`) and starts with `mtea-web`; its dependencies are the
  `webapp` extra (`pip install "mteapy[webapp]"`). `MTEAPY_GTEX` sets the optional GTEx example file.

## 0.1.2

Random seed option for reproducibility.
