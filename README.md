# **MTEApy**

     __  __   ___                      __.....__                 
    |  |/  `.'   `.               .-''         '.               
    |   .-.  .-.   '      .|     /     .-''"'-.  `.             
    |  |  |  |  |  |    .' |_   /     /________\   \     __     
    |  |  |  |  |  |  .'     | |                  |  .:--.'.   
    |  |  |  |  |  | '--.  .-'  \    .-------------' / |   \ |  
    |  |  |  |  |  |    |  |     \    '-.____...---. `" __ | |  
    |__|  |__|  |__|    |  |      `.             .'   .'.''| |  
                        |  '.'      `''-...... -'    / /   | |_ 
                        |   /                        \ \._,\ '/ 
                        `'-'                          `--'  `"  

MTEApy is a Python library and command-line tool for **Metabolic Task Enrichment Analysis** (MTEA) that leverages powerful constraint-based metabolic model frameworks. It uses metabolic tasks to infer the metabolic phenotype or changes in metabolic pathway expression based on transcriptomic data.


## **Installation**

To install MTEApy, you can install it using `pip`:

```sh
pip install mteapy
```

Or you can download this repository and install it locally, again using `pip`.
The bundled Human-GEM route database (`routes.db`, 33 MB) is stored with
[Git LFS](https://git-lfs.com), so install `git-lfs` (e.g. `sudo apt install git-lfs`) *before* cloning:

```sh
git lfs install
git clone https://github.com/bsc-life/mteapy/
pip install -e "mteapy/[webapp]"     # drop [webapp] if you only need the CLI/library
run-mtea models list                 # Human-GEM-2.0.1-gpr1 should be listed without "[unusable]"
```

If the model is listed as unusable with "is a Git LFS pointer", the clone was made without
`git-lfs`: install it and run `git lfs pull` inside the repository.

The `cobra-netgraph` dependency is declared by name (`cobra-netgraph>=0.1.0`). Until it is released on PyPI,
install it first from its repository over SSH (`pip install -r requirements.txt` does it). The local visualizer is started with
`mtea-web` (after `pip install "mteapy[webapp]"`; see `src/mteapy/webapp/README.md`).

## **Overview**

MTEApy is comprised of two main constraint-based metabolic modelling frameworks, TIDE and CellFie, implemented in Python (the original source codes are published in Matlab at their respective repositories). Each framework runs using different types of input files.

| Framework | Original Code | Description |
| --------- | ------------- | ----------- |
| **CellFie** [[1](#references)] | [LewisLabUCSD/CellFie](https://github.com/LewisLabUCSD/CellFie) | Utilises a normalized expression matrix (e.g., TPMs) to compute a gene activity score using user-defined thresholds, and then projects it into metabolic reactions. Using the participating reactions for each metabolic task, a metabolic score is computed which indicates the metabolic activity of the metabolic tasks across samples. |
| **TIDE** [[2](#references)] | [csbl/iCardio](https://github.com/csbl/iCardio) | Utilises a differential expression result and its log-FC values to project them into metabolic reactions. Using the participating reactions for each metabolic task, a metabolic score is computed which indicates the change in metabolic activity for one control-sample. A p-value is assigned to each score after performing a permutation test. |
| **TIDE-essential** | [bsc-life/mteapy](https://github.com/bsc-life/mteapy) | Utilises a differential expression result, its log-FC and essential genes to metabolic tasks to compute a metabolic score which indicates the change in metabolic activity for one control-sample. A p-value is assigned to each score after performing a permutation test. | 
| **TAS** (Task Activity Score) | [bsc-life/mteapy](https://github.com/bsc-life/mteapy) | Projects expression straight through each task's GPR (no percentile-threshold gene-activity transform, no permutation test) and aggregates its reaction scores by a user-chosen function (min/median/mean) -- the plain, untransformed quantity CellFie's/TIDE's own activity scores are themselves built from, useful on its own when the threshold transform is the thing being second-guessed. |

MTEApy is designed to be used both as a command-line tool and as a Python module in a Jupyter Notebook or Python script.

### Command-line

If used as a command-line tool, run the command `run-mtea` and specify the desired framework. By default, the metabolic model used by the command is the Human-GEM [[3](#references)] and, therefore, the metabolic tasks are also compatible with Human-GEM.

```sh
run-mtea [-h] [-v] [-c] [-t] [-s] {TIDE-essential,TIDE,CellFie,TAS}
```
For more details on the input parameters, run the `-h` or `--help` after any of the commands.

**Compute on the command line, explore in the web visualizer.** With `--mapping-strategy context-aware`, TAS, CellFie
and TIDE accept `--bundle results.json` (or `results.json.gz`, gzip-compressed): a self-contained results file with the
scores, the method and its parameters, the model and routes they were scored on, and the scoring signal. Open it with
**Load results** in the web visualizer (`mtea-web`, see `src/mteapy/webapp/README.md`) to browse the tasks and their route networks without
recomputing; it is only accepted against the same model file and routes. The usual TSV outputs are still written.

```sh
run-mtea analyze TAS expr.tsv -o out --mapping-strategy context-aware --task-list HumanGEM-Full --bundle out/tas.json.gz
```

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

- `--extended_output FILE.npz`: from the same pass (scores and `--evidence_output` unchanged), **every route tied at the
  top** of each task x sample cell, and **the winning complexes** of each reaction x sample. Ties are the norm (about 68%
  of cells have several tied routes), so one chosen route is not enough to compare route usage. Arrays, ragged ones as
  offsets plus one flat array (the cell `(row, sample)` is number `row * n_samples + sample`, its values
  `flat[offsets[k]:offsets[k + 1]]`): `tied_offsets` / `tied_route_ids` (all tied route ids); the route to reaction
  mapping of the database used, `route_task`, `route_id`, `route_rxn_offsets`, `route_rxn_index` into `route_reactions`,
  with `routes_sha256` as its fingerprint (also `routes_fingerprint` of the database in `params`); `cx_reactions`, their
  candidate complexes (`cx_complex_offsets`, `cx_complex_genes`, genes joined by `;`), `cx_evidence` (int8, codes in
  `cx_evidence_codes`: no_gpr 0, no_data 1, no_evidence 2, supported 3, ambiguous 4) and `cx_win_offsets` /
  `cx_win_index` (indices of the winning complexes: one if supported, several if they tie, none otherwise). Context-aware
  mapping only. Load with `numpy.load(path, allow_pickle=False)`.
- `--only_flexible`: with `--extended_output`, record complexes only for the reactions with two or more candidate
  complexes in the routes of the scored tasks (the others cannot change winner). The route ties and the route mapping
  are always complete.
- `--samples FILE` and `--tasks FILE`: score only the sample ids (column names of the expression file) or task ids
  listed, one per line (blank lines and lines starting with `#` are ignored; text after a tab is ignored). Each
  remaining cell has the score of a run with everything. Unknown ids are an error.

Each run writes `mteapy_params.txt` next to its results with the options it used.

TIDE-essential is legacy: route enumeration and the context-aware scoring supersede it, so it is kept in the CLI but
it is not in the visualizer and not part of the results file.

### Python module

If used as a Python module, import the `mteapy` module or directly import the desired wrapper functions to compute a framework.

```python
from mteapy.tide import compute_TIDE, compute_TIDEe
from mteapy.cellfie import compute_CellFie
```

Additionaly, you can import some helper functions from the `mteapy.utils` module, including the `mask_lfc_values` function, which can be used to mask non-significant log-FC values to 0 for the TIDE frameworks (this feature can be selected directly from the command-line by using the flag `--maks_lfc_values`).

```python
from mteapy.utils import mask_lfc_values
```

### **Documentation**

Visit [bsc-life.github.io/mteapy](https://bsc-life.github.io/mteapy/) to check the package documentation and tutorials.


## **Citation**

Benedicto, X.; Flobak, Å.; Ponce-de-Leon, M.; Valencia, A. **Constraint based modeling of drug induced metabolic changes in a cancer cell line**. _npj Systems Biology and Applications_ 2025, 11, 111. https://doi.org/10.1038/s41540-025-00586-y


## **Contact**

- Xavier Benedicto Molina ([xavier.benedicto@bsc.es](mailto:xavier.benedicto@bsc.es))
- Miguel Ponce-de-León ([miguel.ponce@bsc.es](mailto:miguel.ponce@bsc.es))

## **References**

1. Richelle, A.; Kellman, B.P.; Wenzel, A.T.; Chiang, A.W.; Reagan, T.; Gutierrez, J.M.; Joshi, C.; Li, S.; Liu, J.K.; Masson, H.; _et al._ Model-based assessment of mammalian cell metabolic functionalities using omics data. _Cell Reports Methods_ **2021**, 1, 100040. https://doi.org/10.1016/j.crmeth.2021.100040.
2. Dougherty, B.V.; Rawls, K.D.; Kolling, G.L.; Vinnakota, K.C.; Wallqvist, A.; Papin, J.A. Identifying functional metabolic shifts in heart failure with the integration of omics data and a heart-specific, genome-scale model. _Cell Reports_ **2021**, 34, 108836. https://doi.org/10.1016/j.celrep.2021.108836.
3. Robinson, J.L.; Kocabaş, P.; Wang, H.; Cholley, P.E.; Cook, D.; Nilsson, A.; Anton, M.; Ferreira, R.; Domenzain, I.; Billa, V.; _et al_. An atlas of human metabolism. _Science Signaling_ **2020**, 13, eaaz1482. https://doi.org/10.1126/scisignal.aaz1482.


