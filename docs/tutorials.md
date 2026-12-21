# Tutorials

Step-by-step recipes. Every command here was run with MTEApy 0.2.0 on a laptop. Times are for one sample and the bundled
Human-GEM, so expect the same order of magnitude, not the same number.

## 0. Before you start

```sh
python -m venv mtea-env && source mtea-env/bin/activate
pip install "mteapy[webapp]"
run-mtea models list
```

`models list` prints what is available and whether its files check out. You should see
`Human-GEM-2.0.1-gpr1 [ok]` with two task lists: `HumanGEM-Full` (257 tasks) and `CellFie` (193 tasks, the CellFie
consensus list).

**Input rules** (all methods):

- Genes are **Ensembl gene ids** (`ENSG...`). Gene symbols are not accepted.
- An **expression** table (TAS, CellFie) has one gene column and one column per sample, in TPM or another non-negative
  scale. The gene column is `geneID` by default; use `--gene_col NAME` for another name.
- A **differential-expression** table (TIDE) has one gene column, a log fold-change column and, optionally, a p-value
  column.
- Tab-separated by default; use `-d ","` for a CSV.

```text
geneID            af01
ENSG00000000003   36.112186
ENSG00000000005   0
```

A one-sample expression example (`ags_control_tpm.tsv`) is in the repository under
[`tests/data`](https://github.com/bsc-life/mteapy/tree/main/tests/data). The commands below call it `expr.tsv`.

## 1. Score tasks with TAS

The Task Activity Score projects expression through the GPR rules, with no threshold.

```sh
run-mtea analyze TAS expr.tsv -o tas_out
```

It takes about 15 seconds and writes a folder:

| File | Content |
|---|---|
| `tas_scores.tsv` | One row per task, one column per sample, plus the task description, system and subsystem |
| `tas_complete.tsv` | Whether the task is supported in each sample (ties between complexes count as supported by default) |
| `tas_unambiguous.tsv` | The strict version: complete **and** no ambiguous complex. Always written |
| `mteapy_params.txt` | The options used, so the run can be reproduced |

```text
task_id  af01                 task_description                                           metabolic_system  metabolic_subsystem
X1       0.0                  Oxidative phosphorylation via NADH-coQ oxidoreductase      Energy Metabolism Oxydative Phosphorylation
X2       47.49650199999999    Oxidative phosphorylation via succinate-coenzyme Q ...     Energy Metabolism Oxydative Phosphorylation
```

Useful options: `--aggregation {min,mean}`, `--or_func {max,sum,absmax}`, `--expression_scale {linear,log2p1,log10p1}`,
`--n_cpus N` (splits the samples; the result does not change). See [Scoring options](scoring-options.md).

## 2. Score tasks with CellFie

CellFie thresholds gene activity (local per gene by default) before scoring.

```sh
run-mtea analyze CellFie expr.tsv -o cf_out
```

It writes `cellfie_scores.tsv` and `mteapy_params.txt`. A task with no score for a sample is left empty. Choose a global
threshold instead of the local one with:

```sh
run-mtea analyze CellFie expr.tsv -o cf_global --threshold_type global --global_value 0.9
```

Note that CellFie's thresholds are computed over **all** the samples of the file, so a sample's score depends on the
others.

## 3. Find what changed between two conditions with TIDE

TIDE takes a differential-expression table (from DESeq2, edgeR, ...) with a gene column (Ensembl ids), a log
fold-change column and, optionally, a p-value column. The default column names are `gene_id`, `log2FoldChange` and
`pvalue`; give yours with `--gene_col`, `--lfc_col` and `--pvalue_col`.

The example is real data from the paper: AGS gastric-cancer cells treated with a PI3K inhibitor against untreated cells
(raw RNA-seq in GEO, [GSE285616](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285616)). The DESeq2 results,
limited to the genes of the metabolic models, are in the repository as
[`examples/ags-dea-PI3Ki.tsv`](https://github.com/bsc-life/mteapy/blob/main/examples/ags-dea-PI3Ki.tsv):

```text
geneID           geneSymbol  log2FoldChange  pvalue       padj
ENSG00000000003  TSPAN6      0.434070        1.886e-07    1.289e-06
```

Run it with the options used in the paper:

```sh
run-mtea analyze TIDE ags-dea-PI3Ki.tsv -o ags-tide-PI3Ki.tsv \
    -n 1000 --or_func absmax --mask_lfc_values --alpha 0.05 \
    --gene_col geneID --lfc_col log2FoldChange --pvalue_col pvalue --n_cpus 4
```

- `-n` is the number of permutations for the p-values (the paper used 10,000; 1,000 is enough to explore and takes about
  20 seconds with 4 CPUs). Permutations are random, so p-values change slightly between runs; add `--random_seed 1` to fix
  them.
- `--or_func absmax` evaluates OR in the GPR rules by the largest absolute value, and `--mask_lfc_values --alpha 0.05`
  sets to 0 the fold change of genes that are not significant.

The output is one table, one row per task. `TIDE` is the original method; the `TIDEe` columns are TIDE-essential:

```text
task_id  TIDE_score  TIDE_pvalue  TIDEe_score  TIDEe_pvalue  task_description                       metabolic_system
X76      -5.877219   0.000        ...                        Conversion of asparate to asparagine   Amino Acids Metabolism
X45      -2.662627   0.004        ...                        Mannose degradation (to fructose-6-p)  Carbohydrates Metabolism
X101     -2.544311   0.004        ...                        Homocysteine degradation               Amino Acids Metabolism
```

A negative score means the task is down in the treatment. With a significance cut-off of p < 0.025, 36 of the 187 tasks
are significant, 34 down and 2 up, mostly in amino acid (18), carbohydrate (13) and nucleotide (4) metabolism. This agrees
with the paper, which reports a down-regulation of metabolic functions after kinase inhibition, particularly in amino
acid and nucleotide metabolism. The scores match the published ones for the
same condition closely (Spearman correlation 0.97 over the 187 tasks), but not exactly, because the library has changed
since the paper. This example runs in classic mode, which uses the same model as the paper; the context-aware mode uses a
newer model and gives different numbers. See [Models and task lists](models.md).

## 4. Context-aware scoring: which route and which complex?

By default the scores use the classic mapping. With `--mapping-strategy context-aware` every task is scored along **all its
alternative routes** and, in each reaction, along the alternative enzyme complexes, and the best route wins. The routes are
precomputed in the bundled database.

```sh
run-mtea analyze TAS expr.tsv -o ca_out \
    --mapping-strategy context-aware --bundle ca.json.gz
```

- `--task-list CellFie` (default `HumanGEM-Full`) picks the task list.
- `--bundle FILE` also saves a **results bundle**: scores plus the data needed to explore them in the web visualizer
  (section 5), without recomputing.
- `--evidence_output evidence.npz` saves, per task and sample, counts of how many reactions of the winning route have
  data, for quality control; see [Scoring options](scoring-options.md) (it is usually combined with `--expression_threshold`).

`ca_out/mteapy_params.txt` records everything, including `mapping_strategy context-aware` and `complete_ties allow`.

## 5. Explore the results in the web visualizer

```sh
mtea-web            # then open http://127.0.0.1:8765/
```

(`--port N` changes the port; the server is only reachable from your machine unless you set `--host`.)

**Score your own data in the page**

1. Choose the **Model** and the **Task list** at the top.
2. In the *Compute* tab, use **Upload data** and select your expression file (a TSV or CSV, gene id first, then one
   column per sample). The page checks it and shows warnings (for example genes missing from the model) or errors
   (Run stays disabled until they are fixed).
3. In the analysis bar choose the **Method** (TAS, CellFie or TIDE) and set its parameters. For TIDE, pick the log-FC
   column and, to mask non-significant genes, a p-value column.
4. Press **Run**. A progress bar appears and you can **Cancel**.
5. When it finishes, the task table shows the score of the selected **Sample**; change sample with the selector or the
   *prev/next* arrows.
6. **Click a task** to draw the network of its winning route. Click a reaction to see, in the Detail panel, its GPR, the
   candidate complexes, their genes and values, and which complex won.
7. Use **Export** above the network for SVG, PNG, JSON or the evidence TSV; **Save results** stores the whole run as a
   JSON file and **Export TSV** the task by sample matrix.

**Look at results computed elsewhere** (a cluster, a script)

1. Run the command line with `--mapping-strategy context-aware --bundle results.json.gz` (section 4).
2. In the page, open the *Results* tab and press **Load results file**, then choose `results.json.gz`.
3. The page shows the method, parameters, model, date and mteapy version of the file, and lets you browse tasks and
   networks. It only accepts a file made with the same model and routes as the installed ones, and says why otherwise.

A one-click example dataset (GTEx tissues) is offered only if `MTEAPY_GTEX` points to a GTEx median-TPM file.

## 6. From Python

```python
import pandas as pd
from mteapy.context_scoring import score_tasks_report
```

`score_tasks_report` returns the aligned tables `scores`, `complete`, `tied`, `winners` and `unambiguous`. See the
[Python API](python-api.md) for the arguments.

## 7. Use your own model and tasks

Models are folders with a `manifest.json`, looked for in `~/.mteapy/models` and in the folders of `MTEAPY_MODELS`. To
add a task list to a model, import a RAVEN-style task file and enumerate its routes once:

```sh
run-mtea tasks import --help
run-mtea tasks enumerate-routes --help
```

Both commands need `--task-list NAME`. Enumerating routes runs flux-balance optimisations, so it needs a solver and can be slow; once done, every later
scoring run only reads the stored routes.
