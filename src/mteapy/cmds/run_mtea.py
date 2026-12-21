#!/usr/bin/env python3

import os
import sys
import pandas as pd
from time import time
from cobra.io import read_sbml_model

from mteapy.parser import mtea_parser
from mteapy.colors import bcolors as bc

from mteapy.utils import print_banner, mask_lfc_values, add_task_metadata, check_ensemblid
from mteapy.tide import compute_TIDEe, compute_TIDE
from mteapy.cellfie import compute_CellFie
from mteapy.context_scoring import build_complex_cache, compute_TAS, flexible_reactions
from mteapy import inputcheck, methods, registry, results, taskdb
from mteapy.cmds import enumerate_routes as enumerate_routes_cmd


def _report_input_checks(errors, warnings):
    """Print what `mteapy.inputcheck` found: warnings let the run go on, errors end it."""
    for message in warnings:
        if message.startswith(inputcheck.ALERT_PREFIX):
            text = message[len(inputcheck.ALERT_PREFIX):]
            bar = "!" * 78
            print(f"{bc.FAIL}{bc.BOLD}{bar}\n!! WARNING -- MANY GENES MISSING FROM THE DATA\n!! {text}\n{bar}{bc.ENDC}\n")
        else:
            print(f"{bc.WARNING}WARNING: {message}{bc.ENDC}\n")
    if errors:
        for message in errors:
            print(f"{bc.FAIL}ERROR: {message}{bc.ENDC}\n")
        exit(1)


def _check_gene_coverage(model, tasks_routes, present_genes, missing_genes, task_structure=None):
    """Warn (loudly when it is a lot) about the genes the scored reactions need that the data lacks."""
    if tasks_routes is not None:
        reactions = {r for routes in tasks_routes.values() for rs in routes.values() for r in rs}
    else:
        reactions = set(task_structure.index)
    needed = {g.id for rid in reactions if rid in model.reactions for g in model.reactions.get_by_id(rid).genes}
    _report_input_checks(*inputcheck.check_gene_coverage(present_genes, needed, missing_genes))


def _load_context_aware_inputs(args):
    """Shared by TIDE/CellFie's --mapping-strategy context-aware: the model
    matching the routes database's reaction ids, and every task's
    enumerated routes for the chosen --task-list (single-route tasks
    included -- there's simply nothing for the topology dimension to
    distinguish, not a reason to skip scoring them)."""
    db_path, model_file = enumerate_routes_cmd.resolve_paths(args.model, args.routes_db, args.routes_model_file)

    try:
        conn = taskdb.connect(db_path)
        task_list = taskdb.get_task_list(conn, args.task_list)
        taskdb.verify_model_file(conn, task_list["model_id"], model_file)
    except (FileNotFoundError, KeyError, ValueError) as exc:
        print(f"{bc.FAIL}ERROR: {exc.args[0]}{bc.ENDC}\n")
        exit(1)

    print(f"Loading context-aware model ({model_file})", end=" ")
    model = read_sbml_model(model_file)
    print("- OK.")

    tasks_routes = taskdb.load_task_list_routes(conn, args.task_list, min_routes=1)
    if not tasks_routes:
        print(f"{bc.FAIL}ERROR: no enumerated routes found for task list {args.task_list!r} in {db_path}. "
              f"Run `run-mtea tasks enumerate-routes --task-list {args.task_list}` first.{bc.ENDC}\n")
        exit(1)
    print(f"Loaded {len(tasks_routes)} tasks' routes for task list {args.task_list!r}.")
    descriptions = {t["task_id"]: t["description"] for t in taskdb.list_tasks(conn, args.task_list)}
    context = {"model_file": model_file, "model_spec": args.model, "descriptions": descriptions,
               "routes_fingerprint": taskdb.task_list_routes_fingerprint(conn, args.task_list)}

    all_reactions = sorted({r for routes in tasks_routes.values() for reactions in routes.values() for r in reactions})
    complex_cache = build_complex_cache(model, all_reactions)

    return model, tasks_routes, complex_cache, context


def _check_bundle_option(args):
    """--bundle only makes sense for context-aware scoring (a classic run has no routes to draw)."""
    if getattr(args, "bundle", None) and args.mapping_strategy != "context-aware":
        print(f"{bc.FAIL}ERROR: --bundle needs --mapping-strategy context-aware (the visualizer draws routes).{bc.ENDC}\n")
        exit(1)
    if getattr(args, "bundle", None) and os.path.isdir(args.bundle):
        print(f"{bc.FAIL}ERROR: --bundle expects a file name, {args.bundle} is a directory.{bc.ENDC}\n")
        exit(1)


def _write_run_params(out_dir, method_id, args, names):
    """`mteapy_params.txt` in the results folder: the scoring options this run used, one `name value` per line.
    Results depend on them (a route ranking or a log scale changes the numbers), so they are recorded, not implied."""
    with open(os.path.join(out_dir, "mteapy_params.txt"), "w") as handle:
        handle.write(f"method {method_id}\n")
        for name in names:
            handle.write(f"{name} {getattr(args, name, None)}\n")


_TAS_PARAM_NAMES = ("aggregation", "or_func", "expression_scale", "expression_threshold", "route_ranking",
                    "complete_ties", "missing_genes", "mapping_strategy", "n_cpus", "evidence_output",
                    "extended_output", "only_flexible", "samples", "tasks")


_CELLFIE_PARAM_NAMES = ("expression_scale", "thresh_type", "local_thresh_type", "minmaxmean_thresh_type", "upper_bound",
                        "lower_bound", "global_thresh_type", "global_value", "log_transformed", "missing_genes",
                        "mapping_strategy", "n_cpus")


def _read_id_list(path: str) -> list:
    """The ids in a text file, one per line (blank lines and lines starting with # ignored; text after a tab
    is ignored, so a column of a table can be used)."""
    with open(path) as handle:
        ids = [line.split("\t")[0].strip() for line in handle]
    return [i for i in ids if i and not i.startswith("#")]


def _restrict_tas(args, expr_data_df, task_structure, tasks_routes):
    """Apply `--samples` and `--tasks`: the samples' columns and the tasks' routes (or task structure) kept. The
    scores of what remains are those of a run with everything (TAS scores each cell on its own)."""
    if args.samples:
        wanted = _read_id_list(args.samples)
        missing = [s for s in wanted if s not in expr_data_df.columns]
        if missing:
            raise ValueError(f"--samples: {len(missing)} id(s) not columns of the expression file, e.g. {missing[:3]}")
        expr_data_df = expr_data_df[[c for c in expr_data_df.columns if c in set(wanted)]]
        print(f"--samples: {len(expr_data_df.columns)} samples kept.")
    if args.tasks:
        wanted = _read_id_list(args.tasks)
        available = list(tasks_routes) if tasks_routes is not None else list(task_structure.columns)
        missing = [t for t in wanted if t not in available]
        if missing:
            raise ValueError(f"--tasks: {len(missing)} id(s) not in the task list, e.g. {missing[:3]}")
        keep = [t for t in available if t in set(wanted)]
        if tasks_routes is not None:
            tasks_routes = {t: tasks_routes[t] for t in keep}
        else:
            task_structure = task_structure[keep]
        print(f"--tasks: {len(keep)} tasks kept.")
    return expr_data_df, task_structure, tasks_routes


def _run_tas(args, expr_data_df, task_structure, model, tasks_routes, complex_cache=None, context=None):
    """`compute_TAS` with the options of the command line."""
    if args.evidence_output and args.mapping_strategy != "context-aware":
        raise ValueError("--evidence_output needs --mapping-strategy context-aware (it counts the reactions of routes)")
    if args.extended_output and args.mapping_strategy != "context-aware":
        raise ValueError("--extended_output needs --mapping-strategy context-aware (it records routes and complexes)")
    if args.only_flexible and not args.extended_output:
        raise ValueError("--only_flexible needs --extended_output")
    extended_reactions = (flexible_reactions(tasks_routes, complex_cache)
                          if args.only_flexible and complex_cache is not None else None)
    provenance = {}
    if context is not None:
        provenance = {"routes_fingerprint": context.get("routes_fingerprint"), "task_list": args.task_list,
                      "model_file": os.path.basename(context.get("model_file", ""))}
    return compute_TAS(
        expr_data_df, task_structure, model,
        aggregation=args.aggregation, or_func=args.or_func, mapping_strategy=args.mapping_strategy,
        tasks_routes=tasks_routes, missing_genes=args.missing_genes, n_cpus=args.n_cpus,
        expression_scale=args.expression_scale, expression_threshold=args.expression_threshold,
        route_ranking=args.route_ranking, complete_ties=args.complete_ties, evidence_output=args.evidence_output,
        return_unambiguous=True, extended_output=args.extended_output, extended_reactions=extended_reactions,
        provenance=provenance,
    )


def _write_bundle(args, method_id, model, tasks_routes, complex_cache, context, data, pvalues=None):
    """Score the loaded task list once more the way the visualizer does and save the results file.
    (Cheap next to what produced the TSVs: one pass over the routes; TIDE's permutations are reused.)"""
    method = methods.get_method(method_id)
    params = methods.validate_params(method, {p.name: getattr(args, p.dest or p.name) for p in method.params})
    print("Saving results bundle", end=" ")
    result = results.score_run(model, tasks_routes, complex_cache, context["descriptions"], method_id, params, data,
                               pvalues=pvalues)
    bundle = results.build_bundle(
        model=model, model_info=results.model_identity(context["model_file"], context["model_spec"]),
        task_list=args.task_list, routes_fingerprint=context["routes_fingerprint"], routes=tasks_routes,
        method_id=method_id, params=params, result=result, source={"command": " ".join(sys.argv)})
    results.write_bundle(args.bundle, bundle)
    print(f"- OK ({args.bundle}). Open it with 'Load results' in the web visualizer.")


def _list_models() -> None:
    entries = registry.discover_models()
    if not entries:
        print(f"No models found (searched: {registry.default_search_paths()}).")
        return
    for e in entries:
        status = f"{bc.OKGREEN}ok{bc.ENDC}" if e.available else f"{bc.FAIL}unusable{bc.ENDC}"
        print(f"{bc.CYAN}{e.key}{bc.ENDC}  [{status}]  {e.name} {e.version or ''}  ({e.directory or e.db_path})")
        for tl in e.task_lists:
            print(f"    task list {tl['name']}: {tl.get('description', '')}")
        for problem in e.problems:
            print(f"    {bc.FAIL}! {problem}{bc.ENDC}")


def main() -> None:

    curdir = os.path.dirname(os.path.realpath(__file__))
    parser = mtea_parser()
    args = parser.parse_args()
    start = time()
    print_banner()
    print()

    if args.citation_flag:
        print(f"{bc.CYAN}Cite MTEApy:{bc.ENDC}\thttps://doi.org/10.1038/s41540-025-00586-y")
        print()
        print(f"{bc.CYAN}Cite TIDE:{bc.ENDC}\thttps://doi.org/10.1016/j.celrep.2021.108836")
        print(f"{bc.CYAN}Cite TIDE-e:{bc.ENDC}\thttps://doi.org/10.1038/s41540-025-00586-y")
        print(f"{bc.CYAN}Cite CellFie:{bc.ENDC}\thttps://doi.org/10.1016/j.crmeth.2021.100040\n")
        exit(0)

    ###########################################
    # "tasks" group
    ###########################################

    if args.command == "models":

        if args.models_command == "list":
            _list_models()
        else:
            print("Usage: run-mtea models list")
            print(f"{bc.FAIL}Select one of the available `models` commands (see --help for more information).{bc.ENDC}\n")
            exit(1)

    elif args.command == "tasks":

        if args.tasks_command == "import":
            enumerate_routes_cmd.run_import(args)
        elif args.tasks_command == "enumerate-routes":
            enumerate_routes_cmd.run(args)
        else:
            print("Usage: run-mtea tasks {import,enumerate-routes} [options]")
            print(f"{bc.FAIL}Select one of the available `tasks` commands (see --help for more information).{bc.ENDC}\n")
            exit(1)

    ###########################################
    # "analyze" group
    ###########################################

    elif args.command == "analyze":

        ###########################################
        # Performs TIDE (and TIDE-essential)
        ###########################################

        if args.analyze_command == "TIDE":

            print("Starting Tasks Inferred from Differential Expression (TIDE) analysis.")
            _check_bundle_option(args)

            # File and dir status check
            if not os.path.isfile(args.dea_file):
                print(f"{bc.FAIL}ERROR: File {args.dea_file} could not be found.{bc.ENDC}\n")
                exit(1)

            # Out file handling
            if os.path.isdir(args.out_filename):
                args.out_filename = os.path.join(args.out_filename, "tide-results.tsv")
                print(f"Results will be saved into {args.out_filename}")
            else:
                if os.path.isfile(args.out_filename):
                    print(f"File {args.out_filename} already exists, will be overwritten.")
                elif os.path.dirname(args.out_filename) != "" and not os.path.isdir(os.path.dirname(args.out_filename)):
                    print(f"Creating out directory {os.path.dirname(args.out_filename)}")
                    os.makedirs(os.path.dirname(args.out_filename))
                print(f"Results will be saved into {args.out_filename}.")

            # Reading in data, model and task structure
            expr_data_df = pd.read_csv(args.dea_file, delimiter=args.sep)
            task_metadata = pd.read_csv(os.path.join(curdir, "../data/task_metadata.tsv"), sep="\t")
            gene_essentiality = pd.read_csv(os.path.join(curdir, "../data/HumanGEM_essential_genes_matrix.tsv"),
                                            delimiter="\t", index_col=0)

            # Column names check
            if args.lfc_col not in list(expr_data_df):
                print(f"{bc.FAIL}ERROR: Log2-FC column '{args.lfc_col}' not found in input file.{bc.ENDC}\n")
                exit(1)
            if args.gene_col not in list(expr_data_df):
                print(f"{bc.FAIL}ERROR: Gene column '{args.gene_col}' not found in input file.{bc.ENDC}\n")
                exit(1)
            if any(expr_data_df[args.gene_col].duplicated()):
                print(f"{bc.FAIL}ERROR: gene column contains duplicated entries.{bc.ENDC}\n")
                exit(1)
            if not check_ensemblid(expr_data_df[args.gene_col].values):
                print(f"{bc.FAIL}ERROR: one or more genes in the column {args.gene_col} are not EnsemblIDs.{bc.ENDC}\n")
                exit(1)
            # TIDE reads differential expression: a log-FC column with no negative values is probably expression
            _report_input_checks(*inputcheck.check_lfc(expr_data_df[args.lfc_col], args.lfc_col))

            # Filtering LFC
            if args.filter_lfc:
                if args.pvalue_col not in list(expr_data_df):
                    print(f"{bc.FAIL}ERROR: P-value column name {args.pvalue_col} not in results file {args.dea_file}.{bc.ENDC}\n")
                    exit(1)

                print(f"LFC values will be masked using their p-values (alpha = {args.alpha})", end = " ")
                expr_data_df = mask_lfc_values(expr_data_df, args.lfc_col, args.pvalue_col, args.alpha)
                print("- OK.")

            # Main execution
            print("Starting analysis:")
            print(f"\tMapping strategy = {args.mapping_strategy}")
            if args.mapping_strategy == "context-aware":
                print(f"\tPermutation strategy = {args.permutation_strategy}")
            print(f"\tNº jobs      = {args.n_cpus}")
            print(f"\tPermutations = {args.n_permutations}")
            print(f"\tOR function  = {args.or_func}")
            print(f"\tMissing genes = {args.missing_genes}")

            if args.random_seed is not None:
                print(f"\tRandom seed  = {args.random_seed}")

            if args.mapping_strategy == "context-aware":
                model, tasks_routes, complex_cache, context = _load_context_aware_inputs(args)
                task_structure = None
            else:
                print("Loading metabolic model", end=" ")
                model = read_sbml_model(os.path.join(curdir, "../data/HumanGEM.xml.gz"))
                print("- OK.")
                task_structure = pd.read_csv(os.path.join(curdir, "../data/task_structure_matrix.tsv"),
                                             sep="\t", index_col=0)
                tasks_routes = complex_cache = context = None

            _check_gene_coverage(model, tasks_routes, set(expr_data_df[args.gene_col].dropna()),
                                 args.missing_genes, task_structure)
            TIDE_results = compute_TIDE(
                expr_data_df.set_index(args.gene_col),
                args.lfc_col,
                task_structure,
                model,
                args.or_func,
                args.n_permutations,
                args.n_cpus,
                args.random_scores_flag,
                args.random_seed,
                mapping_strategy=args.mapping_strategy,
                tasks_routes=tasks_routes,
                complex_cache=complex_cache,
                permutation_strategy=args.permutation_strategy,
                missing_genes=args.missing_genes,
            )
            TIDE_e_results = compute_TIDEe(
                expr_data_df.set_index(args.gene_col),
                args.lfc_col,
                gene_essentiality,
                args.n_permutations,
                args.n_cpus,
                args.random_scores_flag,
                args.random_seed,
                missing_genes=args.missing_genes,
            )
            if args.bundle:
                _write_bundle(args, "TIDE", model, tasks_routes, complex_cache, context,
                              results.tide_signal(expr_data_df.set_index(args.gene_col), args.lfc_col, args.missing_genes),
                              pvalues=dict(zip(TIDE_results["task_id"], (float(p) for p in TIDE_results["pvalue"]))))
            print("Saving results", end = " ")
            TIDE_results.rename(columns={"score": "TIDE_score", "pvalue": "TIDE_pvalue"}, inplace=True)
            TIDE_e_results.rename(columns={"score": "TIDEe_score", "pvalue": "TIDEe_pvalue"}, inplace=True)

            # Merging TIDE and TIDE-essential results using left join
            all_results = pd.merge(TIDE_results, TIDE_e_results, on="task_id", how="left")
            all_results = add_task_metadata(all_results, task_metadata)
            all_results.to_csv(args.out_filename, index=False, sep="\t", na_rep="NA")
            print("- OK.")

        ###########################################
        # Performs CellFie
        ###########################################

        elif args.analyze_command == "CellFie":

            print("Starting CellFie analysis.")
            _check_bundle_option(args)

            # File and dir status check
            if not os.path.isfile(args.expr_file):
                print(f"{bc.FAIL}ERROR: File {args.expr_file} could not be found.{bc.ENDC}\n")
                exit(1)

            # Out directory handling
            if not os.path.isdir(args.out_dir):
                os.makedirs(args.out_dir)

            print(f"Results will be saved into {args.out_dir}")

            # Reading in data
            expr_data_df = pd.read_csv(args.expr_file, delimiter=args.sep)
            task_metadata = pd.read_csv(os.path.join(curdir, "../data/task_metadata.tsv"), sep="\t")

            # Column names check
            if args.gene_col not in expr_data_df.columns:
                print(f"{bc.FAIL}ERROR: Gene column '{args.gene_col}' not found in input file.{bc.ENDC}\n")
                exit(1)
            if any(expr_data_df[args.gene_col].duplicated()):
                print(f"{bc.FAIL}ERROR: gene column contains duplicated entries.{bc.ENDC}\n")
                exit(1)
            if not check_ensemblid(expr_data_df[args.gene_col].values):
                print(f"{bc.FAIL}ERROR: one or more genes in the column {args.gene_col} are not EnsemblIDs.{bc.ENDC}\n")
                exit(1)
            # Expression is non-negative: negative values look like log fold changes (a TIDE input)
            _report_input_checks(*inputcheck.check_expression(
                expr_data_df.drop(columns=[args.gene_col]).select_dtypes(include="number"), "CellFie"))

            if args.mapping_strategy == "context-aware":
                model, tasks_routes, complex_cache, context = _load_context_aware_inputs(args)
                task_structure = None
            else:
                print("Loading metabolic model", end=" ")
                model = read_sbml_model(os.path.join(curdir, "../data/HumanGEM.xml.gz"))
                print("- OK.")
                task_structure = pd.read_csv(os.path.join(curdir, "../data/task_structure_matrix.tsv"),
                                             sep="\t", index_col=0)
                tasks_routes = context = None

            # Filtering genes not in model
            model_genes = [str(gene) for gene in model.genes]
            print(f"Nº genes in metabolic model: {len(model_genes)}.")

            expr_data_df.set_index(args.gene_col, inplace=True)
            initial_genes = expr_data_df.index.values
            print(f"Nº genes in input file: {len(initial_genes)}.")

            expr_data_df = expr_data_df.loc[[gene for gene in model_genes if gene in expr_data_df.index]]
            print(f"A total of {len(initial_genes)-len(expr_data_df.index)} genes were not found in the model and were removed.")

            # Thresholds strategy summary
            print("Starting analysis:")
            print(f"\tMapping strategy      = {args.mapping_strategy}")
            print(f"\tNº samples detected   = {len(expr_data_df.columns)}")
            print(f"\tThreshold type        = {args.thresh_type}")
            if args.thresh_type == "global":
                print(f"\tGlobal approach       = {args.global_thresh_type}")
                print(f"\tThreshold value       = {args.global_value}")
            elif args.thresh_type == "local":
                print(f"\tLocal approach        = {args.local_thresh_type}")
                if args.local_thresh_type == "minmaxmean":
                    print(f"\tUpper bound           = {args.upper_bound}")
                    print(f"\tLower bound           = {args.lower_bound}")

            print(f"\tMissing genes         = {args.missing_genes}")
            print(f"\tExpression scale      = {args.expression_scale}")
            _check_gene_coverage(model, tasks_routes, set(expr_data_df.index), args.missing_genes, task_structure)

            # Main execution
            metabolic_scores_df, binary_scores_df = compute_CellFie(
                expr_data_df,
                task_structure,
                model,
                args.thresh_type,
                args.local_thresh_type,
                args.minmaxmean_thresh_type,
                args.upper_bound, args.lower_bound,
                args.global_thresh_type, args.global_value,
                log_transformed=args.log_transformed,
                mapping_strategy=args.mapping_strategy,
                tasks_routes=tasks_routes,
                missing_genes=args.missing_genes,
                n_cpus=args.n_cpus,
                expression_scale=args.expression_scale,
            )

            if args.bundle:
                _write_bundle(args, "CellFie", model, tasks_routes, complex_cache, context, expr_data_df)

            _write_run_params(args.out_dir, "CellFie", args, _CELLFIE_PARAM_NAMES)

            # Adding metadata
            metabolic_scores_df = add_task_metadata(metabolic_scores_df, task_metadata)
            binary_scores_df = add_task_metadata(binary_scores_df, task_metadata)

            # Saving results
            print(f"Saving results", end=" ")
            metabolic_scores_df.to_csv(f"{args.out_dir}/cellfie_scores.tsv", sep="\t", index=False)
            if args.binary_scores_flag:
                binary_scores_df.to_csv(f"{args.out_dir}/cellfie_binary_scores.tsv", sep="\t", index=False)
            print("- OK.")

        ###########################################
        # Performs TAS
        ###########################################

        elif args.analyze_command == "TAS":

            print("Starting Task Activity Score (TAS) analysis.")
            _check_bundle_option(args)

            # File and dir status check
            if not os.path.isfile(args.expr_file):
                print(f"{bc.FAIL}ERROR: File {args.expr_file} could not be found.{bc.ENDC}\n")
                exit(1)

            # Out directory handling
            if not os.path.isdir(args.out_dir):
                os.makedirs(args.out_dir)

            print(f"Results will be saved into {args.out_dir}")

            # Reading in data
            expr_data_df = pd.read_csv(args.expr_file, delimiter=args.sep)
            task_metadata = pd.read_csv(os.path.join(curdir, "../data/task_metadata.tsv"), sep="\t")

            # Column names check
            if args.gene_col not in expr_data_df.columns:
                print(f"{bc.FAIL}ERROR: Gene column '{args.gene_col}' not found in input file.{bc.ENDC}\n")
                exit(1)
            if any(expr_data_df[args.gene_col].duplicated()):
                print(f"{bc.FAIL}ERROR: gene column contains duplicated entries.{bc.ENDC}\n")
                exit(1)
            if not check_ensemblid(expr_data_df[args.gene_col].values):
                print(f"{bc.FAIL}ERROR: one or more genes in the column {args.gene_col} are not EnsemblIDs.{bc.ENDC}\n")
                exit(1)
            # Expression is non-negative: negative values look like log fold changes (a TIDE input)
            if args.or_func != "absmax":    # absmax is the signed-signal setting
                _report_input_checks(*inputcheck.check_expression(
                    expr_data_df.drop(columns=[args.gene_col]).select_dtypes(include="number"), "TAS"))

            if args.mapping_strategy == "context-aware":
                model, tasks_routes, complex_cache, context = _load_context_aware_inputs(args)
                task_structure = None
            else:
                print("Loading metabolic model", end=" ")
                model = read_sbml_model(os.path.join(curdir, "../data/HumanGEM.xml.gz"))
                print("- OK.")
                task_structure = pd.read_csv(os.path.join(curdir, "../data/task_structure_matrix.tsv"),
                                             sep="\t", index_col=0)
                tasks_routes = context = complex_cache = None

            # Filtering genes not in model
            model_genes = [str(gene) for gene in model.genes]
            print(f"Nº genes in metabolic model: {len(model_genes)}.")

            expr_data_df.set_index(args.gene_col, inplace=True)
            initial_genes = expr_data_df.index.values
            print(f"Nº genes in input file: {len(initial_genes)}.")

            expr_data_df = expr_data_df.loc[[gene for gene in model_genes if gene in expr_data_df.index]]
            print(f"A total of {len(initial_genes)-len(expr_data_df.index)} genes were not found in the model and were removed.")

            print("Starting analysis:")
            print(f"\tMapping strategy      = {args.mapping_strategy}")
            print(f"\tNº samples detected   = {len(expr_data_df.columns)}")
            print(f"\tAggregation           = {args.aggregation}")
            print(f"\tOR function           = {args.or_func}")
            print(f"\tExpression scale      = {args.expression_scale}")
            print(f"\tExpression threshold  = {args.expression_threshold}")
            print(f"\tRoute ranking         = {args.route_ranking}")
            print(f"\tComplete with ties    = {args.complete_ties}")
            print(f"\tMissing genes         = {args.missing_genes}")
            try:
                expr_data_df, task_structure, tasks_routes = _restrict_tas(args, expr_data_df, task_structure, tasks_routes)
            except ValueError as error:
                print(f"{bc.FAIL}ERROR: {error}{bc.ENDC}\n")
                exit(1)
            _check_gene_coverage(model, tasks_routes, set(expr_data_df.index), args.missing_genes, task_structure)

            # Main execution
            try:
                scores_df, complete_df, unambiguous_df = _run_tas(args, expr_data_df, task_structure, model, tasks_routes,
                                                                  complex_cache, context)
            except ValueError as error:
                print(f"{bc.FAIL}ERROR: {error}{bc.ENDC}\n")
                exit(1)
            _write_run_params(args.out_dir, "TAS", args, _TAS_PARAM_NAMES)
            if args.bundle:
                _write_bundle(args, "TAS", model, tasks_routes, complex_cache, context, expr_data_df)

            # Adding metadata
            scores_df = add_task_metadata(scores_df, task_metadata)
            complete_df = add_task_metadata(complete_df, task_metadata)
            unambiguous_df = add_task_metadata(unambiguous_df, task_metadata)

            # Saving results
            print(f"Saving results", end=" ")
            scores_df.to_csv(f"{args.out_dir}/tas_scores.tsv", sep="\t", index=False)
            complete_df.to_csv(f"{args.out_dir}/tas_complete.tsv", sep="\t", index=False)
            unambiguous_df.to_csv(f"{args.out_dir}/tas_unambiguous.tsv", sep="\t", index=False)
            print("- OK.")

        else:
            print("Usage: run-mtea analyze { TIDE, CellFie, TAS } [command options]")
            print(f"{bc.FAIL}Select one of the available `analyze` commands (see --help for more information).{bc.ENDC}\n")
            exit(1)

    else:
        print("Command line tool to perform Metabolic Task Enrichment Analysis (MTEA) using several methods.", end=" ")
        print("All analysis are based on the Human1 metabolic model (Robinson et al., 2020).", end=" ")
        print("Uses metabolic task list from Richelle et. al 2021 curated to Human1 (use --task_metadata to download list of tasks).\n")
        print("Usage: run-mtea [-h] [-c] { tasks, analyze } [command options]")
        print(f"{bc.FAIL}Select one of the available commands (see --help for more information).{bc.ENDC}\n")
        exit(1)

    elapsed = time() - start
    print(f"\n{bc.OKGREEN}Elapsed time:\t{elapsed:.3f} seconds.{bc.ENDC}")
    print()


# MAIN
if __name__ == "__main__":
    main()
