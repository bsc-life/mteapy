"""End-to-end tests of the webapp's API over a toy model folder."""

import importlib
import io
import pandas as pd
import sys
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from mteapy import taskdb  # noqa: E402
from mteapy.enumeration import enumerate_alternate_routes  # noqa: E402
from test_registry import _make_model_folder  # noqa: E402

WEBAPP = Path(__file__).resolve().parent.parent / "webapp"
EXPRESSION = "geneID\ts1\ts2\ng1\t10\t1\ng2\t10\t1\ng3\t1\t8\ng4\t5\t0\ng_tr\t7\t7\n"


@pytest.fixture
def client(toy_model, tmp_path, monkeypatch):
    def tweak(manifest, directory):
        manifest.pop("annotations")
    directory = _make_model_folder(tmp_path, toy_model, tweak=tweak)
    conn = taskdb.connect(str(directory / "routes.db"))
    pk = taskdb.get_task_pk(conn, "ToyTasks", "1")
    found = enumerate_alternate_routes(toy_model, taskdb.load_task(conn, pk), max_routes=5)
    taskdb.record_enumeration_result(conn, pk, [r.reactions for r in found], [r.fluxes for r in found],
                                     status="optimal", max_routes=5, hit_cap=False, truncated=False,
                                     elapsed_seconds=0.0)
    conn.close()
    monkeypatch.setenv("MTEAPY_MODELS", str(tmp_path))
    monkeypatch.syspath_prepend(str(WEBAPP))
    for name in ("server", "runs"):
        sys.modules.pop(name, None)
    server = importlib.import_module("server")
    with TestClient(server.app) as c:
        c.server = server
        yield c


def _upload(client, text=EXPRESSION):
    r = client.post("/api/datasets", files={"file": ("x.tsv", io.BytesIO(text.encode()), "text/plain")})
    assert r.status_code == 200, r.text
    return r.json()["dataset_id"]


def _run(client, dataset_id, **overrides):
    body = {"model": "toy-1", "task_list": "ToyTasks", "dataset_id": dataset_id, "method": "TAS", "params": {}}
    body.update(overrides)
    return client.post("/api/runs", json=body)


def _wait(client, run_id, timeout=30):
    deadline = time.time() + timeout
    while time.time() < deadline:
        info = client.get(f"/api/runs/{run_id}").json()
        if info["status"] not in ("queued", "running"):
            return info
        time.sleep(0.05)
    raise AssertionError("run did not finish")


def test_models_and_methods_are_listed(client):
    [model] = client.get("/api/models").json()["models"]
    assert model["key"] == "toy-1" and model["available"] and model["problems"] == []
    assert [t["name"] for t in model["task_lists"]] == ["ToyTasks"]
    described = {m["id"]: m for m in client.get("/api/methods").json()["methods"]}
    assert list(described) == ["TAS", "CellFie", "TIDE"]
    assert described["TIDE"]["input_kind"] == "log_fold_change" and described["TAS"]["input_kind"] == "expression"
    assert {p["name"] for p in described["TAS"]["params"]} == {"aggregation", "or_func", "expression_scale", "missing_genes"}
    upper = next(p for p in described["CellFie"]["params"] if p["name"] == "global_value")
    assert upper["when"] == [["threshold_type", "global"]]


def test_tasks_of_a_list(client):
    r = client.get("/api/models/toy-1/task_lists/ToyTasks/tasks").json()
    assert [(t["task_id"], t["n_routes"]) for t in r["tasks"]] == [("1", 2)]
    assert client.get("/api/models/toy-1/task_lists/Nope/tasks").status_code == 404
    assert client.get("/api/models/nope/task_lists/ToyTasks/tasks").status_code == 404


def test_full_run_produces_the_score_matrix(client):
    run = _run(client, _upload(client))
    assert run.status_code == 202
    info = _wait(client, run.json()["run_id"])
    assert info["status"] == "done" and info["done"] == info["total"] == 2
    assert info["genes_matched"] == 5
    results = client.get(f"/api/runs/{info['run_id']}/results").json()
    assert results["samples"] == ["s1", "s2"]
    [task] = results["tasks"]
    assert task["task_id"] == "1" and task["scores"] == [10.0, 8.0] and task["n_routes"] == 2


def test_parameters_change_the_result_and_are_recorded(client):
    # One sample where the aggregation matters: route R1+R2 has reaction scores (10, 2) -> min 2, mean 6;
    # route R3 scores 4. min picks R3 (4 > 2); mean picks R1+R2 (6 > 4).
    ds = _upload(client, "geneID\ts1\ng1\t10\ng2\t2\ng3\t4\ng4\t1\ng_tr\t1\n")
    r_min = _wait(client, _run(client, ds).json()["run_id"])
    r_mean = _wait(client, _run(client, ds, params={"aggregation": "mean"}).json()["run_id"])
    assert r_mean["config"]["params"] == {"aggregation": "mean", "or_func": "max", "expression_scale": "linear", "missing_genes": "exclude"}
    scores = lambda info: client.get(f"/api/runs/{info['run_id']}/results").json()["tasks"][0]["scores"]
    assert scores(r_min) == [4.0]
    assert scores(r_mean) == [6.0]
    # the network of each run is scored with that run's own aggregation
    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    assert client.get(base, params={"run_id": r_min["run_id"], "sample": "s1"}).json()["score"] == 4.0
    assert client.get(base, params={"run_id": r_mean["run_id"], "sample": "s1"}).json()["score"] == 6.0


def test_network_uses_the_runs_sample_and_parameters(client):
    run = _wait(client, _run(client, _upload(client)).json()["run_id"])
    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    topo = client.get(base).json()
    assert topo["has_data"] is False and len(topo["panels"]) == 2
    scored = client.get(base, params={"run_id": run["run_id"], "sample": "s1"}).json()
    assert scored["has_data"] is True and scored["score"] == 10.0 and len(scored["panels"]) == 1
    other = client.get(base, params={"run_id": run["run_id"], "sample": "s2"}).json()
    assert other["score"] == 8.0
    assert client.get(base, params={"run_id": run["run_id"]}).status_code == 400
    assert client.get(base, params={"run_id": run["run_id"], "sample": "zz"}).status_code == 400
    assert client.get(base, params={"run_id": "nope", "sample": "s1"}).status_code == 404


def test_run_validation_errors(client):
    ds = _upload(client)
    assert _run(client, ds, method="Nope").status_code == 400
    assert _run(client, ds, params={"aggregation": "sum"}).status_code == 400
    assert _run(client, ds, params={"bogus": 1}).status_code == 400
    assert _run(client, ds, task_list="Nope").status_code == 404
    assert _run(client, ds, model="nope").status_code == 404
    assert _run(client, "no-such-dataset").status_code == 404
    assert client.post("/api/runs", json={"model": "toy-1"}).status_code == 400
    wrong_ids = _upload(client, "geneID\ts1\nENSG1\t1\nENSG2\t2\n")
    r = _run(client, wrong_ids)
    assert r.status_code == 400 and "None of the dataset's" in r.json()["detail"]


def test_results_before_completion_and_unknown_runs(client):
    assert client.get("/api/runs/nope").status_code == 404
    assert client.get("/api/runs/nope/results").status_code == 404
    assert client.delete("/api/runs/nope").status_code == 404


def test_a_run_can_be_cancelled(client):
    runs = client.server.RUNS
    started = __import__("threading").Event()

    def slow(run):
        from runs import check_cancelled
        started.set()
        for _ in range(200):
            check_cancelled(run)
            time.sleep(0.02)
        return {}
    run = runs.submit({"model": "x"}, slow)
    assert started.wait(5)
    assert client.delete(f"/api/runs/{run.run_id}").status_code == 200
    assert _wait(client, run.run_id)["status"] == "cancelled"


def test_a_failing_run_reports_its_error(client):
    def boom(run):
        raise RuntimeError("kaput")
    run = client.server.RUNS.submit({"model": "x"}, boom)
    info = _wait(client, run.run_id)
    assert info["status"] == "error" and "kaput" in info["error"]
    assert client.get(f"/api/runs/{run.run_id}/results").status_code == 409


def test_cellfie_run_matches_the_library_and_scores_networks_on_gals(client, toy_model):
    import pandas as pd
    from mteapy.cellfie import calculate_CellFie_scores_context_aware, calculate_GAL

    expr = pd.read_csv(io.StringIO(EXPRESSION), sep="\t", index_col=0)
    conn = taskdb.connect(str(client.server.MODELS["toy-1"].db_path))
    routes = taskdb.load_task_list_routes(conn, "ToyTasks")
    expected, _ = calculate_CellFie_scores_context_aware(calculate_GAL(expr), routes, toy_model)

    run = _wait(client, _run(client, _upload(client), method="CellFie").json()["run_id"])
    assert run["status"] == "done"
    assert run["config"]["params"]["threshold_type"] == "local"
    [task] = client.get(f"/api/runs/{run['run_id']}/results").json()["tasks"]
    assert task["scores"] == pytest.approx(list(expected.loc["1"]))

    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    scored = client.get(base, params={"run_id": run["run_id"], "sample": "s1"}).json()
    assert scored["score"] == pytest.approx(expected.loc["1", "s1"])


def test_cellfie_global_threshold_changes_scores_and_bad_values_are_rejected(client):
    ds = _upload(client)
    local = _wait(client, _run(client, ds, method="CellFie").json()["run_id"])
    glob = _wait(client, _run(client, ds, method="CellFie", params={"threshold_type": "global"}).json()["run_id"])
    scores = lambda info: client.get(f"/api/runs/{info['run_id']}/results").json()["tasks"][0]["scores"]
    assert scores(local) != scores(glob)
    assert _run(client, ds, method="CellFie", params={"threshold_type": "sideways"}).status_code == 400
    assert _run(client, ds, method="CellFie", params={"aggregation": "min"}).status_code == 400


# ---------------------------------------------------------------------------
# saving and loading results
# ---------------------------------------------------------------------------

def _finished_run(client, **overrides):
    return _wait(client, _run(client, _upload(client), **overrides).json()["run_id"])


def test_export_import_round_trip_tas(client):
    run = _finished_run(client)
    scores = client.get(f"/api/runs/{run['run_id']}/results").json()["tasks"]
    exported = client.get(f"/api/runs/{run['run_id']}/export")
    assert exported.status_code == 200 and "attachment" in exported.headers["content-disposition"]
    bundle = exported.json()
    assert bundle["format"] == "mteapy-results" and bundle["signal"]["kind"] == "expression"
    assert bundle["model"]["key"] == "toy-1" and bundle["method"] == {"id": "TAS", "params": run["config"]["params"]}
    assert "g_tr" not in bundle["signal"]["genes"]       # a gene no route reaches is not embedded

    loaded = client.post("/api/runs/import", json=bundle)
    assert loaded.status_code == 201, loaded.text
    info = loaded.json()
    assert info["status"] == "done" and info["config"]["loaded"] and info["samples"] == ["s1", "s2"]
    assert client.get(f"/api/runs/{info['run_id']}/results").json()["tasks"] == scores
    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    for sample, expected in (("s1", 10.0), ("s2", 8.0)):
        assert client.get(base, params={"run_id": info["run_id"], "sample": sample}).json()["score"] == expected
    # the embedded expression is a usable dataset: re-running reproduces the saved scores
    again = _wait(client, _run(client, info["dataset_id"]).json()["run_id"])
    assert client.get(f"/api/runs/{again['run_id']}/results").json()["tasks"] == scores


def test_export_import_round_trip_cellfie_keeps_gals(client):
    run = _finished_run(client, method="CellFie")
    bundle = client.get(f"/api/runs/{run['run_id']}/export").json()
    assert bundle["signal"]["kind"] == "gene_activity_levels"
    info = client.post("/api/runs/import", json=bundle).json()
    assert info["dataset_id"] is None            # GALs depend on the whole dataset: not offered for re-running
    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    original = client.get(base, params={"run_id": run["run_id"], "sample": "s1"}).json()["score"]
    assert client.get(base, params={"run_id": info["run_id"], "sample": "s1"}).json()["score"] == pytest.approx(original)


def test_tsv_export(client):
    run = _finished_run(client)
    r = client.get(f"/api/runs/{run['run_id']}/export", params={"format": "tsv"})
    rows = [line.split("\t") for line in r.text.strip().split("\n")]
    assert rows[0] == ["task_id", "description", "n_routes", "s1", "s2"]
    assert rows[1][0] == "1" and rows[1][2] == "2" and [float(x) for x in rows[1][3:]] == [10.0, 8.0]
    assert client.get(f"/api/runs/{run['run_id']}/export", params={"format": "xml"}).status_code == 400
    assert client.get("/api/runs/nope/export").status_code == 404


def test_import_refuses_files_that_do_not_match_this_installation(client):
    run = _finished_run(client)
    good = client.get(f"/api/runs/{run['run_id']}/export").json()

    def attempt(mutate):
        import copy
        bundle = copy.deepcopy(good)
        mutate(bundle)
        return client.post("/api/runs/import", json=bundle)

    assert attempt(lambda b: b.update(format="other")).status_code == 400
    assert attempt(lambda b: b.update(format_version=99)).status_code == 400
    assert attempt(lambda b: b["model"].update(key="elsewhere")).status_code == 404
    r = attempt(lambda b: b["model"].update(sha256="0" * 64))
    assert r.status_code == 409 and "differs" in r.json()["detail"]
    r = attempt(lambda b: b["task_list"].update(routes_fingerprint="0" * 64))
    assert r.status_code == 409 and "routes" in r.json()["detail"]
    assert attempt(lambda b: b["method"]["params"].update(aggregation="sum")).status_code == 400
    assert attempt(lambda b: b["tasks"][0].update(task_id="zz")).status_code == 400
    assert attempt(lambda b: b["tasks"][0].update(n_routes=7)).status_code == 400
    assert attempt(lambda b: b["tasks"][0].update(scores=[1.0])).status_code == 400
    assert attempt(lambda b: b.pop("signal")).status_code == 400


# ---------------------------------------------------------------------------
# TIDE and input checks
# ---------------------------------------------------------------------------

DE = "geneID\tlog2FoldChange\tpvalue\tbaseMean\ng1\t2.0\t0.001\t50\ng2\t-1.5\t0.2\t40\ng3\t3.0\t0.01\t10\ng4\t-0.5\t0.9\t5\ng_tr\t1.0\t0.5\t7\n"


def _tide(client, text=DE, params=None, **kw):
    ds = _upload(client, text)
    body = {"lfc_col": "log2FoldChange", "n_permutations": 20, "random_seed": 3}
    body.update(params or {})
    return ds, _run(client, ds, method="TIDE", params=body, **kw)


def test_dataset_info_suggests_the_de_columns(client):
    info = client.get(f"/api/datasets/{_upload(client, DE)}").json()
    assert info["suggested"] == {"lfc_col": "log2FoldChange", "pvalue_col": "pvalue"}
    assert client.get(f"/api/datasets/{_upload(client)}").json()["suggested"] == {"lfc_col": None, "pvalue_col": None}


def test_tide_run_matches_the_library_and_reports_pvalues(client, toy_model):
    import pandas as pd
    from mteapy.tide import compute_TIDE

    ds, started = _tide(client)
    assert started.status_code == 202, started.text
    info = _wait(client, started.json()["run_id"])
    assert info["status"] == "done" and info["unit"] == "permutations" and info["done"] == info["total"] == 20
    results = client.get(f"/api/runs/{info['run_id']}/results").json()
    assert results["samples"] == ["log2FoldChange"]

    table = pd.read_csv(io.StringIO(DE), sep="\t", index_col=0)
    conn = taskdb.connect(str(client.server.MODELS["toy-1"].db_path))
    routes = taskdb.load_task_list_routes(conn, "ToyTasks")
    from mteapy.context_scoring import build_complex_cache
    cache = build_complex_cache(toy_model, {r for rs in routes.values() for x in rs.values() for r in x})
    expected = compute_TIDE(table, "log2FoldChange", None, toy_model, "absmax", 20, 1, False, 3,
                            mapping_strategy="context-aware", tasks_routes=routes, complex_cache=cache)
    [task] = results["tasks"]
    assert task["scores"] == pytest.approx([expected.loc[0, "score"]])
    assert task["pvalues"] == pytest.approx([expected.loc[0, "pvalue"]])
    assert info["warnings"] == []

    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    scored = client.get(base, params={"run_id": info["run_id"], "sample": "log2FoldChange"}).json()
    assert scored["has_data"] and scored["score"] == pytest.approx(expected.loc[0, "score"])


def test_tide_warns_when_the_fold_change_column_has_no_negative_values(client):
    all_positive = DE.replace("-1.5", "1.5").replace("-0.5", "0.5")
    ds, started = _tide(client, all_positive)
    assert started.status_code == 202
    [warning] = started.json()["warnings"]
    assert "no negative values" in warning and "expression" in warning
    checked = client.post("/api/runs/check", json={
        "model": "toy-1", "task_list": "ToyTasks", "dataset_id": ds, "method": "TIDE",
        "params": {"lfc_col": "baseMean"}}).json()
    assert checked["ok"] and "no negative values" in checked["warnings"][0]
    # a proper fold-change column is clean
    clean = client.post("/api/runs/check", json={
        "model": "toy-1", "task_list": "ToyTasks", "dataset_id": _upload(client, DE), "method": "TIDE",
        "params": {"lfc_col": "log2FoldChange"}}).json()
    assert clean == {"ok": True, "errors": [], "warnings": []}


def test_expression_methods_warn_about_negative_values_unless_absmax(client):
    ds = _upload(client, DE)           # a DE table has negative values: not expression
    for method in ("TAS", "CellFie"):
        checked = client.post("/api/runs/check", json={
            "model": "toy-1", "task_list": "ToyTasks", "dataset_id": ds, "method": method}).json()
        assert checked["ok"] and "negative values" in checked["warnings"][0], method
    signed = client.post("/api/runs/check", json={
        "model": "toy-1", "task_list": "ToyTasks", "dataset_id": ds, "method": "TAS",
        "params": {"or_func": "absmax"}}).json()
    assert signed["warnings"] == []
    assert client.post("/api/runs/check", json={
        "model": "toy-1", "task_list": "ToyTasks", "dataset_id": _upload(client), "method": "TAS"}
        ).json()["warnings"] == []


def test_tide_input_errors_are_reported_before_running(client):
    ds = _upload(client, DE)

    def check(**params):
        return client.post("/api/runs/check", json={
            "model": "toy-1", "task_list": "ToyTasks", "dataset_id": ds, "method": "TIDE", "params": params}).json()

    assert "not in the loaded table" in check(lfc_col="nope")["errors"][0]
    assert "p-value" in check(lfc_col="log2FoldChange", mask_lfc_values=True)["errors"][0]
    assert "outside [0, 1]" in check(lfc_col="log2FoldChange", pvalue_col="baseMean", mask_lfc_values=True)["errors"][0]
    assert "same" in check(lfc_col="pvalue", pvalue_col="pvalue")["errors"][0]
    assert "below" in check(lfc_col="log2FoldChange", pvalue_col="pvalue", mask_lfc_values=True, alpha=0.0001)["errors"][0]
    flat = _upload(client, "geneID\tl\ng1\t0\ng2\t0\n")
    r = client.post("/api/runs/check", json={"model": "toy-1", "task_list": "ToyTasks", "dataset_id": flat,
                                             "method": "TIDE", "params": {"lfc_col": "l"}}).json()
    assert not r["ok"] and "nothing to score" in r["errors"][0]
    # starting a run with errors is refused with the same reason
    _, started = _tide(client, params={"lfc_col": "nope"})
    assert started.status_code == 400 and "not in the loaded table" in started.json()["detail"]


def test_tide_masking_zeroes_nonsignificant_fold_changes(client):
    ds, started = _tide(client, params={"pvalue_col": "pvalue", "mask_lfc_values": True, "alpha": 0.05})
    info = _wait(client, started.json()["run_id"])
    signal = client.server.RUNS.get(info["run_id"]).result["signal"]["log2FoldChange"]
    assert signal.to_dict() == {"g1": 2.0, "g2": 0.0, "g3": 3.0, "g4": 0.0, "g_tr": 0.0}


def test_tide_export_import_keeps_pvalues(client):
    _, started = _tide(client)
    run = _wait(client, started.json()["run_id"])
    tsv = client.get(f"/api/runs/{run['run_id']}/export", params={"format": "tsv"}).text.strip().split("\n")
    assert tsv[0].split("\t") == ["task_id", "description", "n_routes", "log2FoldChange", "log2FoldChange_pvalue"]
    bundle = client.get(f"/api/runs/{run['run_id']}/export").json()
    assert bundle["signal"]["kind"] == "log_fold_change" and "pvalues" in bundle["tasks"][0]
    loaded = client.post("/api/runs/import", json=bundle).json()
    assert loaded["dataset_id"] is None
    again = client.get(f"/api/runs/{loaded['run_id']}/results").json()["tasks"]
    assert again == client.get(f"/api/runs/{run['run_id']}/results").json()["tasks"]
    bundle["tasks"][0]["pvalues"] = [0.1, 0.2, 0.3]
    assert client.post("/api/runs/import", json=bundle).status_code == 400


def test_a_tide_run_can_be_cancelled(client):
    _, started = _tide(client, params={"n_permutations": 1000000})
    run_id = started.json()["run_id"]
    time.sleep(0.5)
    assert client.delete(f"/api/runs/{run_id}").status_code == 200
    assert _wait(client, run_id, timeout=60)["status"] == "cancelled"


def test_missing_genes_are_excluded_by_default_and_warned_about(client):
    # g2 is not in the data. exclude: R2 is unknown, route R1+R2 is scored on R1 alone (10) and beats R3 (4);
    # zero: R2 counts as 0, route R1+R2 scores 0 and R3 wins.
    ds = _upload(client, "geneID\ts1\ng1\t10\ng3\t4\ng4\t1\ng_tr\t1\n")
    checked = client.post("/api/runs/check", json={"model": "toy-1", "task_list": "ToyTasks", "dataset_id": ds,
                                                   "method": "TAS", "params": {}}).json()
    assert any(w.startswith("ALERT: ") and "missing from the data" in w for w in checked["warnings"])

    excluded = _wait(client, _run(client, ds).json()["run_id"])
    zero = _wait(client, _run(client, ds, params={"missing_genes": "zero"}).json()["run_id"])
    scores = lambda info: client.get(f"/api/runs/{info['run_id']}/results").json()["tasks"][0]["scores"]
    assert scores(excluded) == [10.0] and scores(zero) == [4.0]
    assert excluded["config"]["params"]["missing_genes"] == "exclude"
    assert any("missing from the data" in w for w in excluded["warnings"])

    # the network view is scored the way the run was
    base = "/api/models/toy-1/task_lists/ToyTasks/tasks/1/network"
    shown = client.get(base, params={"run_id": excluded["run_id"], "sample": "s1"}).json()
    assert shown["score"] == 10.0
    [panel] = shown["panels"]
    r2 = next(n for n in panel["nodes"] if n.get("reaction_id") == "R2")
    assert r2["evidence"] == "no_data" and r2["gene_values"] == {"g2": None} and r2["complex_scores"] == [None]


# ------------------------------------------------------------------ results files written by the CLI

def _cli(monkeypatch, *argv):
    """Run `run-mtea` in-process with `argv`."""
    from mteapy.cmds import run_mtea
    monkeypatch.setattr(sys, "argv", ["run-mtea", *argv])
    monkeypatch.setattr(run_mtea, "check_ensemblid", lambda genes: True)    # the toy model's genes are not Ensembl ids
    run_mtea.main()


def _bundle_results(client, bundle):
    r = client.post("/api/runs/import", json=bundle)
    assert r.status_code == 201, r.text
    return r.json(), client.get(f"/api/runs/{r.json()['run_id']}/results").json()


@pytest.mark.parametrize("suffix", [".json", ".json.gz"])
def test_cli_tas_bundle_loads_in_the_visualizer(client, tmp_path, monkeypatch, suffix):
    from mteapy import results
    expr = tmp_path / "expr.tsv"
    expr.write_text(EXPRESSION)
    bundle_path = str(tmp_path / f"tas{suffix}")
    _cli(monkeypatch, "analyze", "TAS", str(expr), "-o", str(tmp_path / "out"), "--model", "toy-1",
         "--task-list", "ToyTasks", "--mapping-strategy", "context-aware", "--bundle", bundle_path)
    bundle = results.read_bundle(bundle_path)
    assert bundle["format"] == "mteapy-results" and bundle["model"]["key"] == "toy-1"
    assert bundle["method"]["id"] == "TAS" and bundle["source"]["command"].startswith("run-mtea")
    if suffix.endswith(".gz"):
        assert open(bundle_path, "rb").read(2) == b"\x1f\x8b"

    info, loaded = _bundle_results(client, bundle)
    assert info["config"]["method"] == "TAS" and loaded["samples"] == ["s1", "s2"]
    assert info["config"]["loaded"] and info["config"]["source"]["command"].startswith("run-mtea")
    tsv = pd.read_csv(tmp_path / "out" / "tas_scores.tsv", sep="\t").set_index("task_id")
    assert (tmp_path / "out" / "tas_unambiguous.tsv").exists()      # always written next to tas_complete.tsv
    assert "complete_ties allow" in (tmp_path / "out" / "mteapy_params.txt").read_text()
    for task in loaded["tasks"]:
        assert task["scores"] == pytest.approx([tsv.loc[int(task["task_id"]) if tsv.index.dtype != object
                                                          else task["task_id"], s] for s in loaded["samples"]])
    # the network of the loaded run can be drawn
    r = client.get(f"/api/models/toy-1/task_lists/ToyTasks/tasks/1/network?run_id={info['run_id']}&sample=s1")
    assert r.status_code == 200 and r.json()["has_data"]


def test_cli_tide_bundle_keeps_the_pvalues(client, tmp_path, monkeypatch):
    from mteapy import results
    dea = tmp_path / "dea.tsv"
    dea.write_text("gene_id\tlog2FoldChange\tpvalue\ng1\t2.0\t0.001\ng2\t1.5\t0.01\ng3\t-1.0\t0.02\ng4\t0.5\t0.4\ng_tr\t0.1\t0.9\n")
    bundle_path = str(tmp_path / "tide.json.gz")
    _cli(monkeypatch, "analyze", "TIDE", str(dea), "-o", str(tmp_path / "tide.tsv"), "--model", "toy-1",
         "--task-list", "ToyTasks", "--mapping-strategy", "context-aware", "-n", "20", "--random_seed", "1",
         "--bundle", bundle_path)
    info, loaded = _bundle_results(client, results.read_bundle(bundle_path))
    assert info["config"]["method"] == "TIDE"
    assert all(len(t["pvalues"]) == 1 for t in loaded["tasks"])
    tsv = pd.read_csv(tmp_path / "tide.tsv", sep="\t").set_index("task_id")
    for t in loaded["tasks"]:
        assert t["pvalues"][0] == pytest.approx(tsv.loc[int(t["task_id"]), "TIDE_pvalue"])
        assert t["scores"][0] == pytest.approx(tsv.loc[int(t["task_id"]), "TIDE_score"])


def test_bundle_needs_context_aware_scoring(client, tmp_path, monkeypatch, capsys):
    expr = tmp_path / "expr.tsv"
    expr.write_text(EXPRESSION)
    with pytest.raises(SystemExit):
        _cli(monkeypatch, "analyze", "TAS", str(expr), "-o", str(tmp_path / "out"), "--bundle", str(tmp_path / "x.json"))
    assert "context-aware" in capsys.readouterr().out
    assert not (tmp_path / "x.json").exists()


def test_a_server_export_and_a_cli_bundle_have_the_same_shape(client, tmp_path, monkeypatch):
    """The two writers share `mteapy.results`: same keys, same signal, same scores for the same data."""
    from mteapy import results
    expr = tmp_path / "expr.tsv"
    expr.write_text(EXPRESSION)
    path = str(tmp_path / "cli.json")
    _cli(monkeypatch, "analyze", "TAS", str(expr), "-o", str(tmp_path / "out"), "--model", "toy-1",
         "--task-list", "ToyTasks", "--mapping-strategy", "context-aware", "--bundle", path)
    cli = results.read_bundle(path)
    run_id = _run(client, _upload(client)).json()["run_id"]
    _wait(client, run_id)
    web = client.get(f"/api/runs/{run_id}/export").json()
    assert set(cli) - {"source"} == set(web)
    assert cli["tasks"] == web["tasks"] and cli["signal"] == web["signal"]
    assert cli["task_list"] == web["task_list"] and cli["model"] == web["model"]
