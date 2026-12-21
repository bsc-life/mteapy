"""The extended output: every tied winning route and every winning complex, from the same pass as the scores."""

import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from mteapy.cmds.run_mtea import _read_id_list, _restrict_tas
from mteapy.context_scoring import (
    REACTION_EVIDENCE_CODES,
    ReactionEvidence,
    assess_reaction,
    compute_TAS,
    flexible_reactions,
    routes_fingerprint,
    score_tasks_report,
)
from mteapy.parser import mtea_parser


def cache(**reactions):
    return {rid: tuple(tuple(c.split("+")) for c in cs) if cs else () for rid, cs in reactions.items()}


CC = cache(R1=["A+L", "B+L"], R2=["C"], R3=["D", "E"], R4=[])
ROUTES = {"t1": {1: frozenset({"R1", "R2"}), 2: frozenset({"R3"}), 3: frozenset({"R3", "R4"})},
          "t2": {7: frozenset({"R2"})}}
EXPR = pd.DataFrame({"s1": {"A": 5, "B": 6, "L": 1, "C": 4, "D": 2, "E": 2},
                     "s2": {"A": 1, "B": 0, "L": 1, "C": 0, "D": 0, "E": 9},
                     "s3": {"A": 3, "B": 3, "L": 9, "C": 1, "D": 1, "E": 5}})


@pytest.fixture
def report(toy_model):
    return score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True)


def cell(offsets, flat, row, col, n_cols):
    k = row * n_cols + col
    return tuple(flat[offsets[k]:offsets[k + 1]].tolist())


def test_tied_route_ids_are_exactly_the_winners_frame(report):
    ext, n = report["extended"], EXPR.shape[1]
    for i, task in enumerate(ext["tasks"]):
        for j, sample in enumerate(ext["samples"]):
            assert cell(ext["tied_offsets"], ext["tied_route_ids"], i, j, n) == tuple(report["winners"].loc[task, sample])
    assert report["tied"].values.any()                      # the case really has ties


def test_route_to_reaction_mapping_and_fingerprint(report):
    ext = report["extended"]
    seen = {}
    for k in range(len(ext["route_id"])):
        members = ext["route_rxn_index"][ext["route_rxn_offsets"][k]:ext["route_rxn_offsets"][k + 1]]
        seen[(ext["tasks"][ext["route_task"][k]], int(ext["route_id"][k]))] = frozenset(
            ext["route_reactions"][i] for i in members)
    assert seen == {(t, rid): rs for t, routes in ROUTES.items() for rid, rs in routes.items()}
    assert ext["routes_sha256"] == routes_fingerprint(ROUTES)
    assert routes_fingerprint(ROUTES) != routes_fingerprint({"t1": ROUTES["t1"]})


def test_winning_complexes_match_assess_reaction(report):
    ext, n = report["extended"], EXPR.shape[1]
    genes = {s: EXPR[s].to_dict() for s in EXPR.columns}
    for i, rid in enumerate(ext["cx_reactions"]):
        complexes = CC[rid]
        assert tuple(ext["cx_complex_genes"][ext["cx_complex_offsets"][i]:ext["cx_complex_offsets"][i + 1]]) == tuple(
            ";".join(c) for c in complexes)
        for j, sample in enumerate(ext["samples"]):
            a = assess_reaction(rid, complexes, genes[sample])
            assert ext["cx_evidence"][i, j] == REACTION_EVIDENCE_CODES[a.evidence]
            winners = cell(ext["cx_win_offsets"], ext["cx_win_index"], i, j, n)
            assert winners == tuple(sorted(complexes.index(c) for c in a.winning_complexes))
    # one supported, one ambiguous, one without evidence, one without GPR are all there
    assert {ReactionEvidence.SUPPORTED, ReactionEvidence.AMBIGUOUS, ReactionEvidence.NO_EVIDENCE,
            ReactionEvidence.NO_GPR} <= {e for e, c in REACTION_EVIDENCE_CODES.items() if (ext["cx_evidence"] == c).any()}


def test_scores_are_identical_with_and_without_the_extended_output(toy_model):
    plain = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC)
    for n_cpus in (1, 2):
        with_ext = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True, evidence=True, n_cpus=n_cpus)
        for key in plain:
            pd.testing.assert_frame_equal(plain[key], with_ext[key])
    ev = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, evidence=True)["evidence"]["arrays"]
    both = with_ext["evidence"]["arrays"]
    assert all((ev[k] == both[k]).all() for k in ev)


def test_extended_is_the_same_for_any_number_of_cpus(toy_model):
    one = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True)["extended"]
    two = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True, n_cpus=2)["extended"]
    for key, value in one.items():
        assert np.array_equal(value, two[key]), key


def test_flexible_reactions_and_the_reaction_restriction(toy_model):
    assert flexible_reactions(ROUTES, CC) == {"R1", "R3"}
    ext = score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True,
                             extended_reactions=flexible_reactions(ROUTES, CC))["extended"]
    assert list(ext["cx_reactions"]) == ["R1", "R3"] and ext["cx_evidence"].shape == (2, 3)
    assert list(ext["route_reactions"]) == ["R1", "R2", "R3", "R4"]      # the route mapping keeps every reaction
    with pytest.raises(ValueError, match="not in any route"):
        score_tasks_report(ROUTES, toy_model, EXPR, complex_cache=CC, extended=True, extended_reactions={"nope"})


def test_compute_tas_writes_a_loadable_npz_and_classic_is_refused(toy_model, tmp_path):
    path = tmp_path / "ext.npz"
    scores, _ = compute_TAS(EXPR, None, toy_model, mapping_strategy="context-aware", tasks_routes=ROUTES,
                            extended_output=str(path), provenance={"routes_fingerprint": "abc"})
    loaded = np.load(path, allow_pickle=False)
    assert json.loads(str(loaded["params"]))["routes_fingerprint"] == "abc"
    assert json.loads(str(loaded["cx_evidence_codes"]))["supported"] == 3
    assert str(loaded["routes_sha256"]) == routes_fingerprint(ROUTES)
    plain, _ = compute_TAS(EXPR, None, toy_model, mapping_strategy="context-aware", tasks_routes=ROUTES)
    pd.testing.assert_frame_equal(scores, plain)
    with pytest.raises(ValueError, match="context-aware"):
        compute_TAS(EXPR, pd.DataFrame({"t": [True]}, index=["R1"]), toy_model, extended_output=str(path))


def test_samples_and_tasks_files_keep_the_scores_of_a_full_run(toy_model, tmp_path):
    (tmp_path / "s.txt").write_text("# a comment\ns3\ns1\n\n")
    (tmp_path / "t.txt").write_text("t2\tignored text\n")
    assert _read_id_list(str(tmp_path / "s.txt")) == ["s3", "s1"]
    args = SimpleNamespace(samples=str(tmp_path / "s.txt"), tasks=str(tmp_path / "t.txt"))
    expr, _, routes = _restrict_tas(args, EXPR, None, ROUTES)
    assert list(expr.columns) == ["s1", "s3"] and list(routes) == ["t2"]       # file order does not matter
    full, _ = compute_TAS(EXPR, None, toy_model, mapping_strategy="context-aware", tasks_routes=ROUTES)
    part, _ = compute_TAS(expr, None, toy_model, mapping_strategy="context-aware", tasks_routes=routes)
    pd.testing.assert_frame_equal(part, full.loc[["t2"], ["s1", "s3"]])
    for bad in (SimpleNamespace(samples=str(tmp_path / "t.txt"), tasks=None),
                SimpleNamespace(samples=None, tasks=str(tmp_path / "s.txt"))):
        with pytest.raises(ValueError, match="not"):
            _restrict_tas(bad, EXPR, None, ROUTES)


def test_cli_options_exist_with_safe_defaults():
    args = mtea_parser().parse_args(["analyze", "TAS", "x.tsv"])
    assert (args.extended_output, args.only_flexible, args.samples, args.tasks) == (None, False, None, None)
    args = mtea_parser().parse_args(["analyze", "TAS", "x.tsv", "--extended_output", "e.npz", "--only_flexible",
                                     "--samples", "s.txt", "--tasks", "t.txt"])
    assert (args.extended_output, args.only_flexible, args.samples, args.tasks) == ("e.npz", True, "s.txt", "t.txt")
