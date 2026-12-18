"""Evidence counts, route-ranking schemes, ties that do not make a task incomplete, OR as a sum, and the
expression scale. Reactions are described by hand (`complex_cache`) so each case is exactly what it says."""

import json

import numpy as np
import pandas as pd
import pytest

from mteapy.cellfie import compute_CellFie
from mteapy.context_scoring import (
    EVIDENCE_FIELDS,
    ReactionEvidence,
    assess_reaction,
    compute_TAS,
    parse_route_ranking,
    score_task,
    score_tasks_report,
    write_evidence_npz,
)
from mteapy.parser import mtea_parser
from mteapy.utils import from_scale, to_scale


def cache(**reactions):
    """`{reaction: complexes}`; a complex is written as "A+B" (AND), several as a list (OR)."""
    return {rid: tuple(tuple(c.split("+")) for c in cs) if cs else () for rid, cs in reactions.items()}


# ---------------------------------------------------------------------------
# ties between complexes do not make a task incomplete (opt-in)
# ---------------------------------------------------------------------------

def test_complexes_sharing_the_limiting_subunit_are_ambiguous_and_the_task_is_complete_with_ties():
    cc = cache(R1=["A+L", "B+L"], R2=["C"])
    genes = {"A": 5.0, "B": 6.0, "L": 1.0, "C": 4.0}       # both complexes score 1 (the shared subunit L limits)
    report = score_task({1: frozenset({"R1", "R2"})}, cc, genes, task_id="t")
    assert report.routes[1].reactions["R1"].evidence == ReactionEvidence.AMBIGUOUS
    assert report.score == 1.0
    assert not report.is_complete                     # strict (default): unchanged
    assert report.is_complete_with_ties               # the score is well defined; only the complex is not
    assert report.routes[1].reactions["R1"].score == 1.0


def test_no_evidence_still_makes_a_route_incomplete_with_ties_allowed():
    cc = cache(R1=["A+L", "B+L"], R2=["C"])
    report = score_task({1: frozenset({"R1", "R2"})}, cc, {"A": 5.0, "B": 6.0, "L": 1.0, "C": 0.0}, task_id="t")
    assert not report.is_complete_with_ties


def test_complete_ties_option_changes_only_the_complete_matrix(toy_model):
    routes = {"t": {1: frozenset({"R1"})}}
    expr = pd.DataFrame({"s": {"g1": 3.0}})
    # R1 has the single gene g1: SUPPORTED either way
    strict = score_tasks_report(routes, toy_model, expr, complete_ties="strict")
    allowed = score_tasks_report(routes, toy_model, expr)
    pd.testing.assert_frame_equal(strict["scores"], allowed["scores"])
    toy_model.reactions.R1.gene_reaction_rule = "(g1 and gL) or (g2 and gL)"
    expr = pd.DataFrame({"s": {"g1": 3.0, "g2": 3.0, "gL": 1.0}})
    strict = score_tasks_report(routes, toy_model, expr, complete_ties="strict")
    allowed = score_tasks_report(routes, toy_model, expr)          # "allow" is the default
    assert not strict["complete"].loc["t", "s"] and allowed["complete"].loc["t", "s"]
    pd.testing.assert_frame_equal(strict["scores"], allowed["scores"])
    # the strict flag does not depend on the option
    pd.testing.assert_frame_equal(strict["unambiguous"], allowed["unambiguous"])
    pd.testing.assert_frame_equal(strict["unambiguous"], strict["complete"])
    assert not allowed["unambiguous"].loc["t", "s"]
    with pytest.raises(ValueError, match="complete_ties"):
        score_tasks_report(routes, toy_model, expr, complete_ties="maybe")


# ---------------------------------------------------------------------------
# counts
# ---------------------------------------------------------------------------

def test_counts_split_a_route_by_evidence_and_threshold():
    cc = cache(R1=["A"], R2=["B"], R3=["C"], R4=["D"], R5=[], R6=["A+L", "B+L"])
    genes = {"A": 5.0, "B": 0.5, "C": 0.0, "L": 2.0, "A2": 1}                     # D has no data
    report = score_task({1: frozenset({f"R{i}" for i in range(1, 7)})}, cc, genes, missing_genes="exclude")
    route = report.routes[1]
    # R1 5 (above 1), R2 0.5 (below), R3 0 (zero), R4 nodata, R5 no gpr, R6 min(5,2)=2 / min(.5,2)=.5 -> 2 (above)
    assert route.counts(threshold=1.0) == (5, 2, 1, 1, 1)
    assert route.counts(threshold=None) == (5, 3, 0, 1, 1)         # without a threshold every positive score is above
    assert route.counts(threshold=1.0, only=frozenset({"R1", "R2"})) == (2, 1, 1, 0, 0)
    assert route.coverage(1.0) == pytest.approx(2 / 4)             # nodata is neither for nor against


def test_evidence_output_matches_score_task_cell_by_cell(toy_model, tmp_path):
    toy_model.reactions.R1.gene_reaction_rule = "(g1 and gL) or (g2 and gL)"
    routes = {"ac": {1: frozenset({"R3"}), 2: frozenset({"R1", "R2"})}, "ad": {3: frozenset({"R4"})}}
    expr = pd.DataFrame({"s1": {"g1": 4.0, "g2": 4.0, "gL": 3.0, "g3": 1.0, "g4": 5.0},
                         "s2": {"g1": 1.0, "g2": 1.0, "gL": 1.0, "g3": 8.0, "g4": 0.0}})
    report = score_tasks_report(routes, toy_model, expr, expression_threshold=2.0, evidence=True)
    ev = report["evidence"]
    assert ev["tasks"] == ["ac", "ad"] and ev["samples"] == ["s1", "s2"]
    assert set(ev["arrays"]) == set(EVIDENCE_FIELDS)
    a = ev["arrays"]
    # task ac, sample s1: route 2 (R1: tie of two complexes limited by gL=3 -> 3; R2: g2=4) wins with min 3
    assert (a["chosen_route"][0, 0], a["win_n_gpr"][0, 0], a["win_n_above"][0, 0]) == (2, 2, 2)
    assert a["n_ambiguous"][0, 0] == 1 and a["complete_strict"][0, 0] == 0 and a["complete_ties"][0, 0] == 1
    assert a["core_n_gpr"][0, 0] == 0 and ev["core_size"][0] == 0      # the two routes share no reaction
    # sample s2: route 1 (R3, 8) wins; route 2 has scores 1 -> below the threshold
    assert (a["chosen_route"][0, 1], a["win_n_above"][0, 1]) == (1, 1)
    assert a["cov_max"][0, 1] == pytest.approx(1.0) and a["cov_route"][0, 1] == 1
    # task ad, sample s2: g4 = 0 -> no evidence
    assert (a["win_n_zero"][1, 1], a["complete_strict"][1, 1], a["complete_ties"][1, 1]) == (1, 0, 0)
    assert ev["core_size"][1] == 1 and a["core_n_zero"][1, 1] == 1

    path = tmp_path / "evidence.npz"
    write_evidence_npz(str(path), ev, {"route_ranking": "maxmin"})
    loaded = np.load(path, allow_pickle=False)
    assert list(loaded["tasks"]) == ["ac", "ad"] and loaded["win_n_gpr"].shape == (2, 2)
    assert json.loads(str(loaded["params"]))["route_ranking"] == "maxmin"


def test_evidence_and_options_never_change_the_scores(toy_model):
    routes = {"ac": {1: frozenset({"R3"}), 2: frozenset({"R1", "R2"})}, "ad": {3: frozenset({"R4"})}}
    expr = pd.DataFrame({"s1": {"g1": 10, "g2": 10, "g3": 1, "g4": 5, "g_tr": 7},
                         "s2": {"g1": 1, "g2": 1, "g3": 8, "g4": 0, "g_tr": 7}}).astype(float)
    base = score_tasks_report(routes, toy_model, expr)
    for n_cpus in (1, 2):
        full = score_tasks_report(routes, toy_model, expr, expression_threshold=2.0, evidence=True, n_cpus=n_cpus,
                                  expression_scale="linear", route_ranking="maxmin", complete_ties="strict")
        for key in base:
            pd.testing.assert_frame_equal(base[key], full[key])
    again = score_tasks_report(routes, toy_model, expr, expression_threshold=2.0, evidence=True, n_cpus=2)
    one = score_tasks_report(routes, toy_model, expr, expression_threshold=2.0, evidence=True, n_cpus=1)
    for name in EVIDENCE_FIELDS:
        np.testing.assert_array_equal(again["evidence"]["arrays"][name], one["evidence"]["arrays"][name])


# ---------------------------------------------------------------------------
# route ranking
# ---------------------------------------------------------------------------

def _two_disagreeing_routes():
    # route A: three strong reactions and one weak one (weakest link 0.5, 3/4 above the threshold)
    # route B: two moderate reactions, one just under the threshold (weakest link 0.9, 1/2 above)
    cc = cache(a1=["g10"], a2=["g10"], a3=["g10"], a4=["g05"], b1=["g2"], b2=["g09"])
    genes = {"g10": 10.0, "g05": 0.5, "g2": 2.0, "g09": 0.9}
    routes = {"A": frozenset({"a1", "a2", "a3", "a4"}), "B": frozenset({"b1", "b2"})}
    return routes, cc, genes


def test_maxmin_and_coverage_can_disagree():
    routes, cc, genes = _two_disagreeing_routes()
    routes = {1: routes["A"], 2: routes["B"]}
    maxmin = score_task(routes, cc, genes, expression_threshold=1.0)
    assert maxmin.winning_route_ids == (2,) and maxmin.score == pytest.approx(0.9)
    coverage = score_task(routes, cc, genes, expression_threshold=1.0, route_ranking="coverage")
    assert coverage.winning_route_ids == (1,) and coverage.score == pytest.approx(0.5)   # the score is the chosen route's
    assert coverage.chosen_route_id == 1 and coverage.n_tied_routes == 1


def test_one_weak_reaction_among_many_strong_ones_costs_coverage_not_the_route():
    routes, cc, genes = _two_disagreeing_routes()
    report = score_task({1: routes["A"]}, cc, genes, expression_threshold=1.0)
    assert report.routes[1].counts(1.0) == (4, 3, 1, 0, 0)
    assert report.routes[1].coverage(1.0) == 0.75 and report.score == 0.5


def test_ranking_needs_a_threshold_when_it_uses_one():
    routes, cc, genes = _two_disagreeing_routes()
    for scheme in ("coverage", "knee", "lexi:core,maxmin"):
        with pytest.raises(ValueError, match="threshold"):
            score_task({1: routes["A"], 2: routes["B"]}, cc, genes, route_ranking=scheme)
    # these do not need one
    score_task({1: routes["A"], 2: routes["B"]}, cc, genes, route_ranking="lexi:maxmin,short")


def test_lexicographic_ranking_and_deterministic_tie_break():
    cc = cache(r1=["g"], r2=["g"], r3=["g"], r4=["g"])
    routes = {5: frozenset({"r1", "r2"}), 3: frozenset({"r3", "r4"}), 9: frozenset({"r1"})}
    genes = {"g": 4.0}
    # all three routes score 4; "short" prefers the one-reaction route
    assert score_task(routes, cc, genes, route_ranking="lexi:maxmin,short").winning_route_ids == (9,)
    # a full tie is broken by the smallest route id, and the size of the tie is reported
    full_tie = score_task({5: routes[5], 3: routes[3]}, cc, genes, route_ranking="lexi:maxmin")
    assert full_tie.winning_route_ids == (3,) and full_tie.n_tied_routes == 2
    # the default keeps every tied route as a winner and still names one to report counts for
    default = score_task({5: routes[5], 3: routes[3]}, cc, genes)
    assert default.winning_route_ids == (3, 5) and default.is_tied
    assert default.chosen_route_id == 3 and default.n_tied_routes == 2


def test_core_criterion_counts_the_reactions_every_route_shares():
    cc = cache(c1=["g1"], x=["g1"], y=["g1"], z=["g1"])
    routes = {1: frozenset({"c1", "x"}), 2: frozenset({"c1", "y", "z"})}
    genes = {"g1": 3.0}
    ranked = score_task(routes, cc, genes, expression_threshold=1.0, route_ranking="lexi:core,short")
    assert ranked.winning_route_ids == (1,)           # equal on the core (c1), then the shorter route


def _routes_from_values(**route_values):
    """`{route: [reaction scores]}` -> (routes, complex_cache, genes), one single-gene reaction per score."""
    cc, genes, routes = {}, {}, {}
    for number, (name, values) in enumerate(route_values.items(), start=1):
        reactions = []
        for k, value in enumerate(values):
            rid = f"{name}{k}"
            cc[rid] = ((f"g_{rid}",),)
            genes[f"g_{rid}"] = value
            reactions.append(rid)
        routes[number] = frozenset(reactions)
    return routes, cc, genes


def test_knee_picks_the_elbow_of_the_pareto_front():
    # threshold 10. (score, coverage): route 1 (1, 0.9), route 2 (4, 0.6), route 3 (8, 0.2): all on the front,
    # the middle one bulges above the line between the ends; route 4 (0.5, 0.1) is dominated.
    routes, cc, genes = _routes_from_values(
        a=[1.0] + [20.0] * 9, b=[4.0] * 4 + [20.0] * 6, c=[8.0] * 8 + [20.0] * 2, d=[0.5])
    knee = score_task(routes, cc, genes, expression_threshold=10.0, route_ranking="knee")
    maxmin = score_task(routes, cc, genes, expression_threshold=10.0)
    assert not knee.ranking_fallback and knee.chosen_route_id == 2 and knee.score == 4.0
    assert maxmin.winning_route_ids == (3,)            # the knee is a different answer than the highest score


def test_knee_falls_back_to_maxmin_when_the_front_is_too_short():
    routes, cc, genes = _two_disagreeing_routes()
    two = {1: routes["A"], 2: routes["B"]}
    knee = score_task(two, cc, genes, expression_threshold=1.0, route_ranking="knee")
    maxmin = score_task(two, cc, genes, expression_threshold=1.0)
    assert knee.ranking_fallback
    assert knee.winning_route_ids == maxmin.winning_route_ids and knee.score == maxmin.score


@pytest.mark.parametrize("scheme", ["lexi:", "lexi:maxmin,nope", "median", "knee,coverage"])
def test_unknown_ranking_is_rejected(scheme):
    with pytest.raises(ValueError, match="route_ranking"):
        parse_route_ranking(scheme)


def test_ranking_is_not_available_for_signed_signals(toy_model):
    routes = {"t": {1: frozenset({"R1"})}}
    expr = pd.DataFrame({"s": {"g1": -2.0}})
    with pytest.raises(ValueError, match="absmax"):
        score_tasks_report(routes, toy_model, expr, or_func="absmax", expression_threshold=1.0)


# ---------------------------------------------------------------------------
# OR as a sum, expression scale
# ---------------------------------------------------------------------------

def test_sum_adds_the_alternative_complexes_in_linear_units():
    complexes = (("A",), ("B",))
    linear = assess_reaction("R", complexes, {"A": 3.0, "B": 4.0}, or_func="sum")
    assert linear.score == 7.0
    assert linear.evidence == ReactionEvidence.SUPPORTED and linear.winning_complexes == (("B",),)   # B leads
    # on a log2(1+x) scale: 3 and 4 TPM are 2 and log2(5); their sum 7 TPM is log2(8) = 3
    scaled = assess_reaction("R", complexes, {"A": 2.0, "B": float(to_scale(4.0, "log2p1"))}, or_func="sum",
                             expression_scale="log2p1")
    assert scaled.score == pytest.approx(3.0)
    # equal complexes still tie for "which complex": ambiguous, with the pooled score
    tie = assess_reaction("R", complexes, {"A": 3.0, "B": 3.0}, or_func="sum")
    assert tie.score == 6.0 and tie.evidence == ReactionEvidence.AMBIGUOUS


def test_sum_of_silent_complexes_is_no_evidence_and_and_is_still_min():
    assert assess_reaction("R", (("A",), ("B",)), {"A": 0.0, "B": 0.0}, or_func="sum").evidence == ReactionEvidence.NO_EVIDENCE
    assert assess_reaction("R", (("A", "B"), ("C",)), {"A": 5.0, "B": 1.0, "C": 2.0}, or_func="sum").score == 3.0


def test_scale_round_trip_and_zero():
    x = np.array([0.0, 1.0, 3.0, 99.0])
    for scale in ("log2p1", "log10p1"):
        assert to_scale(0.0, scale) == 0.0
        np.testing.assert_allclose(from_scale(to_scale(x, scale), scale), x, atol=1e-12)
    assert to_scale(1.0, "log2p1") == pytest.approx(1.0)
    assert to_scale(x, "linear") is x
    with pytest.raises(ValueError, match="negative"):
        to_scale(np.array([-1.0, 2.0]), "log2p1")
    with pytest.raises(ValueError, match="expression_scale"):
        to_scale(x, "ln")


def test_tas_on_a_log_scale_scores_the_transformed_expression(toy_model):
    routes = {"ac": {1: frozenset({"R3"}), 2: frozenset({"R1", "R2"})}}
    expr = pd.DataFrame({"s1": {"g1": 10.0, "g2": 10.0, "g3": 1.0}, "s2": {"g1": 1.0, "g2": 1.0, "g3": 0.0}})
    linear, _ = compute_TAS(expr, None, toy_model, mapping_strategy="context-aware", tasks_routes=routes)
    log2, _ = compute_TAS(expr, None, toy_model, mapping_strategy="context-aware", tasks_routes=routes,
                          expression_scale="log2p1")
    np.testing.assert_allclose(log2.to_numpy(), np.log2(1 + linear.to_numpy()))
    assert log2.loc["ac", "s2"] == pytest.approx(1.0) and (log2 >= 0).all().all()      # monotone, zero stays zero
    assert compute_TAS(expr, None, toy_model, mapping_strategy="context-aware", tasks_routes=routes,
                       expression_scale="linear")[0].equals(linear)


def test_cellfie_scale_changes_the_thresholds_and_is_incompatible_with_log_input(toy_model):
    routes = {"ac": {1: frozenset({"R3"}), 2: frozenset({"R1", "R2"})}}
    rng = np.random.default_rng(0)
    expr = pd.DataFrame(rng.uniform(0, 50, (4, 6)), index=["g1", "g2", "g3", "g4"], columns=list("abcdef"))
    kw = dict(task_structure=None, model=toy_model, mapping_strategy="context-aware", tasks_routes=routes)
    linear = compute_CellFie(expr, **kw)[0]
    assert compute_CellFie(expr, expression_scale="linear", **kw)[0].equals(linear)
    assert not np.allclose(compute_CellFie(expr, expression_scale="log2p1", **kw)[0].to_numpy(), linear.to_numpy())
    with pytest.raises(ValueError, match="log_transformed"):
        compute_CellFie(expr, expression_scale="log2p1", log_transformed=True, **kw)


# ---------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------

def test_cli_has_the_new_options_with_unchanged_defaults():
    args = mtea_parser().parse_args(["analyze", "TAS", "x.tsv"])
    assert (args.expression_scale, args.expression_threshold, args.route_ranking, args.complete_ties,
            args.evidence_output, args.or_func) == ("linear", None, "maxmin", "allow", None, "max")
    args = mtea_parser().parse_args(["analyze", "TAS", "x.tsv", "--or_func", "sum", "--expression_scale", "log2p1",
                                     "--expression_threshold", "1", "--route_ranking", "lexi:coverage,maxmin",
                                     "--complete_ties", "allow", "--evidence_output", "e.npz"])
    assert (args.or_func, args.expression_scale, args.expression_threshold, args.route_ranking, args.complete_ties,
            args.evidence_output) == ("sum", "log2p1", 1.0, "lexi:coverage,maxmin", "allow", "e.npz")
    assert mtea_parser().parse_args(["analyze", "CellFie", "x.tsv", "--expression_scale", "log10p1"]).expression_scale == "log10p1"
    with pytest.raises(SystemExit):
        mtea_parser().parse_args(["analyze", "TAS", "x.tsv", "--expression_scale", "ln"])
