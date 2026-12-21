"""Two-dimensional ("context-aware") task-activity scoring.

CellFie/TIDE-style scoring collapses a task to a single reaction set (via
one pFBA solve) and each reaction's GPR to a single flattened number (via
`mteapy.utils.map_gpr`). This module scores both dimensions of degeneracy
that approach discards:

- **Topology**: a task can admit several, equally optimal *routes* (distinct
  reaction sets -- see `mteapy.enumeration`/`mteapy.taskdb`). Which one
  actually matches a sample's biology is itself a question, not a given.
- **Regulation**: within one reaction, its GPR can itself offer several
  candidate enzyme complexes (`mteapy.complexes.get_enzymes`) -- which one a
  sample's expression actually supports is a second, independent question.

Pipeline per (task, sample):

1. For each of the task's candidate routes, and each reaction in it,
   decompose the reaction's GPR into candidate complexes.
2. Score each complex as the min of its member genes' expression (an AND
   requirement), and take a reaction's score as the max across its own
   candidate complexes (an OR choice) -- together this reproduces exactly
   what `map_gpr` would compute for that reaction alone, while also
   recording *which* complex achieved the max (or why none did -- see
   `ReactionEvidence` below), which `map_gpr` discards entirely.
3. Aggregate a route's score from its reactions' scores: "min" (default,
   the strict weakest-link choice this project's own route-tie analysis
   validated for the CellFie-style expression case), "median" (a more
   permissive alternative that analysis also tried, but found far too
   tie-insensitive to trust alone), or "mean" (matches the published
   TIDE/TIDE-essential methodology this package also implements directly --
   use this one when comparing against or reproducing TIDE results).
4. A task's winning route(s) for that sample are whichever are tied for
   the top score. Ties are returned explicitly, never silently broken:
   this project found that a naive `max(dict, key=dict.get)` on tied
   scores systematically (and invisibly) favoured whichever route
   happened to be enumerated first -- see `tied_argmax` below.

Every call returns a full report, not just a number: `score_task` gives a
`TaskActivityReport` covering *every* candidate route (not only the
winner), and every reaction within each route keeps its full per-complex
score breakdown and an explicit `ReactionEvidence` classification -- a
score of exactly 0 for a reaction that has no GPR at all (a transporter by
diffusion, a spontaneous reaction) means something categorically different
from a score of 0 for a reaction with real candidate complexes that
happen to show no expression support anywhere, and this report keeps that
distinction visible rather than collapsing both to a bare "0.0".
"""

from __future__ import annotations

import math
import multiprocessing
import statistics
from dataclasses import dataclass, field
from enum import Enum

import numpy as np
import pandas as pd
from cobra.core import Model

from mteapy.complexes import get_enzymes
from mteapy.utils import check_expression_scale, check_missing_genes, from_scale, known_value, to_scale

_SUPPORTED_AGGREGATIONS = ("min", "median", "mean")

Complex = tuple[str, ...]


class ReactionEvidence(Enum):
    """How well-supported one reaction's score is, for one sample."""

    NO_GPR = "no_gpr"
    """The reaction has no gene association at all (diffusion, a spontaneous
    reaction, or simply un-annotated). There is nothing to evaluate -- this
    is not evidence of absence, it's absence of a gene-level control point."""

    NO_EVIDENCE = "no_evidence"
    """The reaction has one or more candidate complexes, but every one of
    them scored exactly 0 against this sample's expression: real genes are
    annotated, but none show any supporting expression."""

    AMBIGUOUS = "ambiguous"
    """More than one candidate complex tied for the (non-zero) top score.
    The reaction's score is well-defined; which specific complex earned it
    is not."""

    NO_DATA = "no_data"
    """The reaction has candidate complexes, but each one has a subunit the data
    has no value for (`missing_genes="exclude"`). Unknown, not zero: like
    NO_GPR it is left out of the route's aggregate and does not count against
    completeness."""

    SUPPORTED = "supported"
    """Exactly one candidate complex uniquely achieved the (non-zero) top
    score: the cleanest possible case."""


_SUPPORTED_OR_FUNCS = ("max", "absmax", "sum")
_ROUTE_CRITERIA = ("maxmin", "coverage", "core", "short")
_NOT_EVALUATED = (ReactionEvidence.NO_GPR, ReactionEvidence.NO_DATA)   # left out of aggregates and of completeness


def tied_argmax(scores: dict, rel_tol: float = 1e-9, abs_tol: float = 1e-9, or_func: str = "max") -> tuple:
    """All keys tied for the max value in `scores`, within floating tolerance.

    Returns an empty tuple for an empty `scores`, a single-element tuple for
    a clear winner, and a multi-element tuple when several keys are
    genuinely tied -- callers must not just take `[0]` and assume it means
    anything on its own; check `len(...)` first.

    `or_func` picks how "max" is judged: "max" (default) compares raw
    values, correct for non-negative signals like expression, where 0 is
    the floor and bigger is always more support. "absmax" compares by
    magnitude instead (`abs(v)`), needed for a signal that can be negative
    (e.g. a log-fold-change, TIDE-style) -- a strongly *down*-regulated
    complex has to be able to win an OR just as much as a strongly
    up-regulated one would, which plain "max" would blind by always
    preferring the least-negative value. This mirrors the `or_func`
    convention `mteapy.utils.map_gpr`/TIDE already use, just made
    tie-aware: `absmax` there silently returns one winner via
    `np.argmax`, which is exactly the kind of hidden tie-breaking this
    project's own `tied_argmax` exists to avoid.
    """
    if not scores:
        return ()
    if or_func not in _SUPPORTED_OR_FUNCS:
        raise ValueError(f"Unsupported or_func {or_func!r}; use one of {_SUPPORTED_OR_FUNCS}")
    key = abs if or_func == "absmax" else (lambda v: v)
    max_key_val = max(key(v) for v in scores.values())
    return tuple(sorted(
        (k for k, v in scores.items() if math.isclose(key(v), max_key_val, rel_tol=rel_tol, abs_tol=abs_tol)),
        key=lambda c: c,
    ))


def build_complex_cache(model: Model, reaction_ids) -> dict[str, tuple[Complex, ...]]:
    """Precompute reaction_id -> candidate complexes for every id in `reaction_ids`.

    A reaction's GPR structure doesn't depend on the sample being scored,
    so this is computed once and reused across every sample scored against
    the same route set, rather than re-decomposing the same GPR per sample
    (the mistake that made an earlier version of this pipeline ~2 hours
    slower than it needed to be).
    """
    cache = {}
    for rid in reaction_ids:
        gpr = model.reactions.get_by_id(rid).gene_reaction_rule
        cache[rid] = get_enzymes(gpr)
    return cache


@dataclass
class ReactionAssessment:
    """One reaction's full scoring breakdown for one sample."""

    reaction_id: str
    score: float
    complex_scores: dict[Complex, float] = field(default_factory=dict)
    """Every candidate complex considered, each with its own score -- not
    just the winner, so a near-miss alternative complex stays visible."""
    winning_complexes: tuple[Complex, ...] = ()
    """The tied_argmax winner set among `complex_scores`. Empty when
    `evidence` is NO_GPR or NO_EVIDENCE (there is no meaningful "winner"
    among complexes that are absent or all show zero support) -- even
    though, numerically, "all tied at 0" would otherwise also satisfy
    tied_argmax, that is not reported here as a winning set."""
    evidence: ReactionEvidence = ReactionEvidence.NO_GPR
    missing_complexes: tuple[Complex, ...] = ()
    """Candidate complexes left unscored because a subunit has no value in the
    data (`missing_genes="exclude"`); never listed in `complex_scores`."""


def assess_reaction(reaction_id: str, complexes: tuple[Complex, ...], gene_dict: dict[str, float],
                     or_func: str = "max", missing_genes: str = "exclude",
                     expression_scale: str = "linear") -> ReactionAssessment:
    """Score one reaction's candidate complexes against `gene_dict` and classify the result.

    AND (a complex's own genes) is always `min` of the raw values,
    regardless of `or_func` -- that combination rule is meaningful whether
    `gene_dict` holds non-negative expression or signed log-fold-change
    values, so it never needs to change. `or_func` (see `tied_argmax`)
    only affects OR, i.e. which candidate complex counts as "the" winner
    among a reaction's alternatives: "max" (default) for expression-like
    signals, "absmax" for a signal that can be negative.

    `missing_genes` ("exclude", default, or "zero"; see `mteapy.utils.MISSING_GENES`)
    says how a gene the data has no value for is read: unknown, which makes its
    complex unknown (and the reaction NO_DATA when no complex is known), or 0.

    `or_func="sum"` adds the alternative complexes' capacities up instead of taking
    the best one (isoenzymes). `gene_dict` is on `expression_scale` (see
    `mteapy.utils.EXPRESSION_SCALES`); a sum of log values would be a product, so the
    complexes' scores are taken back to linear units, added, and put back on the
    scale. Which complex counts as "the" winner (and hence SUPPORTED versus
    AMBIGUOUS) does not depend on `or_func`: it is always the complex(es) with the
    largest score, so with a sum the *score* is the pooled capacity while the
    evidence still says whether one complex clearly leads.
    """
    if or_func not in _SUPPORTED_OR_FUNCS:
        raise ValueError(f"Unsupported or_func {or_func!r}; use one of {_SUPPORTED_OR_FUNCS}")
    check_missing_genes(missing_genes)
    if not complexes:
        return ReactionAssessment(reaction_id, 0.0, {}, (), ReactionEvidence.NO_GPR)

    unknown: tuple = ()
    if missing_genes == "zero":
        complex_scores = {c: min(gene_dict.get(g, 0.0) for g in c) for c in complexes}
    else:
        complex_scores, unknown_list = {}, []
        for c in complexes:
            values = [known_value(gene_dict, g) for g in c]
            if any(v is None for v in values):
                unknown_list.append(c)
            else:
                complex_scores[c] = min(values)
        unknown = tuple(unknown_list)
        if not complex_scores:
            return ReactionAssessment(reaction_id, 0.0, {}, (), ReactionEvidence.NO_DATA, unknown)
    if or_func == "absmax":
        score = max(complex_scores.values(), key=abs)
    elif or_func == "sum":
        score = float(to_scale(sum(float(from_scale(v, expression_scale)) for v in complex_scores.values()),
                               expression_scale))
    else:
        score = max(complex_scores.values())

    if score == 0.0:
        return ReactionAssessment(reaction_id, 0.0, complex_scores, (), ReactionEvidence.NO_EVIDENCE, unknown)

    winners = tied_argmax(complex_scores, or_func=or_func)
    evidence = ReactionEvidence.SUPPORTED if len(winners) == 1 else ReactionEvidence.AMBIGUOUS
    return ReactionAssessment(reaction_id, score, complex_scores, winners, evidence, unknown)


def _aggregate(values: list[float], aggregation: str) -> float:
    if not values:
        return 0.0
    if aggregation == "min":
        return min(values)
    if aggregation == "median":
        return statistics.median(values)
    if aggregation == "mean":
        return statistics.mean(values)
    raise ValueError(f"Unsupported aggregation {aggregation!r}; use one of {_SUPPORTED_AGGREGATIONS}")


def evidence_counts(assessments, threshold: float | None = None) -> tuple[int, int, int, int, int]:
    """`(n_gpr, n_above, n_below, n_zero, n_nodata)` over `assessments` (see `RouteReport.counts`)."""
    n_gpr = n_above = n_below = n_zero = n_nodata = 0
    for a in assessments:
        ev = a.evidence
        if ev == ReactionEvidence.NO_GPR:
            continue
        n_gpr += 1
        if ev == ReactionEvidence.NO_DATA:
            n_nodata += 1
        elif ev == ReactionEvidence.NO_EVIDENCE:
            n_zero += 1
        elif threshold is None or a.score >= threshold:
            n_above += 1
        else:
            n_below += 1
    return n_gpr, n_above, n_below, n_zero, n_nodata


@dataclass
class RouteReport:
    """One route's full scoring breakdown for one sample."""

    route_id: int
    score: float
    aggregation: str
    reactions: dict[str, ReactionAssessment] = field(default_factory=dict)

    @property
    def is_complete(self) -> bool:
        """True if every gene-associated reaction along this route is
        cleanly SUPPORTED. NO_GPR and NO_DATA reactions don't count against
        completeness -- there is nothing to evaluate for them (NO_DATA is
        reported through the data's gene coverage instead), so their
        presence is not a gap in the evidence. AMBIGUOUS and NO_EVIDENCE
        reactions do count against it: they are real gaps in what this
        route's score can be said to be backed by.
        """
        return all(
            r.evidence == ReactionEvidence.SUPPORTED
            for r in self.reactions.values()
            if r.evidence not in _NOT_EVALUATED
        )

    @property
    def is_complete_with_ties(self) -> bool:
        """Like `is_complete`, but a reaction whose complexes tie (AMBIGUOUS) counts as
        supported: its score is well defined, only which complex earned it is not. Only
        NO_EVIDENCE reactions make the route incomplete (NO_GPR and NO_DATA still do not,
        as in `is_complete`). Structural ties -- alternative complexes that share the
        limiting subunit -- are the usual cause."""
        return all(
            r.evidence != ReactionEvidence.NO_EVIDENCE
            for r in self.reactions.values()
        )

    def counts(self, threshold: float | None = None, only: frozenset | None = None) -> tuple[int, int, int, int, int]:
        """`(n_gpr, n_above, n_below, n_zero, n_nodata)` over this route's reactions (or over `only`).

        n_gpr is every reaction with a gene association (NO_GPR ones are left out); of
        those, n_nodata have no data (NO_DATA), n_zero are NO_EVIDENCE, and the rest have
        a positive score: n_above at or above `threshold`, n_below under it. Without a
        threshold every positive score counts as above."""
        return evidence_counts(
            (r for rid, r in self.reactions.items() if only is None or rid in only), threshold)

    def coverage(self, threshold: float | None = None) -> float:
        """Fraction of this route's evaluable reactions (known data, with a gene
        association) whose score is at or above `threshold`; 0 when none is evaluable."""
        n_gpr, n_above, _, _, n_nodata = self.counts(threshold)
        evaluable = n_gpr - n_nodata
        return n_above / evaluable if evaluable else 0.0

    @property
    def incomplete_reactions(self) -> tuple[str, ...]:
        """reaction_ids responsible for `is_complete` being False."""
        return tuple(sorted(
            rid for rid, r in self.reactions.items()
            if r.evidence in (ReactionEvidence.NO_EVIDENCE, ReactionEvidence.AMBIGUOUS)
        ))


@dataclass
class TaskActivityReport:
    """One task's full context-aware activity report for one sample."""

    task_id: str
    score: float
    """The task's global activity score for this sample -- the winning
    route(s)' score (all tied winners share the same score, by definition)."""
    winning_route_ids: tuple[int, ...]
    routes: dict[int, RouteReport] = field(default_factory=dict)
    """Every candidate route's report, not only the winner(s) -- so a
    near-miss alternate route stays inspectable."""
    chosen_route_id: int | None = None
    """The one winning route that counts and complexes are reported for: the only winner,
    or among tied winners the one with the most reactions at or above the threshold, then
    the smallest route id (deterministic). None when the task has no route."""
    n_tied_routes: int = 0
    """Routes tied at the top under the ranking scheme, before the tie is broken."""
    ranking_fallback: bool = False
    """True when `route_ranking="knee"` could not be applied (Pareto front with fewer than
    3 routes, or no route above the line between its ends) and `maxmin` was used instead."""

    @property
    def is_tied(self) -> bool:
        """True when more than one route is tied for the top score.

        Route-level ties turned out to be the norm, not the exception in
        this project's own analysis -- always check this before treating
        `winning_route_ids[0]` as *the* answer.
        """
        return len(self.winning_route_ids) > 1

    @property
    def is_complete(self) -> bool:
        """True only if every winning route (all of them, in case of a tie)
        is itself complete. False (partial) if the winning route relies on
        any reaction with ambiguous or absent expression evidence, or if
        the task itself has no winning route at all (e.g. an empty route
        set)."""
        if not self.winning_route_ids:
            return False
        return all(self.routes[rid].is_complete for rid in self.winning_route_ids)

    @property
    def is_complete_with_ties(self) -> bool:
        """`is_complete` with ties between complexes allowed (see `RouteReport.is_complete_with_ties`)."""
        if not self.winning_route_ids:
            return False
        return all(self.routes[rid].is_complete_with_ties for rid in self.winning_route_ids)


def parse_route_ranking(scheme: str) -> tuple[str, ...]:
    """A `route_ranking` scheme as its criteria, in order of priority.

    "maxmin" (default): the route with the highest score (weakest link under the default
    "min" aggregation). "coverage": the route with the highest fraction of its reactions
    at or above the expression threshold. "lexi:A,B[,C]": lexicographic order over the
    named criteria (maxmin, coverage, core = reactions of the task's core at or above the
    threshold, short = fewest reactions). "knee" (experimental): see `_knee_route`."""
    if scheme in ("maxmin", "coverage"):
        return (scheme,)
    if scheme == "knee":
        return ("knee",)
    if scheme.startswith("lexi:"):
        names = tuple(n.strip() for n in scheme[5:].split(",") if n.strip())
        bad = [n for n in names if n not in _ROUTE_CRITERIA]
        if names and not bad:
            return names
        raise ValueError(f"Unsupported route_ranking {scheme!r}: criteria must be among {_ROUTE_CRITERIA}")
    raise ValueError(f"Unsupported route_ranking {scheme!r}; use maxmin, coverage, knee or lexi:A,B[,C] "
                     f"with criteria among {_ROUTE_CRITERIA}")


def task_core(task_routes: dict[int, frozenset[str]], complex_cache: dict) -> frozenset:
    """Reactions with a gene association that are in every route of a task: a fixed set per task."""
    if not task_routes:
        return frozenset()
    shared = frozenset.intersection(*(frozenset(r) for r in task_routes.values()))
    return frozenset(rid for rid in shared if complex_cache.get(rid))


def _q(value: float) -> float:
    return round(value, 9)       # two scores closer than this are a tie, as in `tied_argmax`


def _tie_break(route_reports: dict, tied, threshold) -> int:
    """The route among `tied` that counts are reported for: most reactions at or above the threshold, then smallest id."""
    return min(tied, key=lambda rid: (-route_reports[rid].counts(threshold)[1], rid))


def _knee_route(route_reports: dict, threshold: float) -> int | None:
    """Knee of the Pareto front of (route score, coverage), or None when there is none.

    The front is the set of routes no other route beats on both axes. Both axes are
    rescaled to 0..1 over the task's routes, the score as log(1 + score) (so a handful of
    very expressed routes do not flatten the rest) and the coverage as it is. The knee is
    the front point farthest above the straight line between the front's two ends. It needs
    at least 3 distinct front points and one strictly above that line; otherwise None (the
    caller falls back to maxmin). Ties go to the smaller route id. It depends on the routes
    of each sample, so two samples need not use the same trade-off: this scheme is
    experimental and makes samples less comparable."""
    pts = {rid: (_q(r.score), _q(r.coverage(threshold))) for rid, r in route_reports.items()}
    front = [rid for rid, (x, y) in pts.items()
             if not any(x2 >= x and y2 >= y and (x2 > x or y2 > y) for x2, y2 in pts.values())]
    uniq = sorted({pts[rid] for rid in front})            # distinct front points, by score
    if len(uniq) < 3:
        return None
    xs = {rid: math.log1p(max(p[0], 0.0)) for rid, p in pts.items()}
    ys = {rid: p[1] for rid, p in pts.items()}
    (x_lo, x_hi), (y_lo, y_hi) = (min(xs.values()), max(xs.values())), (min(ys.values()), max(ys.values()))
    if x_hi == x_lo or y_hi == y_lo:
        return None

    def norm(rid):
        return (xs[rid] - x_lo) / (x_hi - x_lo), (ys[rid] - y_lo) / (y_hi - y_lo)

    by_point = {pts[rid]: rid for rid in sorted(front, reverse=True)}      # smallest id wins a shared point
    (ax, ay), (bx, by) = norm(by_point[uniq[0]]), norm(by_point[uniq[-1]])
    length = math.hypot(bx - ax, by - ay)
    if length == 0:
        return None

    def above(rid):
        px, py = norm(rid)
        return ((bx - ax) * (py - ay) - (by - ay) * (px - ax)) / length

    best = max(front, key=lambda rid: (_q(above(rid)), -rid))
    return best if above(best) > 1e-9 else None


def rank_routes(route_reports: dict, scheme: str, threshold: float | None, core: frozenset,
                or_func: str = "max") -> tuple[tuple[int, ...], int | None, int, bool]:
    """Pick a task's winning route(s) under `scheme` (see `parse_route_ranking`).

    Returns `(winning_route_ids, chosen_route_id, n_tied_routes, fell_back)`. Under the default
    "maxmin" all routes tied for the top score win (the long-standing behaviour: ties are never
    broken silently). Under any other scheme ties are broken, deterministically: the route with
    the most reactions at or above the threshold, then the smallest route id; then there is a
    single winner. `n_tied_routes` is the size of the tie before it was broken."""
    if not route_reports:
        return (), None, 0, False
    criteria = parse_route_ranking(scheme)
    abs_score = (lambda v: abs(v)) if or_func == "absmax" else (lambda v: v)
    if scheme == "maxmin":
        winners = tied_argmax({rid: r.score for rid, r in route_reports.items()}, or_func=or_func)
        return winners, _tie_break(route_reports, winners, threshold), len(winners), False
    uses_threshold = criteria == ("knee",) or any(c in ("coverage", "core") for c in criteria)
    if uses_threshold and threshold is None:
        raise ValueError(f"route_ranking {scheme!r} needs an expression threshold")

    fell_back = False
    if criteria == ("knee",):
        knee = _knee_route(route_reports, threshold)
        if knee is not None:
            return (knee,), knee, 1, False
        fell_back, criteria = True, ("maxmin",)

    def value(report, criterion):
        if criterion == "maxmin":
            return _q(abs_score(report.score))
        if criterion == "coverage":
            return _q(report.coverage(threshold))
        if criterion == "core":
            return report.counts(threshold, only=core)[1]
        return -len(report.reactions)            # short

    keys = {rid: tuple(value(r, c) for c in criteria) for rid, r in route_reports.items()}
    best = max(keys.values())
    tied = sorted(rid for rid, k in keys.items() if k == best)
    chosen = _tie_break(route_reports, tied, threshold)
    return (chosen,), chosen, len(tied), fell_back


def score_task(
    task_routes: dict[int, frozenset[str]],
    complex_cache: dict[str, tuple[Complex, ...]],
    gene_dict: dict[str, float],
    aggregation: str = "min",
    task_id: str = "",
    or_func: str = "max",
    reaction_cache: dict[str, "ReactionAssessment"] | None = None,
    missing_genes: str = "exclude",
    expression_scale: str = "linear",
    expression_threshold: float | None = None,
    route_ranking: str = "maxmin",
    core: frozenset | None = None,
) -> TaskActivityReport:
    """Score every candidate route of one task against one sample's expression.

    Parameters
    ----------
    task_routes:
        `{route_id: reaction_id_set}` for one task, e.g. from
        `mteapy.taskdb.load_task_routes` (or `load_task_list_routes`, keyed
        down to one task). A single-route task (a plain dict of one entry)
        works fine here -- there is simply nothing for the topology
        dimension to distinguish, and `is_tied` will be False.
    complex_cache:
        `{reaction_id: candidate_complexes}`, from `build_complex_cache`.
        Must cover every reaction appearing in `task_routes`.
    gene_dict:
        One sample's signal, `{gene_id: value}` -- non-negative expression
        (CellFie-style; use `or_func="max"`) or signed log-fold-change
        (TIDE-style; use `or_func="absmax"`).
    missing_genes:
        "exclude" (default) or "zero": how a gene the data has no value for is
        read -- see `assess_reaction`.
    aggregation:
        How a route's reaction scores combine into one route score (reactions
        without any gene association are left out of it, so a transporter or
        spontaneous reaction neither zeroes a "min" nor lowers a "mean"; a
        route made only of such reactions scores 0): "min"
        (default, strict weakest-link -- this project's own route-tie
        analysis validated this over "median" for the CellFie-style
        expression case, `or_func="max"`), "median" (permissive), or "mean"
        (matches the published TIDE/TIDE-essential methodology this
        package also implements directly -- see `mteapy.tide`'s
        `calculate_TIDE_scores`/`calculate_TIDEe_scores` -- so use "mean"
        when comparing against or reproducing TIDE results with
        `or_func="absmax"`, rather than carrying the expression-case "min"
        default over to the differential-expression case unexamined).
    task_id:
        Carried through to the result only for the caller's convenience
        (e.g. building a results table); not used in scoring.
    or_func:
        Passed through to `assess_reaction`/`tied_argmax`: "max" (default)
        for a non-negative signal, "absmax" for one that can be negative,
        "sum" to add the alternative complexes of a reaction up.
    expression_scale:
        The scale `gene_dict` is on (see `mteapy.utils.EXPRESSION_SCALES`); only
        `or_func="sum"` needs it, to add in linear units. The caller transforms the data.
    expression_threshold:
        Score at or above which a reaction counts as expressed, on the scale of
        `gene_dict`. Off (None) by default. It never changes a score; it decides
        `route_ranking`s that need it, the tie-break between tied routes, and the counts
        `RouteReport.counts` returns.
    route_ranking:
        How the winning route is chosen -- see `parse_route_ranking`. "maxmin" (default)
        is the long-standing behaviour. Any other scheme can pick a route whose score is
        below the best score, so the task's score is that route's.
    core:
        The task's core reactions (`task_core`); only the "core" criterion needs it.
    reaction_cache:
        Optional `{reaction_id: ReactionAssessment}` cache, reused (and
        filled in) across calls. `assess_reaction`'s result for a given
        reaction depends only on that reaction's (fixed) candidate
        complexes and `gene_dict` -- never on which route or task is
        asking -- so a caller scoring many tasks/routes against the *same*
        `gene_dict` (e.g. every task for one sample, or one permutation's
        shuffled values across the whole task list) should build one cache
        and pass it to every call: routes of the same task typically share
        90%+ of their reactions, and reactions repeat across tasks too, so
        without this a task list can trigger orders of magnitude more
        `assess_reaction` calls than there are distinct reactions. Passing
        None (default) scopes the cache to just this one call, matching
        the previous (uncached-across-calls) behavior.
    """
    if aggregation not in _SUPPORTED_AGGREGATIONS:
        raise ValueError(f"Unsupported aggregation {aggregation!r}; use one of {_SUPPORTED_AGGREGATIONS}")

    check_missing_genes(missing_genes)
    check_expression_scale(expression_scale)
    cache = reaction_cache if reaction_cache is not None else {}

    route_reports: dict[int, RouteReport] = {}
    for route_id, reactions in task_routes.items():
        assessments = {}
        for rid in reactions:
            if rid not in cache:
                cache[rid] = assess_reaction(rid, complex_cache.get(rid, ()), gene_dict, or_func=or_func,
                                          missing_genes=missing_genes, expression_scale=expression_scale)
            assessments[rid] = cache[rid]
        # A reaction with no gene association, or none of whose genes the data covers,
        # has nothing to evaluate: leave it out of the aggregate (as classic CellFie
        # leaves out reactions without data) rather than count it as a 0 that would
        # pin every "min" and drag every "mean".
        evaluable = [a.score for a in assessments.values() if a.evidence not in _NOT_EVALUATED]
        agg_score = _aggregate(evaluable, aggregation)
        route_reports[route_id] = RouteReport(route_id, agg_score, aggregation, assessments)

    if route_ranking == "maxmin":
        winning_route_ids = tied_argmax({rid: r.score for rid, r in route_reports.items()}, or_func=or_func)
        chosen = _tie_break(route_reports, winning_route_ids, expression_threshold) if winning_route_ids else None
        n_tied, fell_back = len(winning_route_ids), False
    else:
        if core is None and "core" in parse_route_ranking(route_ranking):
            core = task_core(task_routes, {r: c for r, c in complex_cache.items()})
        winning_route_ids, chosen, n_tied, fell_back = rank_routes(
            route_reports, route_ranking, expression_threshold, core or frozenset(), or_func)
    final_score = route_reports[winning_route_ids[0]].score if winning_route_ids else 0.0

    return TaskActivityReport(
        task_id=task_id,
        score=final_score,
        winning_route_ids=winning_route_ids,
        routes=route_reports,
        chosen_route_id=chosen,
        n_tied_routes=n_tied,
        ranking_fallback=fell_back,
    )


class RunCancelled(Exception):
    """Raised by a `progress` callback to stop `score_tasks_report` early."""


EVIDENCE_FIELDS = (
    "chosen_route",
    "win_n_gpr", "win_n_above", "win_n_below", "win_n_zero", "win_n_nodata",
    "core_n_gpr", "core_n_above", "core_n_below", "core_n_zero", "core_n_nodata",
    "cov_max", "cov_route", "n_tied_routes", "n_ambiguous",
    "complete_strict", "complete_ties", "knee_fallback",
)
"""The per task x sample values of `evidence_record`, in order. Counts are about the chosen
winning route ("win_") and about the task's core ("core_": the reactions with a gene
association that every route of the task contains, so a fixed denominator per task);
see `RouteReport.counts` for n_gpr / n_above / n_below / n_zero / n_nodata."""

EVIDENCE_DTYPES = {
    "chosen_route": "int32", "cov_route": "int32", "cov_max": "float32",
    "complete_strict": "uint8", "complete_ties": "uint8", "knee_fallback": "uint8",
}      # every other field is an int16 count


def evidence_record(report: TaskActivityReport, core: frozenset, threshold: float | None) -> tuple:
    """The `EVIDENCE_FIELDS` values of one task for one sample (-1 / 0 for a task with no route).

    `cov_max` is the highest coverage (fraction of evaluable reactions at or above the
    threshold) over all the task's routes and `cov_route` the route that has it (ties: higher
    score, then smaller id). `n_ambiguous` counts the chosen route's reactions whose complexes
    tie. `complete_strict` / `complete_ties` are `TaskActivityReport.is_complete` and
    `is_complete_with_ties`."""
    if report.chosen_route_id is None:
        return (-1,) + (0,) * 10 + (0.0, -1, 0, 0, 0, 0, 0)
    route = report.routes[report.chosen_route_id]
    win = route.counts(threshold)
    core_counts = route.counts(threshold, only=core)
    cov_route = max(report.routes, key=lambda rid: (round(report.routes[rid].coverage(threshold), 9),
                                                    round(report.routes[rid].score, 9), -rid))
    n_ambiguous = sum(1 for r in route.reactions.values() if r.evidence == ReactionEvidence.AMBIGUOUS)
    return ((report.chosen_route_id,) + tuple(win) + tuple(core_counts)
            + (report.routes[cov_route].coverage(threshold), cov_route, report.n_tied_routes, n_ambiguous,
               int(report.is_complete), int(report.is_complete_with_ties), int(report.ranking_fallback)))


REACTION_EVIDENCE_CODES = {
    ReactionEvidence.NO_GPR: 0, ReactionEvidence.NO_DATA: 1, ReactionEvidence.NO_EVIDENCE: 2,
    ReactionEvidence.SUPPORTED: 3, ReactionEvidence.AMBIGUOUS: 4,
}
"""The int8 code of each `ReactionEvidence` in the extended output (`cx_evidence`)."""


def flexible_reactions(tasks_routes: dict, complex_cache: dict) -> frozenset:
    """Reactions of the routes of `tasks_routes` with two or more candidate complexes: the only ones
    where which complex wins can differ between samples."""
    used = {r for routes in tasks_routes.values() for reactions in routes.values() for r in reactions}
    return frozenset(r for r in used if len(complex_cache.get(r, ())) >= 2)


def routes_fingerprint(tasks_routes: dict) -> str:
    """sha256 of the routes of `tasks_routes` (task, route id and sorted reaction ids of every route, in task and
    route-id order): it identifies the route ids an extended output refers to."""
    import hashlib
    digest = hashlib.sha256()
    for task_id in sorted(tasks_routes):
        for route_id in sorted(tasks_routes[task_id]):
            digest.update(f"{task_id}\t{route_id}\t{','.join(sorted(tasks_routes[task_id][route_id]))}\n".encode())
    return digest.hexdigest()


# Inputs of `_score_sample_block`, set by `score_tasks_report` before any worker is forked.
_SCORING_STATE: dict = {}


def _score_sample_block(samples: list) -> dict:
    """`{sample: {task_id: (score, complete, tied, winning route ids, unambiguous[, evidence record])}}` for `samples`,
    from `_SCORING_STATE` (the record only when evidence counts were asked for)."""
    st = _SCORING_STATE
    out = {}
    for sample in samples:
        gene_dict = st["expr_df"][sample].to_dict()
        reaction_cache: dict = {}
        per_task = {}
        for task_id, routes in st["tasks_routes"].items():
            core = st["cores"].get(task_id)
            report = score_task(
                routes, st["complex_cache"], gene_dict, aggregation=st["aggregation"], task_id=task_id,
                or_func=st["or_func"], reaction_cache=reaction_cache, missing_genes=st["missing_genes"],
                expression_scale=st["expression_scale"], expression_threshold=st["expression_threshold"],
                route_ranking=st["route_ranking"], core=core,
            )
            complete = report.is_complete_with_ties if st["complete_ties"] == "allow" else report.is_complete
            row = (report.score, complete, report.is_tied, tuple(report.winning_route_ids), report.is_complete)
            if st["evidence"]:
                row += (evidence_record(report, core, st["expression_threshold"]),)
            per_task[task_id] = row
        if st["extended"]:
            per_task = {"tasks": per_task, "extended": _extended_sample_record(per_task, reaction_cache, st)}
        out[sample] = per_task
    return out


def _extended_sample_record(per_task: dict, reaction_cache: dict, st: dict) -> dict:
    """One sample's share of the extended output, from the very reaction assessments that produced its scores:
    for every task the winning (tied) route ids, and for every recorded reaction its evidence code and the
    indices (into its candidate complexes) of the winning complexes."""
    tied = [per_task[task_id][3] for task_id in st["task_ids"]]
    tied_counts = np.fromiter((len(t) for t in tied), dtype="int32", count=len(tied))
    tied_flat = np.fromiter((rid for t in tied for rid in t), dtype="int32", count=int(tied_counts.sum()))
    reactions = st["ext_reactions"]
    evidence = np.zeros(len(reactions), dtype="int8")
    win_counts = np.zeros(len(reactions), dtype="int32")
    win_flat = []
    for i, rid in enumerate(reactions):
        assessment = reaction_cache[rid]
        evidence[i] = REACTION_EVIDENCE_CODES[assessment.evidence]
        if assessment.winning_complexes:
            index = st["ext_complex_index"][rid]
            winners = sorted(index[c] for c in assessment.winning_complexes)
            win_counts[i] = len(winners)
            win_flat.extend(winners)
    return {"tied_counts": tied_counts, "tied_flat": tied_flat, "cx_evidence": evidence,
            "cx_counts": win_counts, "cx_flat": np.array(win_flat, dtype="int16")}


def score_tasks_report(
    tasks_routes: dict[str, dict[int, frozenset[str]]],
    model: Model,
    expr_df: pd.DataFrame,
    aggregation: str = "min",
    or_func: str = "max",
    progress=None,
    complex_cache: dict | None = None,
    missing_genes: str = "exclude",
    n_cpus: int = 1,
    expression_scale: str = "linear",
    expression_threshold: float | None = None,
    route_ranking: str = "maxmin",
    complete_ties: str = "allow",
    evidence: bool = False,
    extended: bool = False,
    extended_reactions=None,
) -> dict:
    """Score every task in `tasks_routes` against every sample (column) in `expr_df`.

    Returns five tasks x samples DataFrames (task ids as the index, sample
    names as the columns):

    - ``scores``: each cell's activity score (`TaskActivityReport.score`)
    - ``complete``: bool, whether the score rests on fully supported evidence
      rather than ambiguous or absent reactions (`TaskActivityReport.is_complete`;
      with ``complete_ties="allow"``, `is_complete_with_ties`)
    - ``tied``: bool, `TaskActivityReport.is_tied` -- more than one route
      shares the top score
    - ``winners``: the tuple of winning route ids (`winning_route_ids`)
    - ``unambiguous``: bool, the strict definition (`TaskActivityReport.is_complete`) whatever
      ``complete_ties`` is, so the tie information is never lost

    and, with ``evidence=True``, ``evidence``: ``{"tasks", "samples", "core_size", "arrays"}``
    where ``arrays`` maps each `EVIDENCE_FIELDS` name to a tasks x samples numpy array
    (`write_evidence_npz` saves it). It comes out of the same pass as the scores.

    With ``extended=True``, ``extended``: the ids of **all** the routes tied for each task x sample cell and the
    winning (and tied) complexes of each reaction x sample, ragged (offsets + a flat array) because ties are the
    norm; see `write_extended_npz` for the layout. Same pass, the scores are unchanged.

    Call `score_task` directly (per task, per sample) for the full
    per-route/per-reaction/per-complex report.

    Parameters
    ----------
    tasks_routes:
        `{task_id: {route_id: reaction_id_set}}` for every task to score,
        e.g. `mteapy.taskdb.load_task_list_routes`.
    model:
        The COBRApy model the routes' reaction ids come from, used only to
        look up each reaction's GPR for `build_complex_cache`.
    expr_df:
        Gene expression, genes (index) x samples (columns), already on
        `expression_scale` (this function does not transform it).
    aggregation:
        Passed through to `score_task` ("min", "median", or "mean").
    or_func:
        Passed through to `score_task`: "max" (default, for a non-negative
        signal like expression), "absmax" (for a signal that can be
        negative, like a log-fold-change) or "sum" (alternatives add up).
    progress:
        Optional callable ``progress(samples_done, samples_total)``, called
        after each sample; it may raise `RunCancelled` to stop the run.
    complex_cache:
        A prebuilt `build_complex_cache(model, ...)` covering every reaction
        in `tasks_routes`, to skip rebuilding it when scoring the same task
        list repeatedly.
    n_cpus:
        Processes to spread the samples over (default 1, serial). A sample's
        scores depend only on its own column, so the result is identical for
        any `n_cpus`; `progress` is then called as blocks of samples finish
        (still with a running ``samples_done``), not per sample. Needs the
        ``fork`` start method (Linux/macOS); elsewhere it runs serially.
    expression_scale:
        The scale `expr_df` is on; needed by ``or_func="sum"`` only (see `assess_reaction`).
    expression_threshold:
        Score at or above which a reaction counts as expressed (units of `expr_df`). Off by
        default. It changes no score by itself.
    route_ranking:
        How a task's winning route is chosen: "maxmin" (default), "coverage", "knee"
        (experimental) or "lexi:A,B[,C]" -- see `parse_route_ranking`. Everything but
        "maxmin" can choose a route whose score is not the highest. "coverage", "knee" and
        criteria that use the threshold need `expression_threshold`.
    complete_ties:
        "allow" (default since 2026-12-17; before it was "strict"): reactions whose complexes tie
        (AMBIGUOUS) count as supported in ``complete`` (`TaskActivityReport.is_complete_with_ties`);
        NO_EVIDENCE still makes a task incomplete and NO_DATA does not count against it.
        "strict": a task is complete only if every reaction of its winning route is SUPPORTED.
        The strict flag is always returned as ``unambiguous``.
    evidence:
        Also return the per task x sample integer evidence counts (see above).
    extended:
        Also return the tied winning route ids per task x sample and the winning complexes per reaction x
        sample (see above).
    extended_reactions:
        With ``extended``, the reactions to record complexes for (default: every reaction of the routes; see
        `flexible_reactions` for the ones with two or more candidate complexes). Ids that no route uses are an error.
    """
    if or_func not in _SUPPORTED_OR_FUNCS:
        raise ValueError(f"Unsupported or_func {or_func!r}; use one of {_SUPPORTED_OR_FUNCS}")
    check_expression_scale(expression_scale)
    if complete_ties not in ("strict", "allow"):
        raise ValueError(f"Unsupported complete_ties {complete_ties!r}; use 'strict' or 'allow'")
    criteria = parse_route_ranking(route_ranking)
    if (expression_threshold is not None or evidence or criteria != ("maxmin",)) and or_func == "absmax":
        raise ValueError("expression thresholds, evidence counts and route rankings other than maxmin "
                         "describe non-negative expression; they cannot be used with or_func='absmax'")
    if criteria == ("knee",) or any(c in ("coverage", "core") for c in criteria):
        if expression_threshold is None:
            raise ValueError(f"route_ranking {route_ranking!r} needs an expression threshold")
    if complex_cache is None:
        all_reactions = sorted(
            {r for routes in tasks_routes.values() for reactions in routes.values() for r in reactions})
        complex_cache = build_complex_cache(model, all_reactions)

    route_reactions = {r for routes in tasks_routes.values() for rs in routes.values() for r in rs}
    if extended_reactions is None:
        ext_reactions = sorted(route_reactions)
    else:
        unknown = set(extended_reactions) - route_reactions
        if unknown:
            raise ValueError(f"extended_reactions not in any route: {sorted(unknown)[:5]}")
        ext_reactions = sorted(extended_reactions)

    cells: dict[str, dict[str, dict]] = {"scores": {}, "complete": {}, "tied": {}, "winners": {}, "unambiguous": {}}
    for key in cells:
        cells[key] = {task_id: {} for task_id in tasks_routes}

    # Looped sample-first (not task-first) so one reaction_cache can be
    # shared across every task for a given sample -- assess_reaction's
    # result only depends on (reaction, gene_dict), and routes/tasks
    # overlap heavily in which reactions they use, so scoring task-first
    # would rebuild the same (reaction, sample) result redundantly for
    # every task that happens to share it.
    samples = list(expr_df.columns)
    task_ids = list(tasks_routes)
    cores = ({task_id: task_core(routes, complex_cache) for task_id, routes in tasks_routes.items()}
             if evidence or "core" in criteria else {})
    arrays = {}
    if evidence:
        arrays = {name: np.zeros((len(task_ids), len(samples)), dtype=EVIDENCE_DTYPES.get(name, "int16"))
                  for name in EVIDENCE_FIELDS}
    ext_parts: list = [None] * len(samples)
    row_of = {task_id: i for i, task_id in enumerate(task_ids)}
    col_of = {sample: j for j, sample in enumerate(samples)}
    _SCORING_STATE.update(tasks_routes=tasks_routes, complex_cache=complex_cache, expr_df=expr_df,
                          aggregation=aggregation, or_func=or_func, missing_genes=missing_genes,
                          expression_scale=expression_scale, expression_threshold=expression_threshold,
                          route_ranking=route_ranking, complete_ties=complete_ties, evidence=evidence,
                          cores=cores, extended=extended, task_ids=task_ids, ext_reactions=ext_reactions,
                          ext_complex_index={r: {c: k for k, c in enumerate(complex_cache.get(r, ()))}
                                             for r in ext_reactions} if extended else {})
    try:
        def collect(block_result):
            for sample, per_task in block_result.items():
                if extended:
                    ext_parts[col_of[sample]] = per_task["extended"]
                    per_task = per_task["tasks"]
                for task_id, row in per_task.items():
                    score, complete, tied, winners, unambiguous = row[:5]
                    cells["scores"][task_id][sample] = score
                    cells["complete"][task_id][sample] = complete
                    cells["tied"][task_id][sample] = tied
                    cells["winners"][task_id][sample] = winners
                    cells["unambiguous"][task_id][sample] = unambiguous
                    if evidence:
                        i, j = row_of[task_id], col_of[sample]
                        for name, value in zip(EVIDENCE_FIELDS, row[5]):
                            arrays[name][i, j] = value

        parallel = n_cpus > 1 and len(samples) > 1 and "fork" in multiprocessing.get_all_start_methods()
        done = 0
        if not parallel:
            for sample in samples:
                collect(_score_sample_block([sample]))
                done += 1
                if progress is not None:
                    progress(done, len(samples))
        else:
            # Forked workers inherit the state above (routes, complex cache, expression) without pickling it.
            size = max(1, len(samples) // (n_cpus * 4))
            blocks = [samples[i:i + size] for i in range(0, len(samples), size)]
            with multiprocessing.get_context("fork").Pool(processes=min(n_cpus, len(blocks))) as pool:
                for block, result in zip(blocks, pool.imap(_score_sample_block, blocks)):
                    collect(result)
                    done += len(block)
                    if progress is not None:
                        progress(done, len(samples))     # may raise RunCancelled: leaving the `with` stops the pool
    finally:
        _SCORING_STATE.clear()

    out = {}
    for key, rows in cells.items():
        frame = pd.DataFrame(rows).T
        out[key] = frame.reindex(index=task_ids, columns=samples)
    if evidence:
        out["evidence"] = {
            "tasks": task_ids, "samples": samples, "arrays": arrays,
            "core_size": np.array([len(cores[t]) for t in task_ids], dtype="int16"),
        }
    if extended:
        out["extended"] = _assemble_extended(tasks_routes, task_ids, samples, complex_cache, ext_reactions, ext_parts)
    return out


def _ragged(counts_by_sample: list, flat_by_sample: list, dtype) -> tuple:
    """`(offsets, flat)` of a rows x samples ragged table from its samples' parts, with cell `(row, sample)` at
    index `row * n_samples + sample`: its values are `flat[offsets[k]:offsets[k + 1]]`."""
    n_samples = len(counts_by_sample)
    counts = np.stack(counts_by_sample, axis=1)               # rows x samples
    n_rows = counts.shape[0]
    offsets = np.zeros(counts.size + 1, dtype="int64")
    np.cumsum(counts.ravel(), out=offsets[1:])
    flat = np.empty(int(offsets[-1]), dtype=dtype)
    cells = np.arange(n_rows) * n_samples
    for j, (cnt, part) in enumerate(zip(counts_by_sample, flat_by_sample)):
        if len(part):
            src_start = np.concatenate(([0], np.cumsum(cnt)[:-1]))
            flat[np.repeat(offsets[cells + j] - src_start, cnt) + np.arange(len(part))] = part
    if offsets[-1] < 2 ** 31:
        offsets = offsets.astype("int32")
    return offsets, flat


def _assemble_extended(tasks_routes, task_ids, samples, complex_cache, ext_reactions, parts) -> dict:
    """The extended output's arrays from the per-sample parts (see `write_extended_npz` for their meaning)."""
    tied_offsets, tied_flat = _ragged([p["tied_counts"] for p in parts], [p["tied_flat"] for p in parts], "int32")
    win_offsets, win_flat = _ragged([p["cx_counts"] for p in parts], [p["cx_flat"] for p in parts], "int16")
    route_reactions = sorted({r for routes in tasks_routes.values() for rs in routes.values() for r in rs})
    reaction_index = {r: i for i, r in enumerate(route_reactions)}
    route_task, route_id, route_sizes, route_rxn = [], [], [], []
    for i, task_id in enumerate(task_ids):
        for rid in sorted(tasks_routes[task_id]):
            members = sorted(reaction_index[r] for r in tasks_routes[task_id][rid])
            route_task.append(i); route_id.append(rid); route_sizes.append(len(members)); route_rxn.extend(members)
    complexes = [complex_cache.get(r, ()) for r in ext_reactions]
    cplx_offsets = np.zeros(len(complexes) + 1, dtype="int32")
    np.cumsum([len(c) for c in complexes], out=cplx_offsets[1:])
    return {
        "tasks": task_ids, "samples": samples,
        "tied_offsets": tied_offsets, "tied_route_ids": tied_flat,
        "route_task": np.array(route_task, dtype="int32"), "route_id": np.array(route_id, dtype="int32"),
        "route_rxn_offsets": np.concatenate(([0], np.cumsum(route_sizes))).astype("int32"),
        "route_rxn_index": np.array(route_rxn, dtype="int32"), "route_reactions": route_reactions,
        "routes_sha256": routes_fingerprint({t: tasks_routes[t] for t in task_ids}),
        "cx_reactions": ext_reactions,
        "cx_complex_offsets": cplx_offsets,
        "cx_complex_genes": [";".join(c) for cs in complexes for c in cs],
        "cx_evidence": np.stack([p["cx_evidence"] for p in parts], axis=1) if parts else np.zeros((0, 0), "int8"),
        "cx_win_offsets": win_offsets, "cx_win_index": win_flat,
    }


def write_extended_npz(path: str, extended: dict, params: dict | None = None) -> None:
    """Save `score_tasks_report(..., extended=True)["extended"]` as one compressed ``.npz``.

    Everything is a plain numeric or string array (load with ``numpy.load(path, allow_pickle=False)``). Tables
    that are ragged (ties) use offsets + one flat array; the cell `(row, sample)` of a rows x samples table is
    number `row * n_samples + sample`, and its values are `flat[offsets[k]:offsets[k + 1]]`.

    - `tasks`, `samples`, `params` (JSON text of the scoring parameters and what identifies the routes' database).
    - **Routes**: `tied_offsets` / `tied_route_ids` (int32): the ids of all routes tied at the top for each
      task x sample cell (the route ranking decides which are tied). The routes: `route_task` (index into `tasks`),
      `route_id`, and `route_rxn_offsets` / `route_rxn_index` (indices into `route_reactions`, a sorted array of
      reaction ids) give the reactions of every route of the selected tasks; `routes_sha256` fingerprints them
      (`routes_fingerprint`).
    - **Complexes**: `cx_reactions` (sorted reaction ids), their candidate complexes as `cx_complex_offsets` /
      `cx_complex_genes` (each complex is its genes joined by ``;``, in the order its index refers to),
      `cx_evidence` (int8, reactions x samples, codes in `REACTION_EVIDENCE_CODES`), and the winning complexes as
      `cx_win_offsets` / `cx_win_index` (int16 indices into the reaction's complexes; one for a supported reaction,
      several when they tie, none otherwise).
    """
    import json
    arrays = {k: (np.array(v, dtype=str) if isinstance(v, list) else v) for k, v in extended.items()}
    codes = {e.value: c for e, c in REACTION_EVIDENCE_CODES.items()}
    np.savez_compressed(path, params=np.array(json.dumps(params or {}, sort_keys=True)),
                        cx_evidence_codes=np.array(json.dumps(codes, sort_keys=True)),
                        routes_sha256=np.array(extended["routes_sha256"]),
                        **{k: v for k, v in arrays.items() if k != "routes_sha256"})


def write_evidence_npz(path: str, evidence: dict, params: dict | None = None) -> None:
    """Save `score_tasks_report(..., evidence=True)["evidence"]` as one compressed ``.npz``.

    Arrays (each tasks x samples, see `EVIDENCE_FIELDS`): the integer counts, `chosen_route`,
    `cov_route`, `cov_max` and the 0/1 flags `complete_strict`, `complete_ties`,
    `knee_fallback`; plus `tasks`, `samples`, `core_size` (per task) and `params` (JSON text
    of the scoring parameters). Load it with ``numpy.load(path, allow_pickle=False)``."""
    import json
    np.savez_compressed(
        path, tasks=np.array(evidence["tasks"], dtype=str), samples=np.array(evidence["samples"], dtype=str),
        core_size=evidence["core_size"], params=np.array(json.dumps(params or {}, sort_keys=True)),
        **evidence["arrays"])


def score_tasks_matrix(
    tasks_routes: dict[str, dict[int, frozenset[str]]],
    model: Model,
    expr_df: pd.DataFrame,
    aggregation: str = "min",
    or_func: str = "max",
    missing_genes: str = "exclude",
    n_cpus: int = 1,
    **scoring_options,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """`(scores, complete)` of `score_tasks_report` -- the two tasks x samples
    DataFrames a CellFie/TIDE score matrix has, so a caller working
    matrix-first still sees which scores rest on ambiguous or absent
    evidence rather than that information being silently dropped.

    `scoring_options` are `score_tasks_report`'s expression_scale, expression_threshold,
    route_ranking and complete_ties."""
    report = score_tasks_report(tasks_routes, model, expr_df, aggregation=aggregation, or_func=or_func,
                                missing_genes=missing_genes, n_cpus=n_cpus, **scoring_options)
    if scoring_options.pop("return_unambiguous", False):
        return report["scores"], report["complete"], report["unambiguous"]
    return report["scores"], report["complete"]


def compute_TAS(
        expr_data: pd.DataFrame,
        task_structure: pd.DataFrame | None,
        model: Model,
        aggregation: str = "min",
        or_func: str = "max",
        mapping_strategy: str = "classic",
        tasks_routes: dict | None = None,
        missing_genes: str = "exclude",
        n_cpus: int = 1,
        expression_scale: str = "linear",
        expression_threshold: float | None = None,
        route_ranking: str = "maxmin",
        complete_ties: str = "allow",
        evidence_output: str | None = None,
        return_unambiguous: bool = False,
        extended_output: str | None = None,
        extended_reactions=None,
        provenance: dict | None = None,
    ):
    """Task Activity Score (TAS): project expression straight through each
    task's GPR (AND = min, OR = `or_func`) and aggregate across its
    reaction(s) by `aggregation` -- no percentile-threshold gene-activity
    transform, no essentiality/permutation step. This is CellFie/TIDE's
    peer for the case where that transform is itself the thing being
    second-guessed: a reaction/task scoring zero after thresholding is
    ambiguous between "genuinely off" and "just under this threshold
    convention's floor" (see the `metabolic-variability` project's own
    `01_gtex_reaction_expression_qc.ipynb`/`model_curation.qmd` for a worked
    case), and TAS's score is exactly `TaskActivityReport.score` -- the
    plain, untransformed quantity every other method's own activity claim
    is ultimately built from.

    Parameters
    ----------
    expr_data: pandas.DataFrame
        Gene expression, genes (index) x samples (columns). Non-negative
        expression pairs with `or_func="max"`; a signed signal (e.g.
        log-fold-change) needs `or_func="absmax"`.

    task_structure: pandas.DataFrame
        A boolean matrix, reactions (index) x tasks (columns) -- the
        classic CellFie/TIDE single-fixed-reaction-set representation.
        Required when `mapping_strategy="classic"`; ignored otherwise.

    model: cobra.core.Model
        The COBRA model the task structure's/routes' reaction ids come
        from, used to look up each reaction's GPR.

    aggregation: str ["min" | "median" | "mean"]
        How a task's (or one route's) reaction scores combine into one
        task score (default: "min", the strict weakest-link reading this
        project's own route-tie analysis validated for the expression
        case -- see `score_task`'s own docstring for when "median"/"mean"
        are the better fit instead).

    or_func: str ["max" | "absmax" | "sum"]
        Passed through to `assess_reaction`/`tied_argmax`: "max" (default)
        for a non-negative signal, "absmax" for one that can be negative,
        "sum" to add up the alternative complexes of a reaction (isoenzymes;
        always added in linear units, whatever `expression_scale` is).

    expression_scale: str ["linear" | "log2p1" | "log10p1"]
        Scale the expression is scored in. `expr_data` stays linear (e.g. TPM);
        a log scale scores log2(1 + x) or log10(1 + x) of it. The default keeps
        every result unchanged. With AND = min and OR = max a monotone scale
        changes no winning complex or route, only the values (and the units of
        `expression_threshold`); it matters for mean/median aggregation and
        for `or_func="sum"`. 0 stays 0, so NO_EVIDENCE is the same.

    expression_threshold: float, optional
        Score at or above which a reaction counts as expressed (on `expression_scale`).
        Off by default; it never changes a score by itself.

    route_ranking: str
        "maxmin" (default), "coverage", "knee" (experimental) or "lexi:A,B[,C]":
        how the winning route is chosen (see `parse_route_ranking`). Anything but
        "maxmin" can choose a route that is not the highest scoring.

    complete_ties: str ["allow" (default since 2026-12-17) | "strict"]
        "allow": a reaction whose complexes tie (AMBIGUOUS) counts as supported
        in `complete_df` (see `RouteReport.is_complete_with_ties`); "strict" is the
        behaviour before that date. NO_DATA does not count against completeness.

    return_unambiguous: bool (default: False)
        Also return `unambiguous_df`, the strict flag whatever `complete_ties` is.

    evidence_output: str, optional
        Path of a ``.npz`` file to write the per task x sample evidence counts to
        (`write_evidence_npz`), from the same pass as the scores.

    extended_output: str, optional
        Path of a ``.npz`` file to write the tied winning route ids per task x sample and the winning
        complexes per reaction x sample to (`write_extended_npz`), from the same pass as the scores, which
        do not change. Context-aware only. `extended_reactions` restricts the complexes to those reactions
        (e.g. `flexible_reactions`); `provenance` is added to the file's parameters (e.g. the routes database).

    mapping_strategy: str ["classic" | "context-aware"]
        "classic" (default) scores each task's single, fixed reaction set
        from `task_structure`. "context-aware" instead scores every
        enumerated alternate route of each task and takes the
        best-supported one for each sample (`score_tasks_matrix`), which
        needs `tasks_routes` instead of `task_structure`.

    tasks_routes: dict
        `{task_id: {route_id: reaction_id_set}}`. Required when
        mapping_strategy="context-aware"; ignored otherwise.

    n_cpus: int (default: 1)
        Processes the samples are spread over (context-aware only; the result does not depend on it).

    missing_genes: str ["exclude" | "zero"]
        How a gene the data has no value for is read (default "exclude":
        unknown, as in the original CellFie; "zero": counts as 0).

    Returns
    -------
    scores_df: pandas.DataFrame
        Tasks (index, named "task_id") x samples: each cell's TAS.

    complete_df: pandas.DataFrame
        Same shape, boolean: `TaskActivityReport.is_complete` for that
        (task, sample) -- whether the score rests on fully SUPPORTED
        evidence rather than any AMBIGUOUS/NO_EVIDENCE reaction. Unlike
        CellFie's `binary_scores_df`, this is not an activity call against
        a threshold -- TAS makes no such call -- it is purely an evidence-
        completeness flag alongside the raw score.
    """
    if mapping_strategy == "context-aware":
        if tasks_routes is None:
            raise ValueError("mapping_strategy='context-aware' requires tasks_routes.")
    elif mapping_strategy == "classic":
        if task_structure is None:
            raise ValueError("mapping_strategy='classic' requires task_structure.")
        task_structure = task_structure.astype(bool)
        tasks_routes = {
            task_id: {0: frozenset(task_structure.index[task_structure[task_id]])}
            for task_id in task_structure.columns
        }
    else:
        raise ValueError(f"Unsupported mapping_strategy {mapping_strategy!r}. Please, use 'classic' or 'context-aware'.")

    if extended_output is not None and mapping_strategy != "context-aware":
        raise ValueError("extended_output needs mapping_strategy='context-aware' (it records routes and complexes)")
    scaled = to_scale(expr_data, expression_scale)
    report = score_tasks_report(
        tasks_routes, model, scaled, aggregation=aggregation, or_func=or_func, missing_genes=missing_genes,
        n_cpus=n_cpus, expression_scale=expression_scale, expression_threshold=expression_threshold,
        route_ranking=route_ranking, complete_ties=complete_ties, evidence=evidence_output is not None,
        extended=extended_output is not None, extended_reactions=extended_reactions)
    scores_df, complete_df = report["scores"], report["complete"]
    scores_df.index.name = "task_id"
    complete_df.index.name = "task_id"
    if evidence_output is not None:
        write_evidence_npz(evidence_output, report["evidence"], {
            "method": "TAS", "aggregation": aggregation, "or_func": or_func, "missing_genes": missing_genes,
            "expression_scale": expression_scale, "expression_threshold": expression_threshold,
            "route_ranking": route_ranking, "complete_ties": complete_ties, "mapping_strategy": mapping_strategy})
    if extended_output is not None:
        write_extended_npz(extended_output, report["extended"], {
            "method": "TAS", "aggregation": aggregation, "or_func": or_func, "missing_genes": missing_genes,
            "expression_scale": expression_scale, "expression_threshold": expression_threshold,
            "route_ranking": route_ranking, "complete_ties": complete_ties, "mapping_strategy": mapping_strategy,
            **(provenance or {})})
    if return_unambiguous:
        unambiguous_df = report["unambiguous"]
        unambiguous_df.index.name = "task_id"
        return scores_df, complete_df, unambiguous_df
    return scores_df, complete_df
