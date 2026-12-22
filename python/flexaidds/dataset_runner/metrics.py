"""Benchmark metric calculations for FlexAIDdS DatasetRunner.

All functions are pure-computation: they accept plain Python / NumPy inputs and
return scalar floats (or structured dicts).  They carry no FlexAIDdS-specific
imports so they can be used in isolation or in CI runners.

Metric catalogue
----------------
* entropy_rescue_rate   — closest-pose promotion among initial rank misses
* enrichment_factor     — EF at any percentile
* log_auc               — Logarithmic AUC for early enrichment
* scoring_power         — Pearson r + RMSE vs experimental affinities
* docking_power         — % top-ranked poses with RMSD <= threshold
* sampling_power        — % targets with ANY pose RMSD <= threshold (library / S_top10)
* target_specificity_zscore — Z-score of binder scores vs random background
* hit_rate_top_n        — Fraction of true binders in top-N predictions
* bootstrap_ci          — 95% CI via non-parametric bootstrapping
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass, replace
from itertools import groupby
from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# Data carrier
# ---------------------------------------------------------------------------


@dataclass
class PoseScore:
    """Score for a single docked pose from one target/ligand pair.

    Attributes:
        target_id:          Unique target identifier (e.g. PDB code or gene name).
        ligand_id:          Unique ligand/compound identifier (e.g. CID, SMILES key).
        pose_rank:          1-indexed rank in the docking output list.
        rmsd:               RMSD (Å) to the reference crystal structure; -1 if unknown.
        enthalpy_score:     Contact-function scoring proxy without entropy correction.
                            Lower values rank first.
        entropy_correction: TΔS contribution (kcal/mol, positive = entropy-favoured).
        total_score:        Declared reranking proxy; never a binding free energy.
        is_active:          Whether the compound is a known binder / true positive.
        exp_affinity:       Experimental ΔG (kcal/mol); None if unavailable.
        structural_state:   Receptor source: ``"holo"``, ``"apo"``, or ``"af2"``.
    """

    target_id: str
    ligand_id: str
    pose_rank: int
    rmsd: float
    enthalpy_score: float
    entropy_correction: float
    total_score: float
    is_active: bool
    exp_affinity: Optional[float] = None
    structural_state: str = "holo"
    ensemble_log_Z: Optional[float] = None  # P3 grand canonical: real log_Z from ensemble (for conc-weighted Xi)
    entropy: Optional[float] = None  # emitted S, score units / K
    temperature: Optional[float] = None  # emitted temperature, K
    ensemble_mean_energy: Optional[float] = None
    ensemble_free_energy: Optional[float] = None
    generator_score: Optional[float] = None  # emitted soft_beta_G, independent ledger
    ranking_objective: str = "cf_minus_ts"
    emitted_total_score: Optional[float] = None
    binding_mode_id: Optional[int] = None  # cluster identity; not output rank
    # Preserve measurement identity even when several instruments report the same pose.
    rmsd_raw: Optional[float] = None
    rmsd_hungarian: Optional[float] = None
    rmsd_symmcorr: Optional[float] = None
    competition_set: str = ""


def rmsd_is_success(rmsd: float, threshold: float = 2.0) -> bool:
    """Inclusive RMSD success gate (METHODOLOGY.md §0).

    Success ⇔ ``0.0 <= rmsd <= threshold``. Sentinel values (-1 = not
    computed, 999 = no pose) never succeed. Ranking/election is unchanged.
    """
    return 0.0 <= rmsd <= threshold


# ---------------------------------------------------------------------------
# Entropy rescue rate (Shannon Energy Collapse)
# ---------------------------------------------------------------------------


def entropy_rescue_rate(
    poses: Sequence[PoseScore],
    rmsd_threshold: float = 2.0,
    rank_threshold: int = 3,
) -> float:
    """Shannon Energy Collapse metric — primary ΔS discriminator.

    Measures the fraction of docking targets where the entropy correction
    *rescues* the crystallographic binding mode: the mode is outside the top
    ``rank_threshold`` positions under enthalpy-only scoring but moves inside
    the top ``rank_threshold`` once the entropy term is applied.

    A rescue event for target *t* requires all of the following:
    1. The crystal pose (lowest RMSD across all poses for *t*) has
       ``0.0 <= rmsd <= rmsd_threshold``.
    2. Its enthalpy rank > ``rank_threshold`` (missed by enthalpy alone).
    3. Its entropy-corrected rank ≤ ``rank_threshold`` (rescued by ΔS).

    The denominator is only targets where condition 1 **and** 2 hold (i.e.
    enthalpy alone would have missed the pose).  Returns 0 if the denominator
    is zero.

    Args:
        poses:            All poses across all targets.
        rmsd_threshold:   RMSD cut-off for a pose to count as "correct" (Å).
        rank_threshold:   Top-N threshold for ranking success.

    Returns:
        Rescue rate in [0, 1].
    """
    from collections import defaultdict

    # Group by target
    by_target: dict[str, list[PoseScore]] = defaultdict(list)
    for p in poses:
        by_target[p.target_id].append(p)

    n_missed = 0
    n_rescued = 0

    for target_poses in by_target.values():
        # Find the crystal pose: lowest RMSD that is ≥ 0
        valid = [p for p in target_poses if p.rmsd >= 0]
        if not valid:
            continue
        crystal = min(valid, key=lambda p: p.rmsd)
        if not rmsd_is_success(crystal.rmsd, rmsd_threshold):
            continue  # no reference pose within threshold

        # Rank by enthalpy (lower = better)
        sorted_enthalpy = sorted(target_poses, key=lambda p: p.enthalpy_score)
        enthalpy_rank = next(
            (i + 1 for i, p in enumerate(sorted_enthalpy) if p is crystal), None
        )
        if enthalpy_rank is None or enthalpy_rank <= rank_threshold:
            continue  # enthalpy already found it — not a rescue candidate

        n_missed += 1

        # Rank by total score (lower = better)
        sorted_total = sorted(target_poses, key=lambda p: p.total_score)
        total_rank = next(
            (i + 1 for i, p in enumerate(sorted_total) if p is crystal), None
        )
        if total_rank is not None and total_rank <= rank_threshold:
            n_rescued += 1

    return n_rescued / n_missed if n_missed > 0 else 0.0


# ---------------------------------------------------------------------------
# Virtual screening: enrichment factor
# ---------------------------------------------------------------------------


def _score_blocks(scores: Sequence[float], labels: Sequence[bool]):
    """Yield score-tie group sizes and actives in favorable-first order."""
    if len(scores) != len(labels):
        raise ValueError("Scores and labels must have the same length")
    if any(not math.isfinite(value) for value in scores):
        raise ValueError("Screening scores must be finite")
    pairs = sorted(zip(scores, labels), key=lambda pair: pair[0])
    for _, block in groupby(pairs, key=lambda pair: pair[0]):
        group = [label for _, label in block]
        yield len(group), sum(bool(label) for label in group)


def enrichment_factor(
    scores: Sequence[float],
    labels: Sequence[bool],
    fraction: float = 0.01,
) -> float:
    """Enrichment factor at a given fraction of the ranked list.

    EF(α) = (hits_in_top_α / N_top_α) / (total_hits / N)

    Args:
        scores:   Predicted scores; lower = more favourable.
        labels:   True binary labels (True = active).
        fraction: Top fraction of the list to consider (default 1%).

    Returns:
        EF value (e.g. 10 means 10× enrichment over random).
    """
    if not 0 < fraction <= 1:
        raise ValueError("The enrichment fraction must be in (0, 1]")
    n_top = max(1, math.ceil(len(scores) * fraction))
    hit_rate = hit_rate_top_n(scores, labels, n_top)
    hits_total = sum(bool(label) for label in labels)
    return hit_rate * len(scores) / hits_total if hits_total else 0.0


# ---------------------------------------------------------------------------
# Logarithmic AUC
# ---------------------------------------------------------------------------


def log_auc(
    scores: Sequence[float],
    labels: Sequence[bool],
    min_fraction: float = 0.001,
    max_fraction: float = 1.0,
) -> float:
    """Logarithmic AUC for early-enrichment emphasis.

    Integrates the ROC curve on a log-scale x-axis (false-positive rate) from
    ``min_fraction`` to ``max_fraction``.  This emphasises performance at very
    low false-positive rates where prospective screening operates.

    The random baseline is (max-min)/ln(max/min) ≈ 0.145 for the
    default [0.001, 1.0] range.

    Args:
        scores:       Predicted scores; lower = more favourable.
        labels:       True binary labels.
        min_fraction: Lower FPR integration bound.
        max_fraction: Upper FPR integration bound.

    Returns:
        logAUC value in [0, 1].
    """
    if not 0 < min_fraction < max_fraction <= 1:
        raise ValueError("Require 0 < min_fraction < max_fraction <= 1")
    if len(scores) != len(labels):
        raise ValueError("Scores and labels must have the same length")
    positives = sum(bool(label) for label in labels)
    negatives = len(labels) - positives
    if not positives or not negatives:
        return 0.0

    # A tie is one straight ROC segment. For TPR(x) = a + b*x, integrate
    # a*log(right/left) + b*(right-left) over the clipped log-FPR range.
    tp = fp = 0
    area = 0.0
    for size, hits in _score_blocks(scores, labels):
        x, y = fp / negatives, tp / positives
        tp += hits
        fp += size - hits
        next_x = fp / negatives
        left, right = max(min_fraction, x), min(max_fraction, next_x)
        if right > left:
            slope = (tp / positives - y) / (next_x - x)
            area += (y - slope * x) * math.log(right / left) + slope * (right - left)
        if next_x >= max_fraction:
            break
    return min(1.0, max(0.0, area / math.log(max_fraction / min_fraction)))


# ---------------------------------------------------------------------------
# Scoring power (affinity correlation)
# ---------------------------------------------------------------------------


def scoring_power(
    predicted: Sequence[float],
    experimental: Sequence[float],
) -> dict[str, float]:
    """Scoring power: Pearson r and RMSE vs experimental affinities.

    Args:
        predicted:    Predicted binding free energies (kcal/mol).
        experimental: Experimental binding free energies (kcal/mol).

    Returns:
        Dict with keys ``pearson_r``, ``spearman_r``, ``rmse``, ``mae``.
    """
    pred = np.asarray(predicted, dtype=float)
    exp = np.asarray(experimental, dtype=float)
    if pred.shape != exp.shape or pred.ndim != 1:
        raise ValueError("Scoring power requires paired one-dimensional observations")
    if len(pred) < 2:
        return {"pearson_r": float("nan"), "spearman_r": float("nan"),
                "rmse": float("nan"), "mae": float("nan")}

    def average_ranks(values):
        _, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
        midpoints = np.cumsum(counts) - (counts - 1) / 2
        return midpoints[inverse]

    if (not np.isfinite(pred).all() or not np.isfinite(exp).all()
            or np.ptp(pred) == 0 or np.ptp(exp) == 0):
        pearson_r = spearman_r = float("nan")
    else:
        pearson_r = float(np.corrcoef(pred, exp)[0, 1])
        spearman_r = float(np.corrcoef(average_ranks(pred), average_ranks(exp))[0, 1])

    # RMSE and MAE
    residuals = pred - exp
    rmse = float(np.sqrt(np.mean(residuals**2)))
    mae = float(np.mean(np.abs(residuals)))

    return {
        "pearson_r": pearson_r,
        "spearman_r": spearman_r,
        "rmse": rmse,
        "mae": mae,
    }


# ---------------------------------------------------------------------------
# Docking power
# ---------------------------------------------------------------------------


def docking_power(
    poses: Sequence[PoseScore],
    rmsd_threshold: float = 2.0,
    top_n: int = 1,
    n_targets: Optional[int] = None,
    ranking: str = "reranked",
) -> float:
    """Fraction of targets where the top-N poses contain a near-native pose.

    A target is a "success" if *any* of its top-``top_n`` ranked poses (by
    ``total_score``) has ``0.0 <= rmsd <= rmsd_threshold``.  Sentinel RMSD
    values (-1 = not computed, 999 = no pose emitted) are never successes.

    The denominator is the number of targets *attempted*, not the number that
    produced a usable pose: a target that timed out or emitted nothing is a
    failed docking, not an excluded sample.  Pass ``n_targets`` to pin it to
    the full dataset size (e.g. 85 for Astex Diverse) so that targets missing
    from ``poses`` entirely still count against the rate.

    Args:
        poses:          All poses across all targets.
        rmsd_threshold: RMSD cut-off for near-native (Å).
        top_n:          Number of top poses considered.
        n_targets:      Fixed denominator; defaults to the number of distinct
                        targets present in ``poses``.

    Returns:
        Success rate in [0, 1].
    """
    from collections import defaultdict

    by_target: dict[str, list[PoseScore]] = defaultdict(list)
    for p in poses:
        by_target[p.target_id].append(p)

    n_success = 0
    for target_poses in by_target.values():
        # Rank over every emitted pose. Filtering the sentinels out first would
        # promote a worse-scoring pose into the top-N and inflate the rate.
        if ranking not in {"reranked", "generator"}:
            raise ValueError(f"Unknown docking ranking: {ranking}")
        if ranking == "generator":
            # A missing elected output is a miss; do not promote a later rank.
            ranked = [p for p in target_poses if 1 <= p.pose_rank <= top_n]
        else:
            ranked = sorted(target_poses, key=lambda p: p.total_score)[:top_n]
        if any(rmsd_is_success(p.rmsd, rmsd_threshold) for p in ranked):
            n_success += 1

    denom = n_targets if n_targets is not None else len(by_target)
    if denom < len(by_target):
        raise ValueError("Docking denominator is smaller than the observed roster")
    return n_success / denom if denom > 0 else 0.0


def sampling_power(
    poses: Sequence[PoseScore],
    rmsd_threshold: float = 2.0,
    n_targets: Optional[int] = None,
) -> float:
    """Fraction of attempted targets with any pose RMSD <= threshold.

    This is **library / S_top10 sampling success**, not ranking success.
    Rank is ignored. A target is a success if *any* emitted pose satisfies
    ``0.0 <= rmsd <= rmsd_threshold``. Missing targets count as failures
    when ``n_targets`` is pinned, matching :func:`docking_power`.

    Use this to tell "the GA never sampled a near-native" from "the CF
    election ranked a non-native first". Sentinel RMSDs never succeed.
    """
    from collections import defaultdict

    by_target: dict[str, list[PoseScore]] = defaultdict(list)
    for p in poses:
        by_target[p.target_id].append(p)

    n_success = 0
    for target_poses in by_target.values():
        if any(rmsd_is_success(p.rmsd, rmsd_threshold) for p in target_poses):
            n_success += 1

    denom = n_targets if n_targets is not None else len(by_target)
    if denom < len(by_target):
        raise ValueError("Sampling denominator is smaller than the observed roster")
    return n_success / denom if denom > 0 else 0.0


# ---------------------------------------------------------------------------
# Target specificity Z-score
# ---------------------------------------------------------------------------


def target_specificity_zscore(
    target_scores: Sequence[float],
    background_scores: Sequence[float],
) -> float:
    """Z-score of binder scores relative to a random background.

    Z = (μ_target − μ_background) / σ_background

    For docking scores where lower is better, a negative Z-score indicates
    better-than-background binding — callers may negate the result to
    interpret it as an enrichment signal.

    Args:
        target_scores:     Scores of known binders.
        background_scores: Scores of random/decoy compounds.

    Returns:
        Z-score (float; NaN if background has zero variance).
    """
    t = np.asarray(target_scores, dtype=float)
    b = np.asarray(background_scores, dtype=float)
    std_b = float(np.std(b))
    if std_b == 0.0:
        return float("nan")
    return float((np.mean(t) - np.mean(b)) / std_b)


# ---------------------------------------------------------------------------
# Hit rate in top-N
# ---------------------------------------------------------------------------


def hit_rate_top_n(
    scores: Sequence[float],
    labels: Sequence[bool],
    n: int,
) -> float:
    """Fraction of true actives in the top-N ranked compounds.

    Args:
        scores: Predicted scores; lower = more favourable.
        labels: True binary labels.
        n:      Number of top compounds to consider.

    Returns:
        Hit rate in [0, 1].
    """
    # Average over exchangeable orders within a tie crossing the cutoff.
    count = min(n, len(scores))
    if count <= 0:
        return 0.0
    remaining = count
    hits = 0.0
    for size, block_hits in _score_blocks(scores, labels):
        take = min(remaining, size)
        hits += block_hits * take / size
        remaining -= take
        if remaining == 0:
            break
    return hits / count


# ---------------------------------------------------------------------------
# Bootstrap confidence interval
# ---------------------------------------------------------------------------


def bootstrap_ci(
    metric_fn: Callable[[list], float],
    data: list,
    n_resamples: int = 10_000,
    confidence: float = 0.95,
    rng_seed: int = 42,
) -> Tuple[float, float]:
    """Non-parametric bootstrap confidence interval for any metric.

    Resamples ``data`` with replacement ``n_resamples`` times, applies
    ``metric_fn`` to each resample, and returns the percentile CI.

    Args:
        metric_fn:   Function that maps a list → scalar float.
        data:        Input data (list of any objects metric_fn can handle).
        n_resamples: Number of bootstrap resamples.
        confidence:  Desired coverage (default 0.95 → 95% CI).
        rng_seed:    Random seed for reproducibility.

    Returns:
        ``(lower, upper)`` bounds at the requested confidence level.
    """
    rng = random.Random(rng_seed)
    n = len(data)
    stats: list[float] = []
    for _ in range(n_resamples):
        resample = [data[rng.randrange(n)] for _ in range(n)]
        try:
            val = metric_fn(resample)
            if math.isfinite(val):
                stats.append(val)
        except Exception:
            pass

    if not stats:
        return (float("nan"), float("nan"))

    stats.sort()
    alpha = 1.0 - confidence
    lo_idx = int(math.floor(alpha / 2 * len(stats)))
    hi_idx = int(math.ceil((1 - alpha / 2) * len(stats))) - 1
    hi_idx = min(hi_idx, len(stats) - 1)
    return (stats[lo_idx], stats[hi_idx])


# ---------------------------------------------------------------------------
# Convenience: compute all standard metrics from a pose list
# ---------------------------------------------------------------------------


def compute_all_metrics(
    poses: Sequence[PoseScore],
    requested: Optional[Sequence[str]] = None,
    bootstrap: bool = False,
    n_resamples: int = 5_000,
    n_targets: Optional[int] = None,
) -> dict[str, float]:
    """Compute a standard suite of benchmark metrics from a pose list.

    Args:
        poses:      All poses across all targets.
        requested:  Metric names to compute; ``None`` = compute all.
        bootstrap:  Whether to compute 95% bootstrap CIs (slow).
        n_resamples: Bootstrap sample count when ``bootstrap=True``.
        n_targets:  Fixed docking-power denominator (full dataset size).

    Returns:
        Dict of ``{metric_name: value}`` (and ``{metric_name + "_ci_lo/hi"}``
        when bootstrapping).

    Note:
        Callers running with synthetic/dry-run poses must not treat
        ``docking_power_*`` values as real docking success rates.  The
        DatasetRunner strips those keys when ``dry_run=True``.
    """
    _all = {
        "entropy_rescue_rate",
        "docking_power_top1",
        "docking_power_top3",
        "generator_docking_power_top1",
        "entropy_reranked_docking_power_top1",
        "sampling_power",
        "mean_rmsd",
        "median_rmsd",
        "ef_1pct",
        "ef_5pct",
        "log_auc",
        "scoring_power_pearson_r",
        "scoring_power_rmse",
        "scoring_power_mae",
        "scoring_power_spearman_r",
        "hit_rate_top10",
    }
    to_compute = set(requested) if requested else _all

    results: dict[str, float] = {}

    if "entropy_rescue_rate" in to_compute:
        results["entropy_rescue_rate"] = entropy_rescue_rate(poses)

    if "docking_power_top1" in to_compute:
        results["docking_power_top1"] = docking_power(
            poses, top_n=1, n_targets=n_targets)

    if "docking_power_top3" in to_compute:
        results["docking_power_top3"] = docking_power(
            poses, top_n=3, n_targets=n_targets)

    # Keep the emitted election separate from Python's declared proxy objective.
    if "generator_docking_power_top1" in to_compute or "docking_power_top1" in to_compute:
        results["generator_docking_power_top1"] = docking_power(
            poses, top_n=1, n_targets=n_targets, ranking="generator")
    if "entropy_reranked_docking_power_top1" in to_compute or "docking_power_top1" in to_compute:
        results["entropy_reranked_docking_power_top1"] = docking_power(
            poses, top_n=1, n_targets=n_targets)

    # Library / S_top10 sampling ceiling. Rank is ignored. Empty attempts
    # stay in the denominator when n_targets is pinned, so a silent
    # top-1=0 from zero poses cannot hide behind a missing sampling rate:
    # sampling_power measures 0.0 and the #326 productivity gate still
    # fires on total_poses==0.
    if "sampling_power" in to_compute:
        results["sampling_power"] = sampling_power(poses, n_targets=n_targets)

    # Pose-accuracy aggregates: per-target best-pose RMSD, then mean/median
    # across targets — mirrors benchmark.BenchmarkSummary's median-of-best-pose
    # definition.  Sentinel RMSDs (< 0 = not computed, 999 = no pose) are
    # excluded, so a target that produced no usable pose contributes NOTHING to
    # the aggregate.  This is a deliberate asymmetry with docking_power(), whose
    # denominator counts an empty target as a FAILURE: a success *rate* is
    # defined over attempts, but you cannot average a distance that does not
    # exist.  The risk of that asymmetry is that a mostly-failed multi-target
    # run reports a clean mean over its few survivors — so the coverage count is
    # emitted alongside (``mean_rmsd_n_targets``) to put the denominator in the
    # report rather than leave it inferred.  When no target yields a valid
    # best-pose RMSD the metric is left ABSENT so the #326 completeness gate
    # reports it unmeasured rather than emitting a misleading 0.0.
    if "mean_rmsd" in to_compute or "median_rmsd" in to_compute:
        from collections import defaultdict as _defaultdict
        _rmsd_by_target: dict[str, list[float]] = _defaultdict(list)
        for p in poses:
            # Exclude both sentinels: -1 (not computed) and 999 (no pose
            # emitted).  Averaging 999 would silently poison the aggregate,
            # unlike docking_power where the rmsd <= 2.0 threshold neutralises it.
            if 0.0 <= p.rmsd < 999.0:
                _rmsd_by_target[p.target_id].append(p.rmsd)
        best_rmsds = sorted(min(v) for v in _rmsd_by_target.values() if v)
        if best_rmsds:
            n = len(best_rmsds)
            # Coverage: number of targets the aggregate is actually over, so a
            # reader sees "3.16 over 5 targets" rather than a clean-looking mean.
            # Informational only — not a declared baseline, so it is neither
            # gated by completeness nor direction-checked by check_regressions.
            results["mean_rmsd_n_targets"] = float(n)
            if "mean_rmsd" in to_compute:
                results["mean_rmsd"] = sum(best_rmsds) / n
            if "median_rmsd" in to_compute:
                mid = n // 2
                results["median_rmsd"] = (
                    best_rmsds[mid] if n % 2 == 1
                    else (best_rmsds[mid - 1] + best_rmsds[mid]) / 2.0
                )

    # Rank a compound once per receptor/state. Repeating a pose or running
    # the same canonical ensemble at several doses cannot increase its mass.
    # Docking/sampling diagnostics above still see all emitted poses.
    elected: dict[tuple[str, str, str], PoseScore] = {}
    for pose in poses:
        key = (pose.target_id, pose.ligand_id, pose.structural_state)
        previous = elected.get(key)
        if previous is None or (pose.total_score, pose.pose_rank) < (
            previous.total_score, previous.pose_rank
        ):
            elected[key] = pose
    all_scores = [p.total_score for p in elected.values()]
    all_labels = [p.is_active for p in elected.values()]

    if any(lbl for lbl in all_labels):
        if "ef_1pct" in to_compute:
            results["ef_1pct"] = enrichment_factor(all_scores, all_labels, 0.01)
        if "ef_5pct" in to_compute:
            results["ef_5pct"] = enrichment_factor(all_scores, all_labels, 0.05)
        if "log_auc" in to_compute:
            results["log_auc"] = log_auc(all_scores, all_labels)
        if "hit_rate_top10" in to_compute:
            results["hit_rate_top10"] = hit_rate_top_n(all_scores, all_labels, 10)

    # Error magnitudes are numeric diagnostics. A CF proxy is not calibrated
    # in affinity units and cannot support a physical kcal/mol error claim.
    exp_pairs = [(p.total_score, p.exp_affinity) for p in elected.values()
                 if p.exp_affinity is not None]
    if len(exp_pairs) >= 2:
        pred_vals = [x[0] for x in exp_pairs]
        exp_vals = [x[1] for x in exp_pairs]
        sp = scoring_power(pred_vals, exp_vals)
        if "scoring_power_pearson_r" in to_compute:
            results["scoring_power_pearson_r"] = sp["pearson_r"]
        if "scoring_power_mae" in to_compute:
            results["scoring_power_mae"] = sp["mae"]
        if "scoring_power_rmse" in to_compute:
            results["scoring_power_rmse"] = sp["rmse"]
        if "scoring_power_spearman_r" in to_compute:
            results["scoring_power_spearman_r"] = sp["spearman_r"]

    if bootstrap:
        # One draw contains every pose of the target. Give repeat draws
        # separate IDs or the point estimator would merge them again.
        if n_resamples <= 0:
            raise ValueError("n_resamples must be positive")
        by_target: dict[str, list[PoseScore]] = {}
        for pose in poses:
            by_target.setdefault(pose.target_id, []).append(pose)
        size = len(by_target) if n_targets is None else n_targets
        if size < len(by_target):
            raise ValueError("The declared roster is smaller than the observed target set")
        roster = list(by_target.values()) + [[] for _ in range(size - len(by_target))]
        draws = {name: [] for name in results if name in to_compute}
        rng = random.Random(42)
        if roster and draws:
            for _ in range(n_resamples):
                sample = [replace(pose, target_id=str(i))
                          for i in range(size) for pose in rng.choice(roster)]
                estimate = compute_all_metrics(sample, requested=list(draws), n_targets=size)
                for name, values in draws.items():
                    value = estimate.get(name, math.nan)
                    if math.isfinite(value):
                        values.append(value)
        for name, values in draws.items():
            lo, hi = np.percentile(values, [2.5, 97.5]) if values else (math.nan, math.nan)
            results[name + "_ci_lo"] = float(lo)
            results[name + "_ci_hi"] = float(hi)

    return results
