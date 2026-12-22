"""Regression cases for ties, the first ROC interval and repeated pose records."""

from dataclasses import replace
from itertools import permutations
from math import isclose, isnan, log, sqrt

import pytest

from flexaidds.dataset_runner.metrics import (
    PoseScore, compute_all_metrics, enrichment_factor, hit_rate_top_n, log_auc,
    scoring_power,
)


@pytest.mark.parametrize("decoys", [1, 4, 10, 100, 1000])
def test_log_auc_covers_both_ends_of_the_requested_interval(decoys):
    labels = [True] + [False] * decoys
    assert log_auc(range(decoys + 1), labels) == pytest.approx(1)
    assert log_auc(range(decoys + 1), labels, 0.003, 0.7) == pytest.approx(1)
    assert log_auc(range(decoys + 1), labels[::-1]) == 0


def test_tied_predictions_share_the_cutoff_and_roc_segment():
    for labels in set(permutations([True, False, False])):
        assert log_auc([1] * 3, labels) == pytest.approx(0.999 / log(1000))
        assert enrichment_factor([1] * 3, labels) == pytest.approx(1)
        assert hit_rate_top_n([1] * 3, labels, 2) == pytest.approx(1 / 3)
    with pytest.raises(ValueError):
        log_auc([0, 1], [True, False], min_fraction=0.5, max_fraction=0.5)
    with pytest.raises(ValueError):
        log_auc([0, 1], [True])


def test_spearman_average_ranks_do_not_depend_on_input_order():
    for pairs in permutations([(1, 1), (1, 2), (2, 3)]):
        pred, observed = zip(*pairs)
        assert isclose(scoring_power(pred, observed)["spearman_r"], sqrt(3) / 2)
    assert isnan(scoring_power([1, 1, 1], [1, 2, 3])["spearman_r"])


def test_extra_unelected_poses_do_not_reweight_compounds():
    poses = [PoseScore(name, name, 1, 3, score, 0, score, active, measured)
             for name, score, active, measured in
             [("A", -7, True, -5), ("B", -6, False, -10), ("C", -4, False, -4)]]
    requested = ["scoring_power_pearson_r", "scoring_power_spearman_r", "scoring_power_mae",
                 "scoring_power_rmse", "ef_1pct", "log_auc", "hit_rate_top10"]
    result = compute_all_metrics(poses, requested)
    assert result["scoring_power_mae"] == pytest.approx(2)
    extras = [replace(poses[0], pose_rank=i + 2, total_score=-6.8) for i in range(9)]
    assert compute_all_metrics(extras + poses, requested) == pytest.approx(result)
    assert result["ef_1pct"] == 3


def test_bootstrap_resamples_whole_targets_with_empty_attempts():
    good = PoseScore("A", "X", 1, 1, -3, 0, -3, True)
    worse = replace(good, pose_rank=2, rmsd=7, total_score=-1)
    options = dict(requested=["docking_power_top1"], n_targets=2,
                   bootstrap=True, n_resamples=100)
    result = compute_all_metrics([good, worse], **options)
    assert result["docking_power_top1"] == 0.5
    assert result["docking_power_top1_ci_lo"] == 0.0
    assert result["docking_power_top1_ci_hi"] == 1.0
    assert compute_all_metrics([good, worse, worse], **options) == result
    with pytest.raises(ValueError, match="resamples"):
        compute_all_metrics([good], bootstrap=True, n_resamples=0)


def test_bootstrap_cannot_silently_drop_declared_targets():
    a = PoseScore("A", "X", 1, 1, -3, 0, -3, True)
    b = replace(a, target_id="B", rmsd=6)
    with pytest.raises(ValueError, match="roster"):
        compute_all_metrics([a, b], bootstrap=True, n_targets=1)
