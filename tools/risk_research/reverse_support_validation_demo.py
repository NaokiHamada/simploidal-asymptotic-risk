"""Replay the reverse support test and its noiseless opening lower bound."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from itertools import product
from math import exp, log, log1p, sqrt

from tools.risk_research.noisy_hausdorff_calibration_demo import _speeds
from tools.risk_research.parametric_implicit_endpoints_demo import _curve_points
from tools.risk_research.unlabeled_union_support_demo import _latent

SEED = 2_961_504
TRIALS = 96
SITES = 4_096
NOISE = 0.07
RESOLUTION = 0.12


def _check_deletion_mixture() -> None:
    groups = 4
    draws = 3
    null = Fraction(1, groups**draws)
    chi_square = Fraction(0)
    for labels in product(range(groups), repeat=draws):
        compatible = groups - len(set(labels))
        mixture = Fraction(compatible, groups * (groups - 1) ** draws)
        chi_square += (mixture - null) ** 2 / null
    same = Fraction(groups, groups - 1) ** draws
    different = Fraction(groups * (groups - 2), (groups - 1)**2) ** draws
    assert chi_square == same / groups + Fraction(groups - 1, groups) * different - 1
    print(f"exact deletion-mixture chi-square at four groups and three draws={chi_square}")
    print("groups samples mixture_chi_square")
    for groups in (32, 128, 512):
        draws = int(groups * log(groups) / 2)
        same_float = exp(draws * log1p(1 / (groups - 1)))
        different_float = exp(draws * log1p(-1 / (groups - 1)**2))
        chi_square_float = same_float / groups + (1 - 1 / groups) * different_float - 1
        print(groups, draws, f"{chi_square_float:.6f}")


def main() -> None:
    _check_deletion_mixture()
    np = import_module("numpy")
    spatial = import_module("scipy.spatial")
    rng = np.random.default_rng(SEED)
    charts = np.array([[0.0, 0.0, 0.0, 0.55], [0.86, 0.0, 0.0, -0.65]])
    spans = np.array([[-0.8, 0.65], [-0.7, 0.8]])
    lengths = _speeds(np, charts, spans) * (spans[:, 1] - spans[:, 0])
    lower_mass = float(0.5 / max(lengths))
    q0 = lower_mass * RESOLUTION / 16
    grids = []
    for extension in (0.0, 0.14, 0.22):
        requested = spans.copy()
        requested[0, 1] += extension
        # Its speed times half the parameter step is below resolution/4.
        positions = np.linspace(requested[:, 0], requested[:, 1], 101).T
        speeds = _speeds(np, charts, requested)
        assert np.max(speeds * (requested[:, 1] - requested[:, 0])) / 200 <= RESOLUTION / 4
        grids.append(np.concatenate([_curve_points(np, chart, points) for chart, points in zip(charts, positions, strict=True)]))
    print(f"seed={SEED} trials={TRIALS} validation_sites={SITES} radius={RESOLUTION / 4:g} threshold={3 * q0 / 4:.6f}")
    print("repeat_depth reject_true_candidate reject_extension_0.14 reject_extension_0.22")
    for repeat in (1, 4, 12):
        rejected = [0, 0, 0]
        for _ in range(TRIALS):
            latent = _latent(np, rng, charts, spans, SITES, 0.0, 0.24)
            means = latent + rng.normal(0, NOISE / sqrt(repeat), latent.shape)
            tree = spatial.cKDTree(means)
            for i, grid in enumerate(grids):
                counts = tree.query_ball_point(grid, RESOLUTION / 4, return_length=True)
                rejected[i] += int(np.min(counts) / SITES < 3 * q0 / 4)
        print(repeat, *rejected)


if __name__ == "__main__":
    main()
