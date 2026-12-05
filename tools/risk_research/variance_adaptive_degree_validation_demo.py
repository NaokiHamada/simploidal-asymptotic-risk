"""Replay conditional Gaussian validation with adaptive repeat counts."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from statistics import median
from typing import Any

SEED = 4_417_203
NODES = 12
PILOT = 8
BUDGET = 360
TRIALS = 512


def _check_increment_rows() -> None:
    n = 8
    mean = [Fraction(1, n)] * n
    rows = [mean]
    for length in range(2, n + 1):
        row = [Fraction(-1, length - 1)] * (length - 1) + [Fraction(1)] + [Fraction(0)] * (n - length)
        assert all(sum(first * second for first, second in zip(old, row, strict=True)) == 0 for old in rows)
        rows.append(row)


def _grow(np: Any, score: Any, counts: Any, budget: int) -> Any:
    result = counts.copy()
    for _ in range(budget - int(result.sum())):
        index = int(np.argmax(score / (result * (result + 1))))
        result[index] += 1
    return result


def _prefix_variance(np: Any, readings: Any, counts: Any) -> Any:
    return np.array([row[: int(count)].var(ddof=1) for row, count in zip(readings, counts, strict=True)])


def main() -> None:
    _check_increment_rows()
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    rng = np.random.default_rng(SEED)
    contrast = np.linspace(0.5, 1.5, NODES) / NODES
    sigma = np.roll(np.geomspace(0.06, 0.9, NODES), 4)
    means = np.linspace(-0.12, 0.12, NODES)
    margin = 0.055
    offset = margin + 2 * float(contrast @ means)
    pilot_counts = np.full(NODES, PILOT, dtype=int)
    alpha, gamma = 0.04, 0.01
    gaussian_quantile = float(stats.norm.isf(alpha / 2))
    chi_square_quantile = float(stats.chi2.ppf(gamma / NODES, PILOT - 1))

    policies = ("equal", "one_pilot", "two_updates", "known_variance")
    variances: list[list[float]] = [[] for _ in policies]
    radii: list[list[float]] = [[] for _ in policies]
    covered = [0 for _ in policies]
    wrong = [0 for _ in policies]
    simultaneous_upper = 0
    for _ in range(TRIALS):
        readings = rng.normal(means[:, None], sigma[:, None], (NODES, BUDGET))
        pilot_variance = _prefix_variance(np, readings, pilot_counts)
        upper = (PILOT - 1) * pilot_variance / chi_square_quantile
        simultaneous_upper += int(np.all(sigma**2 <= upper))
        middle = _grow(np, contrast**2 * pilot_variance, pilot_counts, BUDGET // 2)
        middle_variance = _prefix_variance(np, readings, middle)
        plans = (
            np.full(NODES, BUDGET // NODES, dtype=int),
            _grow(np, contrast**2 * pilot_variance, pilot_counts, BUDGET),
            _grow(np, contrast**2 * middle_variance, middle, BUDGET),
            _grow(np, contrast**2 * sigma**2, pilot_counts, BUDGET),
        )
        cumulative = readings.cumsum(axis=1)
        for index, counts in enumerate(plans):
            assert int(counts.sum()) == BUDGET
            estimates = cumulative[np.arange(NODES), counts - 1] / counts
            difference = offset - 2 * float(contrast @ estimates)
            variance = 4 * float(np.sum(contrast**2 * sigma**2 / counts))
            radius = 2 * gaussian_quantile * float(np.sqrt(np.sum(contrast**2 * upper / counts)))
            variances[index].append(variance)
            radii[index].append(radius)
            covered[index] += int(abs(margin - difference) <= radius)
            wrong[index] += int(difference < 0)
    print(f"seed={SEED} trials={TRIALS} nodes={NODES} pilot={PILOT} budget={BUDGET} simultaneous_upper={simultaneous_upper}")
    print("policy median_variance median_radius coverage wrong_sign")
    for index, policy in enumerate(policies):
        print(policy, f"{median(variances[index]):.8f}", f"{median(radii[index]):.6f}", covered[index], wrong[index])


if __name__ == "__main__":
    main()
