"""Replay budgeted paired validation of two fitted ZDT3 degrees."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from math import pi, sqrt
from statistics import NormalDist, median
from typing import Any

from tools.risk_research.zdt3_dominance_certificates_demo import _query, _zdt3_slice
from tools.risk_research.zdt3_joint_structure_fit_demo import ROWS, _basis, _components

SEED = 5_981_002
TRIALS = 512
STRUCTURE = 129
FITTING = 255
VALIDATION = 100
NOISE = 0.16


def _allocation(np: Any, contrasts: Any, optimal: bool, budget: int = VALIDATION) -> Any:
    counts = np.ones(len(contrasts), dtype=int)
    for step in range(budget - len(counts)):
        if optimal:
            index = int(np.argmax(contrasts**2 / (counts * (counts + 1))))
        else:
            index = step % len(counts)
        counts[index] += 1
    return counts


def _fits(np: Any, rng: Any, pieces: list[tuple[float, float]]) -> tuple[Any, Any, Any, Any]:
    fit_locations = np.linspace(0, 1, ROWS)
    nodes, weights = np.polynomial.legendre.leggauss(5)
    nodes = (nodes + 1) / 2
    fit_bases = [_basis(np, fit_locations, degree) for degree in (2, 3)]
    validation_bases = [_basis(np, nodes, degree) for degree in (2, 3)]
    inverse_designs = [np.linalg.pinv(design) for design in fit_bases]
    first, second, predictions, measure = [], [], [], []
    blocks, extra = divmod(FITTING // ROWS, len(pieces))
    for index, (left, right) in enumerate(pieces):
        count = blocks + (index < extra)
        locations = left + (right - left) * fit_locations
        truth = np.array([_zdt3_slice(float(value)) for value in locations])
        noisy = truth + rng.normal(0, NOISE, size=(count, ROWS))
        means = noisy.mean(axis=0)
        first.append(validation_bases[0] @ inverse_designs[0] @ means)
        second.append(validation_bases[1] @ inverse_designs[1] @ means)
        validation_locations = left + (right - left) * nodes
        predictions.append(np.array([_zdt3_slice(float(value)) for value in validation_locations]))
        measure.append(weights * (right - left) * validation_locations)
    return np.concatenate(first), np.concatenate(second), np.concatenate(predictions), np.concatenate(measure)


def _sequential(np: Any, stats: Any, rng: Any, contrasts: Any, truth: Any, offset: float) -> tuple[float | None, int]:
    checkpoints = (32, 64, 128, 256, 512, 1_024)
    counts = [_allocation(np, contrasts, True, budget) for budget in checkpoints]
    cumulative = (truth[:, None] + rng.normal(0, NOISE, (len(truth), int(counts[-1].max())))).cumsum(axis=1)
    for level, (group, budget) in enumerate(zip(counts, checkpoints, strict=True)):
        observed = cumulative[np.arange(len(truth)), group - 1] / group
        estimate = offset - 2 * float(contrasts @ observed)
        variance = 4 * NOISE**2 * float(np.sum(contrasts**2 / group))
        error = 6 * 0.05 / (pi * (level + 1)) ** 2
        radius = float(stats.norm.isf(error / 2)) * sqrt(variance)
        if abs(estimate) > radius:
            return estimate, budget
    return None, checkpoints[-1]


def _exact_integer_design() -> None:
    # Enumerate the first two counts, then take the most affordable third reads.
    for budget in (200, 203):
        designs = []
        for first in range(1, budget - 12):
            for second in range(1, (budget - first - 9) // 4 + 1):
                third = (budget - first - 4 * second) // 9
                variance_factor = Fraction(9, first) + Fraction(16, second) + Fraction(9, third)
                designs.append((variance_factor, (first, second, third)))
        fixed_factor, counts = min(designs)
        continuous_factor = Fraction(20**2, budget)
        if budget == 200:
            assert counts == (30, 20, 10) and fixed_factor == continuous_factor
        else:
            assert fixed_factor > continuous_factor
        error = NormalDist().cdf(-2.4 / (2 * 0.8 * sqrt(fixed_factor)))
        print(f"integer_optimum={counts} budget={budget} gap={fixed_factor - continuous_factor} gaussian_minimax_error={error:.5f}")


def _joint_measurement_design() -> None:
    for budget in (1, 8):
        designs = []
        for paired in range(budget // 2 + 1):
            for first in range(budget - 2 * paired + 1):
                second = budget - 2 * paired - first
                left = first + Fraction(16 * paired, 7)
                right = second + Fraction(16 * paired, 7)
                cross = Fraction(-12 * paired, 7)
                determinant = left * right - cross**2
                if determinant > 0:
                    variance = (left + right + 2 * cross) / determinant
                    designs.append((variance, (first, second, paired)))
        if budget == 1:
            assert not designs
            print("joint_budget=1 identifiable=False")
        else:
            result = min(designs)
            assert result == (Fraction(1, 8), (0, 0, 4))
            assert min(variance for variance, counts in designs if counts[2] == 0) == Fraction(1, 2)
            print(f"joint_budget={budget} optimal_counts={result[1]} variance={result[0]} separate_variance=1/2")


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    sequential_rng = np.random.default_rng(SEED + 1)
    stats = import_module("scipy.stats")
    pieces = _components(_query("adaptive", STRUCTURE, _zdt3_slice))
    errors: list[list[float]] = [[], []]
    regrets: list[list[float]] = [[], []]
    wrong = [0, 0]
    covered = [0, 0]
    sequential_calls = []
    resolved = sequential_wrong = 0
    print(f"seed={SEED} trials={TRIALS} structural={STRUCTURE} fit={FITTING} validation={VALIDATION} noise={NOISE:g}")
    for _ in range(TRIALS):
        first, second, truth, weights = _fits(np, rng, pieces)
        contrasts = weights * (first - second)
        offset = float(weights @ (first**2 - second**2))
        difference = float(weights @ ((first - truth)**2 - (second - truth)**2))
        assert np.isclose(difference, offset - 2 * contrasts @ truth)
        counts = [_allocation(np, contrasts, optimal) for optimal in (False, True)]
        assert all(int(group.sum()) == VALIDATION for group in counts)
        repeats = truth[:, None] + rng.normal(0, NOISE, size=(len(truth), max(int(n.max()) for n in counts)))
        cumulative = repeats.cumsum(axis=1)
        for index, group in enumerate(counts):
            observed = cumulative[np.arange(len(truth)), group - 1] / group
            estimate = offset - 2 * float(contrasts @ observed)
            variance = 4 * NOISE**2 * float(np.sum(contrasts**2 / group))
            failed = estimate * difference < 0
            wrong[index] += failed
            covered[index] += abs(estimate - difference) <= 1.96 * sqrt(variance)
            errors[index].append(variance)
            regrets[index].append(abs(difference) if failed else 0.0)
        assert errors[1][-1] <= errors[0][-1] + 1e-14
        sequential_estimate, cost = _sequential(np, stats, sequential_rng, contrasts, truth, offset)
        sequential_calls.append(cost)
        if sequential_estimate is not None:
            resolved += 1
            sequential_wrong += sequential_estimate * difference < 0
    print("validation_policy median_variance wrong_decisions covered_intervals mean_regret")
    for index, label in enumerate(("equal", "paired_optimal")):
        print(label, f"{median(errors[index]):.10g}", wrong[index], covered[index], f"{sum(regrets[index]) / TRIALS:.8g}")
    print(f"sequential_resolved={resolved} sequential_wrong={sequential_wrong} median_calls={median(sequential_calls):g}")
    _exact_integer_design()
    _joint_measurement_design()


if __name__ == "__main__":
    main()
