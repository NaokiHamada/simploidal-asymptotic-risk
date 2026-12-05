"""Replay confidence-calibrated structural queries on noisy ZDT3 values."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from importlib import import_module
from math import log, sqrt
from statistics import median

from tools.risk_research.zdt3_dominance_certificates_demo import _lipschitz, _overlap, _reference, _zdt3_slice

BUDGET = 512
TRIALS = 40
SEED = 2_539_142
NOISE = 0.005
FAILURE = 0.05
TOLERANCE = 0.06


@dataclass(frozen=True)
class Cell:
    left: float
    right: float
    lower: float
    right_upper: float
    left_radius: float
    right_radius: float
    geometric_width: float
    prefix_upper: float

    @property
    def dominated(self) -> bool:
        return self.lower > self.prefix_upper


def _radius(count: int, noise: float, budget: int, failure: float) -> float:
    return noise * sqrt(2 * log(2 * budget**2 / failure) / count)


def _cells(
    sites: dict[float, tuple[float, int]], noise: float, budget: int, failure: float, bias: float
) -> list[Cell]:
    ordered = [
        (point, total / count, _radius(count, noise, budget, failure))
        for point, (total, count) in sorted(sites.items())
    ]
    witness = ordered[0][1] + ordered[0][2]
    cells = []
    for (left, first, first_radius), (right, second, second_radius) in zip(ordered[:-1], ordered[1:], strict=True):
        witness = min(witness, first + first_radius)
        width = _lipschitz(right) * (right - left)
        lower = (first + second - first_radius - second_radius - width) / 2 - bias
        cells.append(Cell(left, right, lower, second + second_radius, first_radius, second_radius, width, witness))
    return cells


def _query(
    policy: str,
    evaluate: Callable[[float], float],
    *,
    budget: int = BUDGET,
    noise: float = NOISE,
    failure: float = FAILURE,
    bias: float = 0.0,
) -> dict[float, tuple[float, int]]:
    sites: dict[float, tuple[float, int]] = {}

    def read(point: float) -> None:
        total, count = sites.get(point, (0.0, 0))
        sites[point] = (total + evaluate(point), count + 1)

    if policy in ("uniform_t", "fixed_repeats"):
        repeats = 4 if policy == "fixed_repeats" else 1
        count, extra = divmod(budget, repeats)
        for i in range(count):
            point = sqrt(i / (count - 1))
            for _ in range(repeats + (i < extra)):
                read(point)
        return sites

    read(0.0)
    read(1.0)
    for _ in range(budget - 2):
        cell = max(
            (cell for cell in _cells(sites, noise, budget, failure, bias) if not cell.dominated),
            key=lambda cell: cell.geometric_width + cell.left_radius + cell.right_radius,
        )
        if cell.geometric_width >= cell.left_radius + cell.right_radius:
            read((cell.left + cell.right) / 2)
        else:
            read(cell.left if cell.left_radius >= cell.right_radius else cell.right)
    return sites


def _score(
    sites: dict[float, tuple[float, int]],
    reference: list[tuple[float, float]],
    *,
    budget: int = BUDGET,
    noise: float = NOISE,
    failure: float = FAILURE,
    bias: float = 0.0,
    tolerance: float = TOLERANCE,
) -> tuple[float, int, bool]:
    cells = _cells(sites, noise, budget, failure, bias)
    excluded = [(cell.left**2, cell.right**2) for cell in cells if cell.dominated]
    known_front_length = sum(right - left for left, right in reference)
    false_exclusion = any(_overlap(interval, chart) > 1e-9 for interval in excluded for chart in reference)
    certified = sum(right - left for left, right in excluded)
    total, count = sites[0.0]
    lower = total / count - _radius(count, noise, budget, failure) - bias
    represented = {0}
    for cell in cells:
        if not cell.dominated:
            lower = min(lower, cell.lower)
        if cell.right_upper - lower <= tolerance:
            represented.update(i for i, (left, right) in enumerate(reference) if left < cell.right**2 <= right)
    return certified / (1 - known_front_length), len(represented), false_exclusion


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    rng = np.random.default_rng(SEED)
    truth = _reference(np, scipy)
    errors = rng.normal(0, NOISE, (TRIALS, BUDGET))
    print(f"seed={SEED} budget={BUDGET} trials={TRIALS} noise={NOISE:g} objective_tolerance={TOLERANCE:g}")
    print("policy median_sites median_dominated_share median_components false_exclusions")
    for policy in ("uniform_t", "fixed_repeats", "adaptive"):
        counts, coverage, components = [], [], []
        failures = 0
        for trial in errors:
            stream = iter(trial)

            def oracle(point: float) -> float:
                return _zdt3_slice(point) + float(next(stream))

            sites = _query(policy, oracle)
            assert sum(count for _, count in sites.values()) == BUDGET
            share, represented, false_exclusion = _score(sites, truth)
            counts.append(len(sites))
            coverage.append(share)
            components.append(represented)
            failures += false_exclusion
        print(policy, median(counts), f"{median(coverage):.5f}", median(components), failures)


if __name__ == "__main__":
    main()
