"""Replay shifted-center calibration of a coupled quadratic ZDT3 slice."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from itertools import product
from math import log, pi, sin, sqrt
from statistics import median
from typing import Any

from .noisy_zdt3_dominance_demo import _query, _score
from .zdt3_dominance_certificates_demo import _reference

SEED = 3_760_925
DIMENSION = 12
CURVATURE = 9 / DIMENSION
LOWER, UPPER = 0.7, 1.4
CONTRACTION = 1 - LOWER / UPPER
NOISE = 0.01
CALIBRATION_ERROR = 0.02
STRUCTURE_ERROR = 0.03
TOTAL_CALLS = 1024
TRIALS = 32
TOLERANCE = 0.14


class Oracle:
    def __init__(self, rng: Any, hidden: Any, hessian: Any) -> None:
        self.rng = rng
        self.hidden = hidden
        self.hessian = hessian
        self.calls = 0

    def read(self, t: float, z: Any) -> float:
        assert ((0 <= z) & (z <= 1)).all()
        self.calls += 1
        displacement = z - self.hidden
        g = 1 + CURVATURE * float(displacement @ self.hessian @ displacement)
        return g - sqrt(t * g) - t * sin(10 * pi * t) + float(self.rng.normal(0, NOISE))


def _gradient(np: Any, oracle: Oracle, signs: Any, center: Any, radius: float) -> Any:
    readings = np.array([
        oracle.read(0, center + radius * sign) - oracle.read(0, center - radius * sign)
        for sign in signs
    ])
    return signs.T @ readings / (4 * CURVATURE * radius * len(signs))


def _check_alias() -> None:
    first = Fraction(7, 10), Fraction(7, 50)
    second = Fraction(7, 5), Fraction(7, 50)

    def excess(position: Fraction, state: tuple[Fraction, Fraction]) -> Fraction:
        curvature, slope = state
        return curvature * (position - slope / curvature) ** 2

    for radius in (Fraction(), Fraction(1, 8), Fraction(1, 4), Fraction(1, 2)):
        for x, y in product((-radius, radius), repeat=2):
            assert excess(x, first) + excess(y, second) == excess(x, second) + excess(y, first)


def _schedule(block_rows: int, budget: int) -> tuple[tuple[int, ...], float]:
    total_blocks = budget // (4 * block_rows)
    assert budget == 4 * block_rows * total_blocks
    candidates = []
    for steps in range(1, total_blocks + 1):
        weights = [CONTRACTION ** (2 * (steps - step - 1)) for step in range(steps)]
        repetitions = [1] * steps
        for _ in range(total_blocks - steps):
            site = max(range(steps), key=lambda j: weights[j] / (repetitions[j] * (repetitions[j] + 1)))
            repetitions[site] += 1
        rows = tuple(block_rows * copies for copies in repetitions)
        variance = (10 * NOISE**2 / (CURVATURE * UPPER) ** 2) * sum(
            weight / count for weight, count in zip(weights, rows, strict=True)
        )
        mean_square = DIMENSION * (CONTRACTION ** (2 * steps) / 4 + variance)
        bound = (sqrt(mean_square) + sqrt(2 * variance * log(1 / CALIBRATION_ERROR))) ** 2
        candidates.append((bound, rows))
    bound, rows = min(candidates)
    return rows, bound


def _calibrate(np: Any, oracle: Oracle, signs: Any, schedule: tuple[int, ...]) -> Any:
    center = np.full(DIMENSION, 0.5)
    current = center
    for n in schedule:
        block = np.tile(signs, (n // len(signs), 1))
        shifted = _gradient(np, oracle, block, (center + current) / 2, 0.25)
        origin = _gradient(np, oracle, block, center, 0.25)
        current = np.clip(current - (2 * shifted - origin) / UPPER, 0, 1)
    return current


def main() -> None:
    _check_alias()
    np = import_module("numpy")
    linalg = import_module("scipy.linalg")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(SEED)
    rotation, _ = np.linalg.qr(rng.normal(size=(DIMENSION, DIMENSION)))
    hessian = (rotation * np.linspace(LOWER, UPPER, DIMENSION)) @ rotation.T
    hidden = rng.uniform(0.02, 0.98, DIMENSION)
    reference = _reference(np, optimize)
    seeds = rng.integers(0, 2**63 - 1, TRIALS)
    block_rows = 1 << (DIMENSION - 1).bit_length()
    signs = linalg.hadamard(block_rows)[:, :DIMENSION]
    print(f"seed={SEED} dimension={DIMENSION} budget={TOTAL_CALLS} noise={NOISE} trials={TRIALS}")
    print("calibration steps shifted_median vertex_median calibration_misses allowance "
          "median_certified_share median_components false_exclusions")
    for budget in (128, 256, 512):
        schedule, bound = _schedule(block_rows, budget)
        allowance = CURVATURE * UPPER * bound
        vertex_signs = np.tile(signs, (budget // (2 * block_rows), 1))
        shifted_errors, vertex_errors, certificates, components = [], [], [], []
        misses = excluded = 0
        for seed in seeds:
            shifted = Oracle(np.random.default_rng(seed), hidden, hessian)
            fitted = _calibrate(np, shifted, signs, schedule)
            assert shifted.calls == budget
            error = float(np.square(fitted - hidden).sum())
            shifted_errors.append(error)
            misses += error > bound

            vertex = Oracle(np.random.default_rng(seed), hidden, hessian)
            contrast = _gradient(np, vertex, vertex_signs, np.full(DIMENSION, 0.5), 0.5)
            vertex_fit = np.clip(0.5 - contrast, 0, 1)
            vertex_errors.append(float(np.square(vertex_fit - hidden).sum()))
            assert vertex.calls == budget

            def read_slice(s: float) -> float:
                return shifted.read(s**2, fitted)

            structure = TOTAL_CALLS - budget
            sites = _query("adaptive", read_slice, budget=structure, noise=NOISE,
                           failure=STRUCTURE_ERROR, bias=allowance)
            assert shifted.calls == TOTAL_CALLS
            share, represented, failure = _score(
                sites, reference, budget=structure, noise=NOISE,
                failure=STRUCTURE_ERROR, bias=allowance, tolerance=TOLERANCE,
            )
            certificates.append(share)
            components.append(represented)
            excluded += failure
        print(budget, len(schedule), f"{median(shifted_errors):.6f}", f"{median(vertex_errors):.6f}",
              misses, f"{allowance:.6f}", f"{median(certificates):.5f}", median(components), excluded)


if __name__ == "__main__":
    main()
