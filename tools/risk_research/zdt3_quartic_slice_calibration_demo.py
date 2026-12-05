"""Replay two-radius calibration of a ZDT3 slice with unknown quartic terms."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from itertools import product
from math import pi, sin, sqrt
from statistics import median
from typing import Any

from .noisy_zdt3_dominance_demo import _query, _score
from .zdt3_dominance_certificates_demo import _reference

SEED = 3_760_924
DIMENSION = 29
CURVATURE = 9 / DIMENSION
NOISE = 0.01
CALIBRATION_ERROR = 0.02
STRUCTURE_ERROR = 0.03
TOTAL_CALLS = 1024
TRIALS = 32
TOLERANCE = 0.14


class Oracle:
    def __init__(self, rng: Any, hidden: Any, quartic: Any) -> None:
        self.rng = rng
        self.hidden = hidden
        self.quartic = quartic
        self.calls = 0

    def read(self, t: float, z: Any) -> float:
        self.calls += 1
        squared = (z - self.hidden) ** 2
        g = 1 + CURVATURE * float((squared * (1 + self.quartic * squared)).sum())
        return g - sqrt(t * g) - t * sin(10 * pi * t) + float(self.rng.normal(0, NOISE))


def _contrast(np: Any, oracle: Oracle, signs: Any, radius: float) -> Any:
    readings = np.array([
        oracle.read(0, 0.5 + radius * sign) - oracle.read(0, 0.5 - radius * sign)
        for sign in signs
    ])
    return -(signs.T @ readings) / (4 * CURVATURE * radius * len(signs))


def _estimate(np: Any, outer: Any, inner: Any) -> Any:
    basic = (4 * inner - outer) / 3
    quartic = (8 / 3) * (outer - inner)
    same_sign = np.maximum(0, np.sign(basic) * quartic)
    magnitude = 2 * np.abs(basic) / (1 + np.sqrt(1 + 8 * same_sign * np.abs(basic)))
    return 0.5 + np.sign(basic) * np.minimum(0.5, magnitude)


def _check_alias() -> None:
    """Check identical corner responses despite distinct minimizing slices."""
    first = Fraction(1, 4), Fraction()
    second = Fraction(1, 5), Fraction(25, 58)

    def excess(z: int, state: tuple[Fraction, Fraction]) -> Fraction:
        offset, quartic = state
        squared = (z - Fraction(1, 2) - offset) ** 2
        return squared + quartic * squared**2

    for x, y in product((0, 1), repeat=2):
        assert excess(x, first) + excess(y, second) == excess(x, second) + excess(y, first)


def main() -> None:
    _check_alias()
    np = import_module("numpy")
    linalg = import_module("scipy.linalg")
    stats = import_module("scipy.stats")
    optimize = import_module("scipy.optimize")
    offsets = np.linspace(-0.5, 0.5, 11)[:, None]
    products = offsets * np.linspace(0, 1, 7)[None, :]
    basic = offsets + 2 * products * offsets**2
    recovered = _estimate(np, basic + products / 2, basic + products / 8)
    np.testing.assert_allclose(recovered, np.broadcast_to(0.5 + offsets, recovered.shape), atol=1e-15)

    rng = np.random.default_rng(SEED)
    reference = _reference(np, optimize)
    hidden = rng.uniform(0.12, 0.88, DIMENSION)
    quartic = rng.uniform(0.35, 1, DIMENSION)
    seeds = rng.integers(0, 2**63 - 1, TRIALS)
    quantile = float(stats.chi2.ppf(1 - CALIBRATION_ERROR, 2 * DIMENSION))
    block_rows = 1 << (DIMENSION - 1).bit_length()
    base_signs = linalg.hadamard(block_rows)[:, :DIMENSION]
    print(f"seed={SEED} dimension={DIMENSION} budget={TOTAL_CALLS} noise={NOISE} trials={TRIALS}")
    print("calibration outer_rows inner_rows equal_median allocated_median vertex_median calibration_misses allowance "
          "median_certified_share median_components false_exclusions")

    for budget in (128, 256, 512):
        signs = linalg.hadamard(budget // 4)[:, :DIMENSION]
        vertex_signs = linalg.hadamard(budget // 2)[:, :DIMENSION]
        pairs = budget // 2

        def cost(outer_count: int) -> Fraction:
            return Fraction(100, outer_count) + Fraction(1024, pairs - outer_count)

        outer_rows = min(range(block_rows, pairs, block_rows), key=cost)
        inner_rows = pairs - outer_rows
        variance = float(cost(outer_rows)) * NOISE**2 / (72 * CURVATURE**2)
        assert cost(outer_rows) <= cost(budget // 4)
        error_bound = variance * quantile
        allowance = 2 * CURVATURE * error_bound
        outer_signs = np.tile(base_signs, (outer_rows // block_rows, 1))
        inner_signs = np.tile(base_signs, (inner_rows // block_rows, 1))
        equal_errors, calibrated_errors, vertex_errors, certificates, components = [], [], [], [], []
        misses = excluded = 0
        for seed in seeds:
            equal = Oracle(np.random.default_rng(seed), hidden, quartic)
            equal_outer = _contrast(np, equal, signs, 0.5)
            equal_inner = _contrast(np, equal, signs, 0.25)
            equal_errors.append(float(np.square(_estimate(np, equal_outer, equal_inner) - hidden).sum()))
            assert equal.calls == budget

            calibrated = Oracle(np.random.default_rng(seed), hidden, quartic)
            outer = _contrast(np, calibrated, outer_signs, 0.5)
            inner = _contrast(np, calibrated, inner_signs, 0.25)
            fitted = _estimate(np, outer, inner)
            assert calibrated.calls == budget
            error = float(np.square(fitted - hidden).sum())
            calibrated_errors.append(error)
            misses += error > error_bound

            vertex = Oracle(np.random.default_rng(seed), hidden, quartic)
            vertex_fit = np.clip(0.5 + _contrast(np, vertex, vertex_signs, 0.5), 0, 1)
            vertex_errors.append(float(np.square(vertex_fit - hidden).sum()))
            assert vertex.calls == budget

            def read_slice(s: float) -> float:
                return calibrated.read(s**2, fitted)

            structure = TOTAL_CALLS - budget
            sites = _query("adaptive", read_slice, budget=structure, noise=NOISE,
                           failure=STRUCTURE_ERROR, bias=allowance)
            assert calibrated.calls == TOTAL_CALLS
            share, represented, failure = _score(
                sites, reference, budget=structure, noise=NOISE,
                failure=STRUCTURE_ERROR, bias=allowance, tolerance=TOLERANCE,
            )
            certificates.append(share)
            components.append(represented)
            excluded += failure
        print(budget, outer_rows, inner_rows, f"{median(equal_errors):.6f}",
              f"{median(calibrated_errors):.6f}", f"{median(vertex_errors):.6f}",
              misses, f"{allowance:.6f}", f"{median(certificates):.5f}", median(components), excluded)


if __name__ == "__main__":
    main()
