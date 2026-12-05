"""Replay learning and probing an unknown ZDT3 efficient slice."""

from __future__ import annotations

from importlib import import_module
from math import pi, sin, sqrt
from statistics import median
from typing import Any

from tools.risk_research.noisy_zdt3_dominance_demo import _query, _score
from tools.risk_research.zdt3_dominance_certificates_demo import _reference

SEED = 3_760_432
DIMENSION = 29
CURVATURE = 9 / DIMENSION
NOISE = 0.02
BUDGET = 640
TRIALS = 24
CALIBRATION_ERROR = 0.02
STRUCTURE_ERROR = 0.03
TOLERANCE = 0.14


class Oracle:
    def __init__(self, rng: Any, hidden: Any) -> None:
        self.rng = rng
        self.hidden = hidden
        self.calls = 0

    def read(self, t: float, z: Any) -> float:
        self.calls += 1
        displacement = z - self.hidden
        g = 1 + CURVATURE * float(displacement @ displacement)
        result = g - sqrt(t * g) - t * sin(10 * pi * t)
        return result + float(self.rng.normal(0, NOISE))


def _calibrate(np: Any, linalg: Any, stats: Any, oracle: Oracle, calls: int, policy: str) -> tuple[Any, float]:
    pairs = calls // 2
    if policy == "balanced":
        signs = linalg.hadamard(pairs)[:, :DIMENSION]
    else:
        signs = np.eye(DIMENSION)[np.arange(pairs) % DIMENSION]
    return _estimate(np, stats, oracle, signs)


def _estimate(np: Any, stats: Any, oracle: Oracle, signs: Any) -> tuple[Any, float]:
    differences = np.array([oracle.read(0, (1 + sign) / 2) - oracle.read(0, (1 - sign) / 2) for sign in signs])
    counts = (signs * signs).sum(axis=0)
    raw = 0.5 - (signs.T @ differences) / (2 * CURVATURE * counts)
    estimate = np.clip(raw, 0, 1)
    variance_upper = NOISE**2 / (2 * CURVATURE**2 * float(counts.min()))
    geometric_error = variance_upper * float(stats.chi2.ppf(1 - CALIBRATION_ERROR, DIMENSION))
    return estimate, geometric_error


def _grouped_signs(np: Any, linalg: Any, maximum_changes: int, pairs: int) -> Any:
    group_count = (DIMENSION + maximum_changes - 1) // maximum_changes
    groups = np.array_split(np.arange(DIMENSION), group_count)
    rows = []
    for group in groups:
        order = 1 << (len(group) - 1).bit_length()
        block = np.zeros((order, DIMENSION))
        block[:, group] = linalg.hadamard(order)[:, :len(group)]
        rows.append(np.tile(block, (pairs // (group_count * order), 1)))
    return np.concatenate(rows)


def _replay_limited_probes(np: Any, linalg: Any, stats: Any, rng: Any, hidden: Any) -> None:
    print("maximum_changed_coordinates calibration_calls median_slice_squared_error")
    for width in (1, 3, 8, DIMENSION):
        signs = _grouped_signs(np, linalg, width, 128)
        assert np.max(np.count_nonzero(signs, axis=1)) <= width
        errors = []
        for _ in range(96):
            oracle = Oracle(rng, hidden)
            fitted, _ = _estimate(np, stats, oracle, signs)
            assert oracle.calls == 2 * len(signs) <= 256
            errors.append(float(np.square(fitted - hidden).sum()))
        print(width, 2 * len(signs), f"{median(errors):.6f}")


def main() -> None:
    np = import_module("numpy")
    linalg = import_module("scipy.linalg")
    stats = import_module("scipy.stats")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(SEED)
    reference = _reference(np, optimize)
    hidden = rng.uniform(0.13, 0.87, DIMENSION)
    seeds = rng.integers(0, 2**63 - 1, TRIALS)
    print(f"seed={SEED} dimension={DIMENSION} budget={BUDGET} noise={NOISE} trials={TRIALS}")
    print("policy calibration median_slice_squared_error median_objective_allowance calibration_misses "
          "median_certified_dominated_share median_components false_exclusions")
    for calibration in (64, 128, 256):
        structure = BUDGET - calibration
        for policy in ("balanced", "coordinate"):
            errors, allowances, certificates, components = [], [], [], []
            misses = excluded = 0
            for seed in seeds:
                oracle = Oracle(np.random.default_rng(seed), hidden)
                fitted, upper = _calibrate(np, linalg, stats, oracle, calibration, policy)
                assert oracle.calls == calibration
                squared_error = float(np.square(fitted - hidden).sum())
                allowances.append(CURVATURE * upper)
                errors.append(squared_error)
                misses += squared_error > upper

                def read_slice(s: float) -> float:
                    return oracle.read(s**2, fitted)

                sites = _query(
                    "adaptive", read_slice, budget=structure, noise=NOISE,
                    failure=STRUCTURE_ERROR, bias=CURVATURE * upper,
                )
                assert oracle.calls == BUDGET
                share, represented, failure = _score(
                    sites, reference, budget=structure, noise=NOISE,
                    failure=STRUCTURE_ERROR, bias=CURVATURE * upper, tolerance=TOLERANCE,
                )
                certificates.append(share)
                components.append(represented)
                excluded += failure
            print(policy, calibration, f"{median(errors):.6f}", f"{median(allowances):.6f}", misses,
                  f"{median(certificates):.5f}", median(components), excluded)
    _replay_limited_probes(np, linalg, stats, rng, hidden)


if __name__ == "__main__":
    main()
