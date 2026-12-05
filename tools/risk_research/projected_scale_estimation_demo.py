"""Compare two scale pilots with a common-depth estimator at a hard budget."""

from __future__ import annotations

from importlib import import_module
from math import ceil, log2, sqrt
from statistics import fmean, median
from typing import Any

BUDGET = 65_536
CAP = 1_024
TRIALS = 256


def _blocks(np: Any, rng: Any, width: float, depth: int, count: int) -> Any:
    labels = rng.integers(-1, 3, size=(2, count))
    labels[labels == 2] = 0
    latent_difference = width * (labels[0] - labels[1])
    half = depth // 2
    left = latent_difference + sqrt(2 / half) * rng.standard_normal(count)
    right = latent_difference + sqrt(2 / (depth - half)) * rng.standard_normal(count)
    return left * right / 2


def _adaptive(np: Any, rng: Any, width: float, threshold: float) -> tuple[float, int, int]:
    depth, paid = 2, 0
    terminal = min(CAP, BUDGET // 8)
    while depth < terminal:
        groups = 3 + 2 * ceil(log2(BUDGET / depth) / 8)
        count = 12 * groups
        cost = 2 * depth * count
        if paid + cost > BUDGET // 2:
            break
        estimates = _blocks(np, rng, width, depth, count).reshape(groups, 12).mean(axis=1)
        paid += cost
        if np.median(estimates) > threshold / depth:
            break
        depth = min(2 * depth, terminal)
    count = (BUDGET - paid) // (2 * depth)
    mean = float(_blocks(np, rng, width, depth, count).mean())
    return sqrt(max(0.0, mean)), depth, paid


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(632019)
    common_depth = round(BUDGET ** (1 / 3))
    print(f"seed=632019 raw_budget={BUDGET} cap={CAP} trials={TRIALS} numpy={np.__version__}")
    print("width half_depth unit_depth half_pilot unit_pilot half_mse unit_mse common_mse")
    for width in (0.0, 0.08, 0.25, 0.8):
        target = width / sqrt(2)
        half_error, unit_error, common_error = [], [], []
        half_depth, unit_depth, half_paid, unit_paid = [], [], [], []
        for _ in range(TRIALS):
            estimate, depth, paid = _adaptive(np, rng, width, 0.5)
            half_error.append((estimate - target) ** 2)
            half_depth.append(depth)
            half_paid.append(paid)

            estimate, depth, paid = _adaptive(np, rng, width, 1.0)
            unit_error.append((estimate - target) ** 2)
            unit_depth.append(depth)
            unit_paid.append(paid)

            common_mean = float(
                _blocks(np, rng, width, common_depth, BUDGET // (2 * common_depth)).mean()
            )
            common_error.append((sqrt(max(0.0, common_mean)) - target) ** 2)

        print(
            width, median(half_depth), median(unit_depth), median(half_paid), median(unit_paid),
            f"{fmean(half_error):.7g}", f"{fmean(unit_error):.7g}", f"{fmean(common_error):.7g}",
        )


if __name__ == "__main__":
    main()
