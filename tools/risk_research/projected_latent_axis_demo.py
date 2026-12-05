"""Replay hard-budget axis and scale estimation with Gaussian reading noise."""

from __future__ import annotations

from importlib import import_module
from math import ceil, log2, sqrt
from statistics import fmean, median
from typing import Any

BUDGET = 16_384
CAP = 128
TRIALS = 96


def _batches(
    rng: Any, width: float, dimension: int, depth: int, blocks: int
) -> tuple[Any, Any]:
    labels = rng.integers(-1, 3, size=(2, blocks))
    labels[labels == 2] = 0
    difference = width * (labels[0] - labels[1])
    left_count = depth // 2
    left = sqrt(2 / left_count) * rng.standard_normal((blocks, dimension))
    right = sqrt(2 / (depth - left_count)) * rng.standard_normal((blocks, dimension))
    left[:, 0] += difference
    right[:, 0] += difference
    return left, right


def _estimate(
    np: Any, rng: Any, width: float, dimension: int, depth: int, blocks: int
) -> tuple[float, float]:
    left, right = _batches(rng, width, dimension, depth, blocks)
    cross = left.T @ right
    eigenvalues, eigenvectors = np.linalg.eigh((cross + cross.T) / (4 * blocks))
    return max(0.0, float(eigenvalues[-1])), float(eigenvectors[0, -1] ** 2)


def _adaptive(np: Any, rng: Any, width: float, dimension: int) -> tuple[float, float, int, int]:
    depth, paid = 2, 0
    while depth < CAP:
        confidence = max(0, ceil(log2(BUDGET / (dimension * depth))))
        blocks = 4 * dimension + 6 * confidence
        charge = 2 * depth * blocks
        if paid + charge > BUDGET // 2:
            break
        left, right = _batches(rng, width, dimension, depth, blocks)
        variance = float(np.sum(left * right) / (2 * blocks))
        paid += charge
        if variance > sqrt(dimension) / depth:
            break
        depth = min(2 * depth, CAP)
    variance, overlap = _estimate(
        np, rng, width, dimension, depth, (BUDGET - paid) // (2 * depth)
    )
    return variance, overlap, depth, paid


def _root_loss(estimate: float, truth: float, squared_overlap: float) -> float:
    return max(0.0, estimate + truth - 2 * sqrt(estimate * truth) * squared_overlap)


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(628131)
    print(f"seed=628131 raw_budget={BUDGET} cap={CAP} trials={TRIALS} numpy={np.__version__}")
    print("dimension width adaptive_depth common_depth pilot_readings adaptive_loss common_loss")
    for dimension in (8, 24):
        common_depth = max(2, round((BUDGET / dimension) ** (1 / 3)))
        for width in (0.0, 0.16, 0.64):
            adaptive_loss, common_loss, depths, charges = [], [], [], []
            truth = width**2 / 2
            for _ in range(TRIALS):
                variance, overlap, depth, paid = _adaptive(np, rng, width, dimension)
                adaptive_loss.append(_root_loss(variance, truth, overlap))
                depths.append(depth)
                charges.append(paid)
                variance, overlap = _estimate(
                    np, rng, width, dimension, common_depth, BUDGET // (2 * common_depth)
                )
                common_loss.append(_root_loss(variance, truth, overlap))
            print(
                dimension, width, median(depths), common_depth, median(charges),
                f"{fmean(adaptive_loss):.7g}", f"{fmean(common_loss):.7g}",
            )


if __name__ == "__main__":
    main()
