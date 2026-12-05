"""Compare depth allocations for known axes in separated scale bands."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from statistics import fmean
from typing import Any

from tools.risk_research.projected_reference_scale_allocation import SiteDesign, round_allocation

BUDGET = 16_384
CAP = 64
TRIALS = 128


def _loss(np: Any, rng: Any, scales: Any, schedule: dict[int, int]) -> float:
    weighted = np.zeros_like(scales)
    total_weights = np.zeros_like(scales)
    for depth, blocks in schedule.items():
        labels = rng.integers(-1, 3, size=(2, blocks, scales.size))
        labels[labels == 2] = 0
        signal = (labels[0] - labels[1]) * np.sqrt(scales)
        half = depth // 2
        left = signal + np.sqrt(2 / half) * rng.standard_normal(signal.shape)
        right = signal + np.sqrt(2 / (depth - half)) * rng.standard_normal(signal.shape)
        weight = (scales + 1 / depth) ** -2
        weighted += ((left * right) / 2).sum(axis=0) * weight
        total_weights += blocks * weight
    estimate = np.sqrt(np.maximum(weighted / total_weights, 0))
    return float(np.sum((estimate - np.sqrt(scales / 2)) ** 2))


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(130619)
    scales = 0.5 ** np.arange(1, 7)
    depths = np.arange(2, CAP + 1)
    information = np.minimum(1, (scales[:, None] * depths[None, :]) ** 2)
    normalized = information * BUDGET / depths

    def objective(share: Any) -> float:
        return float(np.sum(scales / (1 + normalized @ share)))

    def jacobian(share: Any) -> Any:
        return -(scales / (1 + normalized @ share) ** 2) @ normalized

    result = optimize.minimize(
        objective,
        np.full(depths.size, 1 / depths.size),
        jac=jacobian,
        bounds=[(0, 1)] * depths.size,
        constraints=[{"type": "eq", "fun": lambda share: np.sum(share) - 1}],
        method="SLSQP",
        options={"ftol": 1e-14, "maxiter": 1000},
    )
    if not result.success:
        raise RuntimeError(result.message)

    fractional = [
        (SiteDesign(int(depth), 1, Fraction(int(depth)), Fraction(1, int(depth))),
         Fraction(str(max(0.0, share) * BUDGET / depth)))
        for depth, share in zip(depths, result.x, strict=True)
    ]
    groups = round_allocation(fractional, Fraction(BUDGET), group_size=2)
    mixed = {design.resets: count for design, count in groups.items()}
    common_scores = np.sum(scales[:, None] / (1 + normalized), axis=0)
    depth = int(depths[int(np.argmin(common_scores))])
    common = {depth: BUDGET // (2 * depth)}

    print(f"seed=130619 raw_budget={BUDGET} cap={CAP} trials={TRIALS}")
    print("optimized_proxy", f"{result.fun:.7g}", "best_common_proxy", f"{min(common_scores):.7g}")
    print("optimized_depth_blocks", sorted(mixed.items()))
    print("common_depth_blocks", common)
    print("optimized_mse", f"{fmean(_loss(np, rng, scales, mixed) for _ in range(TRIALS)):.7g}")
    print("common_mse", f"{fmean(_loss(np, rng, scales, common) for _ in range(TRIALS)):.7g}")


if __name__ == "__main__":
    main()
