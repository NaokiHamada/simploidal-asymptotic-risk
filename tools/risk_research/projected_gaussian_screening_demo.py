"""Compare response-screened repeats to a common-depth Gaussian PCA design."""

from __future__ import annotations

from importlib import import_module
from math import sqrt
from statistics import fmean
from typing import Any

BUDGET = 32_768
TRIALS = 256
SEED = 2_294_353


def _site_means(rng: Any, dimension: int, sites: int, depth: int) -> Any:
    means = rng.standard_normal((sites, dimension)) / sqrt(depth)
    means[:, 0] += rng.standard_normal(sites)
    return means


def _leading_line(np: Any, observations: Any) -> Any:
    return np.linalg.eigh(observations.T @ observations)[1][:, -1]


def _projector_loss(line: Any) -> float:
    return max(0.0, 2 * (1 - float(line[0]) ** 2))


def _screened_trial(
    np: Any, rng: Any, dimension: int, cap: int
) -> tuple[float, int, int]:
    pilot_sites = BUDGET // 8
    screened_sites = BUDGET // 4
    available = BUDGET - pilot_sites - screened_sites
    retained = max(8, (available + cap - 2) // (cap - 1))
    depth = min(cap - 1, available // retained)
    assert retained <= screened_sites and depth >= 1
    assert pilot_sites + screened_sites + retained * depth <= BUDGET

    pilot = _leading_line(np, _site_means(rng, dimension, pilot_sites, 1))
    latent = rng.standard_normal(screened_sites)
    first = rng.standard_normal((screened_sites, dimension))
    first[:, 0] += latent
    scores = first @ pilot
    selected = np.argpartition(np.abs(scores), -retained)[-retained:]
    signs = np.sign(scores[selected])
    # The average of the independent follow-up errors has this exact law.
    signed_average = rng.standard_normal(dimension) / sqrt(retained * depth)
    signed_average[0] += np.mean(latent[selected] * signs)
    direction = signed_average / np.linalg.norm(signed_average)
    return _projector_loss(direction), retained, depth


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print(f"seed={SEED} raw_budget={BUDGET} trials={TRIALS} numpy={np.__version__}")
    print("dimension cap retained followup_depth screened_loss fixed_depth fixed_loss")
    for dimension in (4, 16):
        for cap in (4, 64, 512, 4_096):
            fixed_depth = min(cap, 16)
            fixed_sites = BUDGET // fixed_depth
            selected_losses, fixed_losses = [], []
            for _ in range(TRIALS):
                selected_loss, retained, depth = _screened_trial(np, rng, dimension, cap)
                selected_losses.append(selected_loss)
                fixed_means = _site_means(rng, dimension, fixed_sites, fixed_depth)
                fixed_losses.append(_projector_loss(_leading_line(np, fixed_means)))
            print(
                dimension, cap, retained, depth, f"{fmean(selected_losses):.7g}",
                fixed_depth, f"{fmean(fixed_losses):.7g}",
            )


if __name__ == "__main__":
    main()

