"""Compare response-screened repeats to a common-depth Gaussian PCA design."""

from __future__ import annotations

from importlib import import_module
from math import ceil, sqrt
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

    _weak_pilot_report(np)


def _weak_pilot_trial(
    np: Any, rng: Any, dimension: int, variance: float, cap: int
) -> tuple[float, float, int, int]:
    pilot_depth = min(cap, BUDGET // 32)
    pilot_sites = BUDGET // (4 * pilot_depth)
    pilot_means = rng.standard_normal((pilot_sites, dimension)) / sqrt(pilot_depth)
    pilot_means[:, 0] += sqrt(variance) * rng.standard_normal(pilot_sites)
    right = _leading_line(np, pilot_means.T)
    pilot = pilot_means.T @ right
    pilot /= np.linalg.norm(pilot)
    overlap = float(pilot[0] ** 2)

    ratio = dimension / (BUDGET * variance)
    screening_depth = ceil((1 + ratio) / variance)
    screened_sites = BUDGET // (4 * screening_depth)
    available = BUDGET - pilot_sites * pilot_depth - screened_sites * screening_depth
    available_per_site = cap - screening_depth
    retained = max(4, ceil(available / available_per_site))
    followup_depth = min(available_per_site, available // retained)
    assert retained <= screened_sites and followup_depth >= 1
    assert retained * followup_depth <= available

    latent = sqrt(variance) * rng.standard_normal(screened_sites)
    scores = pilot[0] * latent + rng.standard_normal(screened_sites) / sqrt(screening_depth)
    selected = np.argpartition(np.abs(scores), -retained)[-retained:]
    signs = np.sign(scores[selected])
    result = rng.standard_normal(dimension) / sqrt(retained * followup_depth)
    result[0] += np.mean(latent[selected] * signs)
    direction = result / np.linalg.norm(result)
    return _projector_loss(direction), overlap, retained, followup_depth


def _weak_pilot_report(np: Any) -> None:
    rng = np.random.default_rng(4_253_039)
    trials = 128
    dimension = 3_072
    variance = 1 / 16
    print(f"weak pilot seed=4253039 trials={trials} d={dimension} variance={variance}")
    print("cap retained followup_depth pilot_overlap screened_loss fixed_loss")
    for cap in (1_024, 8_192, 32_768):
        fixed_depth = min(cap, 1_024)
        fixed_sites = BUDGET // fixed_depth
        screened, overlaps, fixed = [], [], []
        for _ in range(trials):
            loss, overlap, retained, depth = _weak_pilot_trial(np, rng, dimension, variance, cap)
            screened.append(loss)
            overlaps.append(overlap)
            means = rng.standard_normal((fixed_sites, dimension)) / sqrt(fixed_depth)
            means[:, 0] += sqrt(variance) * rng.standard_normal(fixed_sites)
            line = means.T @ _leading_line(np, means.T)
            fixed.append(_projector_loss(line / np.linalg.norm(line)))
        print(
            cap, retained, depth, f"{fmean(overlaps):.7g}", f"{fmean(screened):.7g}",
            f"{fmean(fixed):.7g}",
        )


if __name__ == "__main__":
    main()
