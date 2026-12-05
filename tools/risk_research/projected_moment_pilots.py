"""Compare fixed-budget projected-moment fits (requires NumPy)."""

from __future__ import annotations

import argparse
from math import sqrt
from typing import TypeAlias

import numpy as np  # type: ignore[import-not-found,unused-ignore]
from numpy.typing import NDArray  # type: ignore[import-not-found,unused-ignore]

from tools.risk_research.projected_moment_benchmark import CHARTS, ORDERS, TRANSVERSE_SD

Array: TypeAlias = NDArray[np.float64]
PROJECTED_SD = 0.12
COEFFICIENTS = 6
CONTROLS = ORDERS - COEFFICIENTS
CHART_PARAMETERS = np.array(
    [
        (float(a), float(b), float(m), *(float(c) for c in row))
        for a, b, m, row in CHARTS
    ],
)


def uniform_design() -> tuple[Array, Array]:
    """Return the mixed-moment design and uniform evaluation Gram."""
    design = np.zeros((ORDERS, COEFFICIENTS))
    gram = np.zeros((COEFFICIENTS, COEFFICIENTS))
    for i, (lo, hi, mass, *_) in enumerate(CHART_PARAMETERS):
        columns = slice(3 * i, 3 * (i + 1))
        powers = np.arange(ORDERS)[:, None] + np.arange(3) + 1
        design[:, columns] = mass * (hi**powers - lo**powers) / ((hi - lo) * powers)
        gram[columns, columns] = design[:3, columns]
    return design, gram


def draw_statistics(
    rng: np.random.Generator, rows: int, draws: int, tilt: float, orders: int = ORDERS
) -> tuple[Array, Array]:
    """Draw deconvolved marginal powers and observed responses."""
    u = rng.random((draws, rows))
    position = 2 * u / (1 - tilt + np.sqrt((1 - tilt) ** 2 + 4 * tilt * u))
    chart = CHART_PARAMETERS[
        (rng.random((draws, rows)) > CHART_PARAMETERS[0, 2]).astype(int)
    ]
    lo, hi, _, c0, c1, c2 = np.moveaxis(chart, -1, 0)
    x = lo + position * (hi - lo)
    wy = c0 + x * (c1 + x * c2) + float(TRANSVERSE_SD) * rng.standard_normal(x.shape)
    wx = x + PROJECTED_SD * rng.standard_normal(x.shape)
    hermite = [np.ones_like(wx), wx]
    for k in range(1, orders - 1):
        hermite.append(wx * hermite[-1] - k * PROJECTED_SD**2 * hermite[-2])
    return np.stack(hermite, axis=-1), wy


def draw_moments(rng: np.random.Generator, rows: int, draws: int, tilt: float) -> Array:
    """Draw deconvolved mixed moments for uniform or linearly tilted charts."""
    powers, response = draw_statistics(rng, rows, draws, tilt)
    return np.asarray(powers * response[..., None], dtype=np.float64)


def regress(base: Array, controls: Array) -> Array:
    """Regress the baseline coefficients on the moment controls with an intercept."""
    centered_base = base - base.mean(axis=1, keepdims=True)
    centered_controls = controls - controls.mean(axis=1, keepdims=True)
    transpose = centered_controls.transpose(0, 2, 1)
    return np.linalg.solve(transpose @ centered_controls, transpose @ centered_base)


def predict(base: Array, controls: Array, slopes: Array) -> Array:
    """Apply slopes estimated on distinct rows."""
    correction = (controls.mean(axis=1)[:, None, :] @ slopes)[:, 0, :]
    return np.asarray(base.mean(axis=1) - correction, dtype=np.float64)


def compare(rows: int, tilt: float, seed: int, replicates: int) -> tuple[Array, float]:
    """Return mean scaled risks and paired standard error of cross-fit minus baseline."""
    rng = np.random.default_rng(seed)
    design, gram = uniform_design()
    inverse = np.linalg.inv(design[:COEFFICIENTS])
    truth = CHART_PARAMETERS[:, 3:].ravel()
    half = rows // 2
    pilot = round(2 + sqrt(CONTROLS * (rows - 2)))
    losses = []
    for start in range(0, replicates, 64):
        moments = draw_moments(rng, rows, min(64, replicates - start), tilt)
        base = moments[:, :, :COEFFICIENTS] @ inverse.T
        controls = moments[:, :, COEFFICIENTS:] - base @ design[COEFFICIENTS:].T
        baseline = base.mean(axis=1)
        split = predict(
            base[:, pilot:],
            controls[:, pilot:],
            regress(base[:, :pilot], controls[:, :pilot]),
        )
        first_base, second_base = base[:, :half], base[:, half:]
        first_controls, second_controls = controls[:, :half], controls[:, half:]
        cross_fit = (
            predict(first_base, first_controls, regress(second_base, second_controls))
            + predict(second_base, second_controls, regress(first_base, first_controls))
        ) / 2
        errors = np.stack((baseline, split, cross_fit), axis=1) - truth
        losses.append(rows * np.einsum("rmi,ij,rmj->rm", errors, gram, errors))
    all_losses = np.concatenate(losses)
    difference = all_losses[:, 2] - all_losses[:, 0]
    return all_losses.mean(axis=0), float(difference.std(ddof=1) / sqrt(replicates))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=101032)
    parser.add_argument("--replicates", type=int, default=2560)
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("--replicates must be at least 2")
    print("rows tilt baseline split cross_fit paired_se")
    for rows in (128, 512, 2048):
        for tilt in (0.0, 0.05, 0.15):
            risks, paired_se = compare(rows, tilt, args.seed, args.replicates)
            print(rows, tilt, *(f"{risk:.6f}" for risk in risks), f"{paired_se:.6f}")


if __name__ == "__main__":
    main()
