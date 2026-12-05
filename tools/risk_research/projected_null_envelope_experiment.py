"""Compare position-uniform and null-family clipping envelopes."""

from __future__ import annotations

import argparse
from typing import Any

from tools.risk_research.projected_clipped_experiment import (
    bernstein_bound,
    conditional_fourth,
    experiment,
    reference,
)
from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate
from tools.risk_research.projected_paired_variance_envelopes import GAUSSIAN, MIXTURE

SUPPORT_RADIUS = R(1, 1000)


def null_fourth(g: Any, radius: Any = SUPPORT_RADIUS) -> Any:
    """Bound the conditional fourth polynomial over the coarse uniform null family."""
    interval_means = [integrate(g, lo, hi, R(1)) for lo, hi, _, _ in CHARTS]
    mean_reference = sum(
        chart[2] * average for chart, average in zip(CHARTS, interval_means)
    )
    change = radius * (
        bernstein_bound(g.diff(X)) + abs(interval_means[0] - interval_means[1])
    )
    return mean_reference + change


def null_envelope(
    law: tuple[tuple[Any, Any], ...],
) -> tuple[Any, Any, float, tuple[float, ...]]:
    """Bound the null-family fourth moment using the coarse uniform supports."""
    mean, difference, curvature, estimates = reference(law)
    g = conditional_fourth(mean, difference, law)
    return mean, difference, curvature, (*estimates[:2], float(null_fourth(g)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=127087)
    parser.add_argument("--replicates", type=int, default=128)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    for label, law in (("Gaussian", GAUSSIAN), ("mixture", MIXTURE)):
        pilot = null_envelope(law)
        print(label, "envelopes", *(f"{value:.9f}" for value in pilot[3]))
        print(
            "pairs tilt oracle position_uniform null_family null_family_coarse_support"
        )
        for pairs in (131072, 524288):
            for tilt in (0.0, 0.15):
                rates = experiment(
                    pairs, tilt, label == "mixture", pilot, args.seed, args.replicates
                )
                print(pairs, tilt, *(f"{rate:.6f}" for rate in rates))


if __name__ == "__main__":
    main()
