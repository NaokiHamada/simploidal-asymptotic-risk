"""Certified information bounds for mixtures of repeat-group sizes."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_density_diagnostic import (
    marginal_jacobian,
    tilt_derivative,
)
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_noise_calibration import (
    optimal_repeats,
    variance_tangent,
)


def information_family(
    last_order: int, projected_sd: Any
) -> tuple[Callable[[int], Any], Callable[[Any, int], Any]]:
    """Return a per-row information matrix and its uniform tail bound."""
    orders = tuple(range(1, last_order + 1))
    tilt = tilt_derivative(orders)[:last_order, :]
    support = marginal_jacobian(orders)
    noise = variance_tangent(orders)
    first = tilt.row_join(support)
    latent_precision = covariance(R(0), orders, ()).inv()

    def information(group_size: int) -> Any:
        sensitivity = first.row_join(noise / group_size)
        sigma = covariance(projected_sd / sp.sqrt(group_size), orders, ())
        info = sensitivity.T * sigma.inv() * sensitivity / group_size
        info[-1, -1] += (group_size - 1) / (2 * projected_sd**4 * group_size)
        return info

    def tail_bound(witness: Any, smallest_group: int) -> Any:
        marginal_part = first * witness[:-1, :]
        noise_part = noise * witness[-1]
        marginal_size = (marginal_part.T * latent_precision * marginal_part)[0]
        noise_size = (noise_part.T * latent_precision * noise_part)[0]
        return (
            witness[-1] ** 2 / (2 * projected_sd**4)
            + 2 * marginal_size / smallest_group
            + 2 * noise_size / smallest_group**3
        )

    return information, tail_bound


def certificate(
    order: int, projected_sd: Any, pair_fraction: Any
) -> tuple[Any, Any, int, Any, int]:
    """Bracket the global mixed-design optimum and identify the best pure design."""
    information, tail_bound = information_family(order, projected_sd)
    primary, pairs = information(1), information(2)
    proposed = (1 - pair_fraction) * primary + pair_fraction * pairs
    witness = sp.Matrix([1]).col_join(-proposed[1:, 1:].inv() * proposed[1:, :1])
    lower = (witness.T * proposed * witness)[0]
    upper = max((witness.T * matrix * witness)[0] for matrix in (primary, pairs))
    group_size = 3
    while tail_bound(witness, group_size) > upper:
        upper = max(upper, (witness.T * information(group_size) * witness)[0])
        group_size += 1
        if group_size > 256:
            # The remaining uniform tail bound is a valid, looser certificate.
            upper = max(upper, tail_bound(witness, group_size))
            break
    best_size, best_pure = optimal_repeats(order, projected_sd)
    return lower, upper, best_size, best_pure, group_size


def main() -> None:
    print(
        "noise_sd pair_fraction mix_lower mix_upper best_uniform_size best_uniform tail_starts"
    )
    for sd, fraction in ((R(3, 100), R(5452, 100000)), (R(3, 50), R(2052, 10000))):
        lower, upper, best_size, best_pure, tail = certificate(6, sd, fraction)
        print(
            f"{float(sd):.2f}",
            f"{float(fraction):.5f}",
            f"{float(lower):.11f}",
            f"{float(upper):.11f}",
            best_size,
            f"{float(best_pure):.11f}",
            tail,
        )


if __name__ == "__main__":
    main()
