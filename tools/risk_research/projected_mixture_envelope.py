"""Calculate finite clipping envelopes for uncertain mixture weights."""

from __future__ import annotations

from math import comb
from typing import Any

import sympy as sp

from tools.risk_research.projected_clipped_experiment import (
    conditional_fourth,
    reference,
)
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_null_envelope_experiment import (
    SUPPORT_RADIUS,
    null_fourth,
)
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    MIXTURE,
    NARROW_VARIANCE,
    ORDER,
    difference_moments,
)

CENTER = R(3, 20)


def supremum(polynomial: Any, variable: Any, low: Any, high: Any) -> Any:
    """Maximize a quadratic on a closed interval exactly."""
    candidates = [low, high]
    for critical in sp.solve(sp.diff(polynomial, variable), variable):
        if low <= critical <= high:
            candidates.append(critical)
    return max(sp.sympify(polynomial).subs(variable, value) for value in candidates)


def bounds(half_widths: tuple[Any, ...]) -> list[tuple[Any, Any, Any]]:
    """Bound the null fourth moment and the pilot product for each interval."""
    mean, difference, _, _ = reference(MIXTURE)
    a, b = NARROW_VARIANCE, BROAD_VARIANCE
    pure_a = conditional_fourth(mean, difference, ((R(1), a),))
    pure_b = conditional_fourth(mean, difference, ((R(1), b),))
    balanced = conditional_fourth(mean, difference, ((R(1, 2), a), (R(1, 2), b)))
    cross = (4 * balanced - pure_a - pure_b) / 2
    envelopes = tuple(null_fourth(g) for g in (pure_a, cross, pure_b))
    mixture = sp.Symbol("weight")
    envelope = (
        (1 - mixture) ** 2 * envelopes[0]
        + 2 * mixture * (1 - mixture) * envelopes[1]
        + mixture**2 * envelopes[2]
    )

    error_moments = difference_moments(((1 - mixture, a), (mixture, b)))[: ORDER + 1]
    latent_bounds = sp.Matrix(
        [0] + [SUPPORT_RADIUS * (k + 2) for k in range(1, ORDER + 1)]
    )
    adjoint = sp.Matrix(1, ORDER + 1, mean).applyfunc(abs)
    rows = []
    for half_width in half_widths:
        low, high = CENTER - half_width, CENTER + half_width
        deviations = [
            sp.sympify(moment).subs(mixture, CENTER) - moment
            for moment in error_moments
        ]
        absolute = [
            max(
                supremum(deviation, mixture, low, high),
                supremum(-deviation, mixture, low, high),
            )
            for deviation in deviations
        ]
        convolution = sp.Matrix(
            ORDER + 1,
            ORDER + 1,
            lambda k, j, a=absolute: comb(k, j) * a[k - j] if j <= k else 0,
        )
        pilot = (adjoint * convolution * latent_bounds)[0]
        rows.append((half_width, supremum(envelope, mixture, low, high), pilot))
    return rows


def main() -> None:
    print("weight_half_width fourth_moment_envelope pilot_product_bound")
    for row in bounds((R(0), R(1, 100), R(3, 100), R(1, 20))):
        print(*(f"{float(value):.9f}" for value in row))


if __name__ == "__main__":
    main()
