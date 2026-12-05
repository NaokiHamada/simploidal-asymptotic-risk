"""Replay finite-sample count tests under heterogeneous label accuracy."""

from __future__ import annotations

from fractions import Fraction
from heapq import heappop, heappush
from importlib import import_module
from math import ceil, comb, sqrt
from typing import Any


def _binomial_matrix(np: Any, stats: Any, depth: int, site_means: Any) -> Any:
    return stats.binom.pmf(np.arange(depth + 1)[:, None], depth, (1 + site_means) / 2)


def _grid_detector(np: Any, scipy: Any, stats: Any, depth: int, gap: float, omission: float) -> tuple[float, tuple[Fraction, ...]]:
    width = 21
    kept_grid = np.linspace(gap, 1, width)
    kept = _binomial_matrix(np, stats, depth, kept_grid)
    omitted = _binomial_matrix(np, stats, depth, -kept_grid)
    alternative = np.column_stack(((1 - omission) * kept, omission * omitted))
    equalities = scipy.LinearConstraint(np.kron(np.eye(3), np.ones(width)), 1, 1)

    def affinity(counts: Any) -> tuple[Any, Any, Any]:
        null = kept @ counts[:width]
        alt = alternative @ counts[width:]
        return null, alt, np.sqrt(null * alt)

    def objective(counts: Any) -> float:
        return -float(affinity(counts)[2].sum())

    def gradient(counts: Any) -> Any:
        null, alt, _ = affinity(counts)
        ratio = np.sqrt(np.maximum(alt, 1e-100) / np.maximum(null, 1e-100))
        return -np.r_[kept.T @ ratio, alternative.T @ (1 / ratio)] / 2

    result = scipy.minimize(
        objective,
        np.ones(3 * width) / width,
        jac=gradient,
        method="SLSQP",
        bounds=scipy.Bounds(0, 1),
        constraints=equalities,
        options={"ftol": 2e-13, "maxiter": 1500},
    )
    if not result.success:
        raise RuntimeError(result.message)
    # Normalize clipped weights within each group to exhibit actual mixing laws.
    weights = np.maximum(result.x.reshape(3, width), 0)
    weights /= weights.sum(axis=1, keepdims=True)
    null, alt, components = affinity(weights.ravel())
    ratio = np.sqrt(alt / null)
    witness = tuple(Fraction(float(value)).limit_denominator(10**10) for value in ratio)
    return float(components.sum()), witness


def _restrict(weights: tuple[Fraction, ...], left: Fraction, right: Fraction) -> tuple[Fraction, ...]:
    depth = len(weights) - 1
    monomials = tuple(
        sum((weights[j] * comb(depth, j) * comb(depth - j, k - j) * (-1) ** (k - j) for j in range(k + 1)), Fraction(0))
        for k in range(depth + 1)
    )
    rescaled = tuple(
        sum((monomials[j] * comb(j, k) * left ** (j - k) * (right - left) ** k for j in range(k, depth + 1)), Fraction(0))
        for k in range(depth + 1)
    )
    return tuple(
        sum((rescaled[j] * Fraction(comb(k, j), comb(depth, j)) for j in range(k + 1)), Fraction(0))
        for k in range(depth + 1)
    )


def _split(coefficients: tuple[Fraction, ...]) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    lower = [coefficients[0]]
    upper = [coefficients[-1]]
    while len(coefficients) > 1:
        coefficients = tuple((left + right) / 2 for left, right in zip(coefficients[:-1], coefficients[1:], strict=True))
        lower.append(coefficients[0])
        upper.append(coefficients[-1])
    return tuple(lower), tuple(reversed(upper))


def _supremum_bound(weights: tuple[Fraction, ...], left: Fraction, right: Fraction) -> Fraction:
    restricted = _restrict(weights, left, right)
    best = max(restricted[0], restricted[-1])
    queue = [(-max(restricted), restricted)]
    accuracy = Fraction(1, 10**11)
    while -queue[0][0] - best > accuracy:
        _, coefficients = heappop(queue)
        for half in _split(coefficients):
            best = max(best, half[0], half[-1])
            heappush(queue, (-max(half), half))
    return -queue[0][0]


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    stats = import_module("scipy.stats")
    gap = Fraction(1, 5)
    print("depth omission grid_affinity certified_affinity_upper sites_at_error_0.05")
    for depth, omission in ((3, Fraction(1, 10)), (3, Fraction(1, 5)), (5, Fraction(1, 10)), (5, Fraction(1, 5))):
        grid_affinity, ratio = _grid_detector(np, scipy, stats, depth, float(gap), float(omission))
        inverse = tuple(1 / value for value in ratio)
        null = _supremum_bound(ratio, (1 + gap) / 2, Fraction(1))
        retained = _supremum_bound(inverse, (1 + gap) / 2, Fraction(1))
        omitted = _supremum_bound(inverse, Fraction(0), (1 - gap) / 2)
        alternative = max(omitted, (1 - omission) * retained + omission * omitted)
        assert null * alternative < 1
        upper = sqrt(float(null * alternative))
        assert grid_affinity <= upper + 1e-12
        assert upper - grid_affinity < 3e-5
        # The certified probability is at most exp(-N (1 - L0*L1) / 2).
        sites = ceil(6 / (1 - null * alternative))
        print(f"{depth:d} {float(omission):g} {grid_affinity:.9f} {upper:.9f} {sites:d}")


if __name__ == "__main__":
    main()
