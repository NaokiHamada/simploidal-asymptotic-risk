"""Reproduce exact cubic risks and proposal costs for symmetric site pairs."""

from importlib import import_module
from typing import Any


def _certify_monotone(sympy: Any, excess: Any, offset: Any, width: Any, order: int) -> None:
    derivative = sympy.cancel(sympy.diff(excess, offset) / offset**order)
    for part in derivative.as_numer_denom():
        polynomial = sympy.Poly(part, offset)
        constant = abs(polynomial.nth(0))
        variation = sum(abs(polynomial.nth(i)) * width**i for i in range(1, polynomial.degree() + 1))
        assert constant > variation
    assert derivative.subs(offset, 0) > 0


def _accepted_width(excess: Any, offset: Any, width: Any, tolerance: Any) -> Any:
    lower, upper = 0, width
    assert 0 < tolerance < excess.subs(offset, upper)
    for _ in range(42):
        middle = (lower + upper) / 2
        if excess.subs(offset, middle) <= tolerance:
            lower = middle
        else:
            upper = middle
    assert lower > 0 and upper - lower < width / 10**12
    return (lower + upper) / 2


def main() -> None:
    sympy = import_module("sympy")
    x, u = sympy.symbols("x u")
    row = sympy.Matrix([[3 * x * (1 - x) ** 2, 3 * x**2 * (1 - x)]])
    information = row.T * row
    gram = sympy.integrate(information, (x, 0, 1))
    left, right = sympy.Rational(1, 3), sympy.Rational(2, 3)
    fixed = 2 * information.subs(x, right)
    reference = fixed + 2 * information.subs(x, left)
    reference_risk = sympy.trace(gram * reference.inv())
    assert reference_risk == sympy.Rational(27, 70)

    def excess(other_left: Any) -> Any:
        moved = fixed + information.subs(x, left + u) + information.subs(x, other_left)
        return sympy.cancel(sympy.trace(gram * moved.inv()) / reference_risk - 1)

    single, pair = excess(left), excess(left - u)
    single_slope = sympy.diff(single, u).subs(u, 0)
    pair_curvature = sympy.diff(pair, u, 2).subs(u, 0) / 2
    assert single_slope == sympy.Rational(15, 16)
    assert pair_curvature == sympy.Rational(27, 8)
    assert sympy.cancel(pair.subs(u, -u) - pair) == 0

    correlation = sympy.symbols("rho")
    value, first, second = (row.diff(x, order).subs(x, left) for order in range(3))
    ratio = (1 + correlation) / (1 - correlation)
    quadratic_information = value.T * second + second.T * value + 2 * ratio * first.T * first
    inverse = reference.inv()
    correlated_curvature = -sympy.trace(gram * inverse * quadratic_information * inverse) / reference_risk
    assert sympy.cancel(correlated_curvature - sympy.Rational(9, 16) * (17 - 11 * ratio)) == 0
    critical = sympy.Rational(3, 14)
    assert sympy.solve(correlated_curvature, correlation) == [critical]
    plus, minus = row.subs(x, left + u), row.subs(x, left - u)
    mean, difference = (plus + minus) / 2, (plus - minus) / 2
    critical_information = fixed + 2 * mean.T * mean + 2 * ratio.subs(correlation, critical) * difference.T * difference
    critical_excess = sympy.cancel(sympy.trace(gram * critical_information.inv()) / reference_risk - 1)
    quartic = sympy.limit(critical_excess / u**4, u, 0)
    assert quartic == sympy.Rational(90801, 352)

    width = sympy.Rational(1, 20)
    _certify_monotone(sympy, single, u, width, 0)
    _certify_monotone(sympy, pair, u, width, 1)

    print(f"reference_risk={reference_risk} single_slope={single_slope} pair_curvature={pair_curvature}")
    print(f"correlation_threshold={critical} critical_quartic_coefficient={quartic}")
    print("relative_tolerance single_proposals paired_proposals single_scaled paired_scaled")
    for denominator in (1_000, 10_000, 100_000):
        tolerance = sympy.Rational(1, denominator)
        single_cost = float(width / _accepted_width(single, u, width, tolerance))
        pair_cost = float(width / _accepted_width(pair, u, width, tolerance))
        print(
            f"{float(tolerance):.6g} {single_cost:.7g} {pair_cost:.7g} "
            f"{single_cost / denominator:.7g} {pair_cost / denominator**0.5:.7g}"
        )


if __name__ == "__main__":
    main()
