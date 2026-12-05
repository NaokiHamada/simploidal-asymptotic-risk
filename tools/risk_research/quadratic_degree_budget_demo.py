"""Compute rigorous risk brackets for degree selection on a quadratic interval."""

from argparse import ArgumentParser
from fractions import Fraction
from importlib import import_module
from typing import Any, NamedTuple


class _Candidate(NamedTuple):
    counts: tuple[int, int, int]
    ratio: tuple[Fraction, Fraction]
    risk: tuple[Fraction, Fraction]


def _candidate_roots(sympy: Any, endpoints: tuple[int, int], interior: int) -> list[_Candidate]:
    left, right = endpoints
    inverse = Fraction(1, interior)
    alpha, beta = inverse + Fraction(1, right), 4 * inverse - Fraction(3, right)
    epsilon, delta = inverse + Fraction(1, left), 4 * inverse - Fraction(3, left)
    gamma = 6 * (inverse + Fraction(1, left) + Fraction(1, right))
    poly = sympy.Poly.from_list([2 * alpha, beta, 0, -delta, -2 * epsilon], sympy.Symbol("r"), domain="QQ")
    candidates = []
    for (lower, upper), _ in poly.intervals(eps=sympy.Rational(1, 10**20), inf=0):
        lo, hi = Fraction(str(lower)), Fraction(str(upper))
        assert lo > 0
        terms = [
            (alpha * lo**2, alpha * hi**2), (beta * lo, beta * hi), (gamma, gamma),
            (delta / hi, delta / lo), (epsilon / hi**2, epsilon / lo**2),
        ]
        minimum = sum((min(pair) for pair in terms), Fraction()) / 30
        maximum = sum((max(pair) for pair in terms), Fraction()) / 30
        candidates.append(_Candidate((left, right, interior), (lo, hi), (minimum, maximum)))
    return candidates


def _optimize(sympy: Any, total: int) -> tuple[list[_Candidate], tuple[Fraction, Fraction]]:
    candidates = []
    for left in range(1, total // 2 + 1):
        for right in range(left, total - left):
            interior = total - left - right
            if 5 * interior < 4 * total:
                candidates.extend(_candidate_roots(sympy, (left, right), interior))
    minimum = min(candidate.risk[0] for candidate in candidates)
    maximum = min(candidate.risk[1] for candidate in candidates)
    admissible = [candidate for candidate in candidates if candidate.risk[0] <= maximum]
    return admissible, (minimum, maximum)


def _fixed_endpoint_bounds() -> None:
    print("interior_count relaxed_lower rounded_upper midpoint_risk")
    for count in (8, 9, 10):
        transfer = Fraction(3 * count - 4, 4 * count + 8)
        endpoint = Fraction(1, 5) - transfer / 5 + Fraction(2, 15) * transfer**2
        relaxed = Fraction(2, 15) * (1 + 2 * transfer)**2 / count + 2 * endpoint
        rounded = relaxed + (count % 2) * Fraction(4, 15) * (transfer**2 - Fraction(1, 4)) / count**2
        midpoint = Fraction(2, 15) * (2 + Fraction(4, count))
        assert rounded <= midpoint
        if count == 10:
            site = Fraction(2, 5)
            h = 2 * site * (1 - site)
            assert h == 1 / (1 + 2 * transfer)
            assert relaxed == Fraction(23, 72)
        print(count, relaxed, rounded, midpoint)


def _check_rounding_hessian(sympy: Any) -> None:
    left, right, eta = sympy.symbols("left right eta", real=True)
    ratio = sympy.exp(eta)
    scaled = (
        (1 + ratio)**4 / ((1 - left - right) * ratio**2)
        + (6 - 3 / ratio + 1 / ratio**2) / left
        + (6 - 3 * ratio + ratio**2) / right
    ) / 30
    quarter = sympy.Rational(1, 4)
    hessian = sympy.hessian(scaled, (left, right, eta)).subs({left: quarter, right: quarter, eta: 0})
    assert hessian[2, 2] == sympy.Rational(4, 3)
    cross = hessian[:2, 2:3]
    reduced = hessian[:2, :2] - cross * cross.T / hessian[2, 2]
    assert reduced == sympy.Matrix([[1904, 656], [656, 1904]]) / 75


def _check_stationary_basis(sympy: Any) -> None:
    t = sympy.Symbol("t")
    h = 2 * t * (1 - t)
    basis = (h**2, h * (1 - t) ** 2, h * t**2)
    derivatives = [sympy.Poly(function.diff(t), t) for function in basis]
    assert all(polynomial.degree() == 3 for polynomial in derivatives)
    matrix = sympy.Matrix([polynomial.all_coeffs() for polynomial in derivatives])
    assert matrix.rank() == 3


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("budgets", nargs="*", type=int, default=[6, 10, 12, 14, 20])
    budgets = parser.parse_args().budgets
    if min(budgets) < 3:
        parser.error("every budget must be at least three")
    sympy = import_module("sympy")
    _check_rounding_hessian(sympy)
    _check_stationary_basis(sympy)
    print("budget counts interior_point quadratic_risk degree_threshold")
    for total in budgets:
        candidates, (lower, upper) = _optimize(sympy, total)
        half = total // 2
        linear = (Fraction(1, half) + Fraction(1, total - half)) / 3
        threshold = (Fraction(15, 2) * (lower - linear), Fraction(15, 2) * (upper - linear))
        assert upper - lower < Fraction(1, 10**14)
        assert threshold[0] > 0
        if total % 4 == 0:
            assert lower == upper == Fraction(32, 15 * total)
        if total % 4 == 2:
            assert all(not lo <= 1 <= hi for _, (lo, hi), _ in candidates)
        for counts, (lo, hi), _ in candidates:
            ratio = (lo + hi) / 2
            print(total, counts, f"{float(ratio / (1 + ratio)):.10f}",
                  f"{float((lower + upper) / 2):.10f}",
                  f"{float(sum(threshold) / 2):.10f}")
    _fixed_endpoint_bounds()


if __name__ == "__main__":
    main()
