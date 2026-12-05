"""Replay exact deconvolved moment recovery for three crossing affine supports."""

from __future__ import annotations

from functools import cache
from importlib import import_module
from math import prod
from typing import Any


def main() -> None:
    sp = import_module("sympy")
    x, y, t = sp.symbols("x y t")
    rat = sp.Rational
    fixtures = (
        ({x: t, y: 0}, -rat(3, 4), rat(3, 4)),
        ({x: 0, y: t}, -rat(1, 2), rat(1, 2)),
        ({x: rat(1, 2), y: t}, -rat(1, 4), rat(1, 4)),
    )

    @cache
    def moment(polynomial: Any) -> Any:
        answer = sp.S.Zero
        for substitutions, left, right in fixtures:
            terms = sp.Poly(polynomial.subs(substitutions, simultaneous=True), t).terms()
            integral = sum(
                coefficient * (right ** (degree + 1) - left ** (degree + 1)) / (degree + 1)
                for (degree,), coefficient in terms
            )
            answer += integral / (3 * (right - left))
        return answer

    for degree in (2, 3):
        basis = [x**i * y ** (total - i) for total in range(degree + 1) for i in range(total + 1)]
        gram = sp.Matrix([[moment(first * second) for second in basis] for first in basis])
        print(f"degree={degree} rank={gram.rank()} size={len(basis)}")
        if degree == 2:
            assert gram.rank() == len(basis)
    kernel = gram.nullspace()
    assert len(kernel) == 1
    polynomial = sp.factor(sum(basis[i] * value for i, value in enumerate(kernel[0])))
    assert sp.expand(polynomial - x * y * (x - rat(1, 2))) == 0
    print(f"line_product={polynomial}")

    q = 2
    hankel_size = 2 * (q + 1)
    factors = (
        (x, y, (rat(-1, 2), rat(1, 2))),
        (y, x, (rat(-3, 4), rat(3, 4))),
        (x - rat(1, 2), y, (rat(-1, 4), rat(1, 4))),
    )
    for line, coordinate, expected in factors:
        weight = sp.cancel(polynomial / line)
        moments = [sp.S.Zero] * (q + 1)
        for k in range(q + 1, 2 * hankel_size):
            coefficient = (-1) ** (q + 1) * prod(range(k - q, k + 1))
            moments.append(coefficient * moment(weight * coordinate ** (k - q - 1)))
        hankel = sp.Matrix(hankel_size, hankel_size, lambda i, j: moments[i + j])
        rhs = -sp.Matrix(moments[hankel_size : 2 * hankel_size])
        coefficients = hankel.inv() * rhs
        annihilator = t**hankel_size + sum(value * t**i for i, value in enumerate(coefficients))
        endpoints = tuple(sorted(sp.roots(annihilator, t)))
        assert endpoints == expected
        print(f"line={line} signed_mass={moment(weight)} endpoints={endpoints}")

    derivative = -moment(sum(sp.diff(polynomial, coordinate) ** 2 for coordinate in (x, y)))
    assert derivative == -rat(523, 11520)
    print(f"noise_boundary_derivative={derivative}")


if __name__ == "__main__":
    main()
