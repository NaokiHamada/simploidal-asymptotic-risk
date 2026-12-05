"""Replay deconvolved moment recovery for intersecting affine and polynomial charts."""

from __future__ import annotations

from functools import cache
from importlib import import_module
from math import prod
from typing import Any, Callable


def _latent_moments(sp: Any, parameter: Any, fixtures: tuple[Any, ...]) -> Callable[[Any], Any]:
    @cache
    def moment(polynomial: Any) -> Any:
        answer = sp.S.Zero
        for substitutions, left, right in fixtures:
            terms = sp.Poly(polynomial.subs(substitutions, simultaneous=True), parameter).terms()
            integral = sum(
                coefficient * (right ** (degree + 1) - left ** (degree + 1)) / (degree + 1)
                for (degree,), coefficient in terms
            )
            answer += integral / (len(fixtures) * (right - left))
        return answer

    return moment


def _product_polynomial(
    sp: Any, x: Any, y: Any, first_singular_degree: int, moment: Callable[[Any], Any]
) -> Any:
    for degree in range(first_singular_degree - 1, first_singular_degree + 1):
        basis = [x**i * y ** (total - i) for total in range(degree + 1) for i in range(total + 1)]
        gram = sp.Matrix([[moment(first * second) for second in basis] for first in basis])
        rank = gram.rank()
        print(f"degree={degree} rank={rank} size={len(basis)}")
        if degree < first_singular_degree:
            assert rank == len(basis)
    kernel = gram.nullspace()
    assert len(kernel) == 1
    return sp.factor(sum(basis[i] * value for i, value in enumerate(kernel[0])))


def _endpoints(
    sp: Any,
    parameter: Any,
    q: int,
    moment: Callable[[Any], Any],
    weight: Any,
    coordinate: Any,
) -> tuple[Any, ...]:
    hankel_size = 2 * (q + 1)
    moments = [sp.S.Zero] * (q + 1)
    for k in range(q + 1, 2 * hankel_size):
        coefficient = (-1) ** (q + 1) * prod(range(k - q, k + 1))
        moments.append(coefficient * moment(weight * coordinate ** (k - q - 1)))
    hankel = sp.Matrix(hankel_size, hankel_size, lambda i, j: moments[i + j])
    rhs = -sp.Matrix(moments[hankel_size : 2 * hankel_size])
    coefficients = hankel.inv() * rhs
    annihilator = parameter**hankel_size + sum(
        value * parameter**i for i, value in enumerate(coefficients)
    )
    return tuple(sorted(sp.roots(annihilator, parameter)))


def _affine_fixture(sp: Any, x: Any, y: Any, t: Any) -> None:
    rat = sp.Rational
    fixtures = (
        ({x: t, y: 0}, -rat(3, 4), rat(3, 4)),
        ({x: 0, y: t}, -rat(1, 2), rat(1, 2)),
        ({x: rat(1, 2), y: t}, -rat(1, 4), rat(1, 4)),
    )
    moment = _latent_moments(sp, t, fixtures)
    polynomial = _product_polynomial(sp, x, y, 3, moment)
    assert sp.expand(polynomial - x * y * (x - rat(1, 2))) == 0
    print(f"line_product={polynomial}")

    factors = (
        (x, y, (rat(-1, 2), rat(1, 2))),
        (y, x, (rat(-3, 4), rat(3, 4))),
        (x - rat(1, 2), y, (rat(-1, 4), rat(1, 4))),
    )
    for line, coordinate, expected in factors:
        weight = sp.cancel(polynomial / line)
        endpoints = _endpoints(sp, t, 2, moment, weight, coordinate)
        assert endpoints == expected
        print(f"line={line} signed_mass={moment(weight)} endpoints={endpoints}")

    derivative = -moment(sum(sp.diff(polynomial, coordinate) ** 2 for coordinate in (x, y)))
    assert derivative == -rat(523, 11520)
    print(f"noise_boundary_derivative={derivative}")


def _curved_fixture(sp: Any, x: Any, y: Any, t: Any) -> None:
    rat = sp.Rational
    tangent_coordinate = rat(3, 5) * x + rat(4, 5) * y
    normal_coordinate = -rat(4, 5) * x + rat(3, 5) * y
    first = y - x**2
    second = normal_coordinate - tangent_coordinate**2
    first_span = (-rat(1, 2), rat(1, 3))
    second_span = (-rat(1, 4), rat(1, 2))
    fixtures = (
        ({x: t, y: t**2}, *first_span),
        ({x: rat(3, 5) * t - rat(4, 5) * t**2, y: rat(4, 5) * t + rat(3, 5) * t**2},
         *second_span),
    )
    moment = _latent_moments(sp, t, fixtures)
    polynomial = _product_polynomial(sp, x, y, 4, moment)
    assert sp.Poly(polynomial, x, y).monic() == sp.Poly(first * second, x, y).monic()
    for equation, weight, coordinate, expected in (
        (first, second, x, first_span),
        (second, first, tangent_coordinate, second_span),
    ):
        endpoints = _endpoints(sp, t, 4, moment, weight, coordinate)
        assert endpoints == expected
        print(f"graph={equation} coordinate={coordinate} endpoints={endpoints}")


def main() -> None:
    sp = import_module("sympy")
    x, y, t = sp.symbols("x y t")
    _affine_fixture(sp, x, y, t)
    _curved_fixture(sp, x, y, t)


if __name__ == "__main__":
    main()
