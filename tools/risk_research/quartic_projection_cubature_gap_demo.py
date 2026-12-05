"""Check exact bounds for the quartic boundary-transfer cubature."""

from fractions import Fraction
from importlib import import_module


def _check_polynomial_certificate() -> None:
    sympy = import_module("sympy")
    r, u, v = sympy.symbols("r u v")
    a = 144 + 405 * u - 1890 * u**2
    b = 12609 - 34425 * u
    objective = v * (a - b * v)
    repeated_coordinates = objective.subs({u: (1 - r**2) / 3, v: (1 - 3 * r**2 + 2 * r**3) / 27})
    factor = r**2 * (5 * r**2 - r - 1)**2 * (68 * r**2 - 160 * r + 95) / 27
    assert sympy.expand(1 - repeated_coordinates - factor) == 0
    assert 160**2 < 4 * 68 * 95

    critical_v = (3780 * u - 405) / 34425
    critical_u = 53550 * u**2 - 29977 * u + 4162
    assert sympy.expand((a - 2 * b * critical_v) - sympy.Rational(9, 85) * critical_u) == 0
    remainder = sympy.rem(sympy.expand(objective.subs(v, critical_v)), critical_u, u)
    affine = (29716849 - 7120129 * u) / 27635625
    assert sympy.expand(remainder - affine) == 0
    lower, upper = sympy.Rational(2549, 10_000), sympy.Rational(2551, 10_000)
    assert critical_u.subs(u, lower) > 0 > critical_u.subs(u, upper)
    assert sympy.diff(critical_u, u).subs(u, upper) < 0
    value = affine.subs(u, lower)
    assert value < sympy.Rational(101, 100)
    print(f"largest_certified_product_bound={float(value):.9f}")


def _improved_coefficient() -> Fraction:
    x, y, z = Fraction(1, 10), Fraction(13, 50), Fraction(16, 25)
    delta = Fraction(1, 20)
    e2, e3 = x * y + x * z + y * z, x * y * z
    residual_mass = 1 - delta
    e2r, e3r = Fraction(2, 7) - delta * e2, Fraction(1, 42) - delta * e3
    e22r, e23r = Fraction(1, 12) - delta * e2**2, Fraction(1, 140) - delta * e2 * e3
    m2 = residual_mass - 3 * e2r
    m3 = (27 * e3r - residual_mass + 3 * m2) / 2
    m4 = 9 * e22r - residual_mass + 2 * m2
    m5 = (residual_mass - 4 * m2 + 2 * m3 + 3 * m4 - 81 * e23r) / 2
    determinant = m4 * m2 - m3**2
    root_sum = (m5 * m2 - m3 * m4) / determinant
    root_product = (m3 * m5 - m4**2) / determinant

    def quadratic(radius: Fraction) -> Fraction:
        return radius**2 - root_sum * radius + root_product

    left_lower, left_upper = Fraction(-353, 1000), Fraction(-352, 1000)
    right_lower, right_upper = Fraction(565, 1000), Fraction(567, 1000)
    assert quadratic(left_lower) > 0 > quadratic(left_upper)
    assert quadratic(right_lower) < 0 < quadratic(right_upper)
    assert -Fraction(1, 2) < left_lower < left_upper < m3 / m2 < right_lower < right_upper < 1

    first = (root_sum * m2 - m3) / root_product
    orbit_mass = (root_sum * first - m2) / root_product
    assert 0 < orbit_mass < residual_mass

    a = 1 + 3 * root_product - 2 * root_sum * root_product
    b = -3 * root_sum + 2 * (root_sum**2 - root_product)
    denominator = a**2 + a * b * root_sum + b**2 * root_product
    inverse_product_mean = delta / e3 + 27 * (residual_mass - orbit_mass)
    inverse_product_mean += 27 * ((a + b * root_sum) * orbit_mass - b * first) / denominator
    return inverse_product_mean / 20


def main() -> None:
    _check_polynomial_certificate()
    seven_sites = Fraction(1341, 560)
    lower_bound = Fraction(100, 101) * seven_sites
    thirteen_sites = _improved_coefficient()
    assert lower_bound < thirteen_sites < seven_sites
    assert Fraction(239_407, 100_000) < thirteen_sites < Fraction(239_408, 100_000)
    print(f"lower_bound={float(lower_bound):.9f} thirteen_sites={float(thirteen_sites):.9f} seven_sites={float(seven_sites):.9f}")


if __name__ == "__main__":
    main()
