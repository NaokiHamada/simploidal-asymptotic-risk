"""Replay the transfer kernel for a quartic triangle with boundary noise."""

from fractions import Fraction
from importlib import import_module
from math import factorial, prod
from typing import Any

from .optimal_fixed_simplex_design_demo import _sites
from .optimal_sites_with_boundary_uncertainty_demo import _bernstein_system


def _integral(polynomial: Any) -> Fraction:
    return sum((
        Fraction(int(coefficient) * 2 * prod(factorial(power) for power in powers), factorial(sum(powers) + 2))
        for powers, coefficient in polynomial.terms()
    ), Fraction())


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    optimize = import_module("scipy.optimize")
    x, y, z = sympy.symbols("x y z")
    barycentric_product = x * y * z
    alternating = (x - y) * (y - z) * (z - x)
    homogeneous = sympy.Poly((x + y + z) * alternating, x, y, z)

    for coordinate in (x, y, z):
        assert _integral(sympy.Poly(barycentric_product * coordinate * alternating, x, y, z)) == 0
    energy = _integral(sympy.Poly(alternating**2, x, y, z))
    assert energy > 0
    assert _integral(sympy.Poly(barycentric_product, x, y, z)) / _integral(
        sympy.Poly(barycentric_product**2, x, y, z)
    ) == 42
    assert _integral(sympy.Poly(barycentric_product * x * (x - y), x, y, z)) / _integral(
        sympy.Poly(barycentric_product**2 * x * (x - y), x, y, z)
    ) == 60

    def radius_polynomial(radius: Fraction) -> Fraction:
        return 30 * radius**4 + 8 * radius**2 - radius - 1

    low, high = Fraction(34, 100), Fraction(35, 100)
    assert radius_polynomial(low) < 0 < radius_polynomial(high)
    assert (1 + 2 * low) * (1 - high)**2 / 27 > Fraction(1, 42)

    indices, coefficients, gram = _bernstein_system(np)
    integers = [tuple(int(power) for power in exponents) for exponents in indices]
    mode = [Fraction(int(homogeneous.coeff_monomial(exponents)) * prod(factorial(i) for i in exponents), 24)
            for exponents in integers]
    assert not any(mode[:3]) and any(mode[3:])
    boundary_mode = np.array(mode[3:], dtype=float)
    _, points = _sites(np, optimize, 3)
    basis = np.prod(points[:, None] ** indices, axis=-1) * coefficients
    proper, boundary = basis[:, :3], basis[:, 3:]
    transfer_fixed = np.linalg.solve(proper, boundary)
    transfer_uniform = np.linalg.solve(gram[:3, :3], gram[:3, 3:])
    difference = transfer_fixed - transfer_uniform
    rank = int(np.linalg.matrix_rank(difference))
    assert rank == 3
    np.testing.assert_allclose(transfer_fixed @ boundary_mode, 0, atol=1e-13)
    np.testing.assert_allclose(transfer_uniform @ boundary_mode, 0, atol=1e-13)
    np.testing.assert_allclose(boundary_mode @ gram[3:, 3:] @ boundary_mode, float(energy), atol=1e-15)
    print(f"transfer_difference_rank={rank} kernel_dimension={difference.shape[1] - rank}")
    print(f"alternating_mode_boundary_coefficient={energy}")


if __name__ == "__main__":
    main()
