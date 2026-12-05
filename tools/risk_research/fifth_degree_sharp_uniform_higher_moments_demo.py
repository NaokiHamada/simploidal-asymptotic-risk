"""Replay the moment bounds and the risk growth of side-strip designs."""

from fractions import Fraction
from importlib import import_module
from math import log

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _check_moment_bounds() -> None:
    eta_star = Fraction(17, 25)
    eta_zero = Fraction(499, 1000)
    first_sharp_count = 12
    print("rows interpolated_endpoint proved_endpoint side_strip_divergence_endpoint")
    for rows in range(8, 15):
        interpolation_endpoint = Fraction(rows - 8, 4) + 3 * eta_star / 2
        divergence_endpoint = Fraction(rows, 6)
        assert interpolation_endpoint - divergence_endpoint == (
            Fraction(rows - first_sharp_count, 12) + Fraction(1, 50)
        )
        assert (interpolation_endpoint >= divergence_endpoint) == (rows >= first_sharp_count)
        interpolated = min(interpolation_endpoint, divergence_endpoint)
        proved = divergence_endpoint if rows == 11 else interpolated
        print(rows, interpolated, proved, divergence_endpoint)

    remaining = first_sharp_count - 5
    eta_interpolated = ((remaining - 3) * eta_zero + 3 * eta_star) / remaining
    assert eta_interpolated > Fraction(first_sharp_count, 3 * remaining)
    for step in (10, 100, 1000):
        moment_order = Fraction(first_sharp_count, 6) - Fraction(1, step)
        projection_power = 2 * moment_order / remaining
        radial_shell_power = 5 + remaining * (1 - 3 * projection_power)
        assert radial_shell_power == Fraction(6, step)
        assert projection_power < eta_interpolated
        print("test_moment", moment_order, "radial_shell_power", radial_shell_power)


def _check_eleven_site_powers() -> None:
    eta = Fraction(11, 18)
    b = eta - Fraction(1, 2)
    coefficient_power = Fraction(25, 4)
    density_power = Fraction(13, 10)
    conjugate_power = 6 * density_power / (density_power - 1)
    assert 6 * b < Fraction(3, 2) and 7 * b < 1
    assert 7 * (2 * eta - 1) < 3 and 6 * (2 * eta - 1) < 2
    assert coefficient_power * b < 1 and coefficient_power * (2 * eta - 1) < 2
    assert Fraction(3, 2) * density_power < 2
    assert conjugate_power * b < 3 and eta + 2 * b < 1
    nonrepeated_weak = 4 + coefficient_power * (2 - 4 * eta)
    nonrepeated_strong = 1 + coefficient_power * (2 - 3 * eta)
    assert nonrepeated_weak > 0 and nonrepeated_strong > 0
    repeated_weak = 6 * (2 - 4 * eta) + Fraction(5) / density_power - Fraction(3, 2)
    repeated_weak += 4 * (1 - 1 / density_power)
    repeated_constant = Fraction(33, 10) + 6 * (2 - 4 * eta)
    repeated_near_side = Fraction(7, 2) + 6 * (2 - 4 * eta)
    assert (repeated_weak, repeated_constant, repeated_near_side) == (
        Fraction(47, 78),
        Fraction(19, 30),
        Fraction(5, 6),
    )
    assert 5 + 6 * (1 - 3 * eta) == 0
    assert 6 * eta / 2 == Fraction(11, 6)
    print("eleven_site_corner_powers", repeated_weak, repeated_constant, repeated_near_side)


def main() -> None:
    _check_moment_bounds()
    _check_eleven_site_powers()
    np = import_module("numpy")
    sympy = import_module("sympy")
    _, _, gram = _symbolic_geometry(np, sympy)
    rng = np.random.default_rng(20261209)
    strip = rng.uniform([1, 0.15], [2, 0.65], size=(512, 12, 2))
    radii = (1e-3, 5e-4, 2e-4)
    print("rows strip_radius median_conditional_risk")
    for rows in (11, 12):
        medians = []
        for radius in radii:
            risks = _risk(np, strip[:, :rows] * np.array([radius, 1]), gram)
            median = float(np.median(risks))
            medians.append(median)
            print(rows, radius, f"{median:.8g}")
        slope = log(medians[-1] / medians[-2]) / log(radii[-2] / radii[-1])
        assert abs(slope - 6) < 0.02
        print("conditional_growth_power", rows, f"{slope:.8f}")


if __name__ == "__main__":
    main()
