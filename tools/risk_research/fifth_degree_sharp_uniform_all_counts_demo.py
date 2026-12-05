"""Verify the exact corner anchor determinants and weighted-conic scales."""

from fractions import Fraction
from importlib import import_module
from typing import Any


def _check_determinants(sympy: Any) -> None:
    square_roots = [sympy.Rational(value, 40) for value in range(15, 20)]
    ordinates = [root**2 for root in square_roots]
    plain = sympy.Matrix(
        [[1, y, y**2, (y - y**2) * y, (y - y**2) ** 2] for y in ordinates]
    )
    repeated = sympy.Matrix([[2 * root**3, 2 * root, root**4, root**2, 1] for root in square_roots])
    vandermonde = sympy.Matrix([[root**power for power in range(5)] for root in square_roots])
    assert plain.det() != 0
    assert abs(repeated.det()) == 4 * abs(vandermonde.det()) > 0
    print("nonzero_simple_and_repeated_anchor_determinants", plain.det() != 0, repeated.det() != 0)


def _replay_shrinking_sites(np: Any) -> None:
    rng = np.random.default_rng(20261210)
    corner = rng.uniform(0.5, 1, size=(1024, 2))
    strip = rng.uniform([0.5, 0.15], [1, 0.65], size=(1024, 2))
    print("scale simple_corner_max_over_t3 repeated_corner_max_over_t4 side_strip_max_over_t3")
    for scale in (1e-2, 1e-3, 1e-4):
        x, y = (scale * corner).T
        weight = x * y * (1 - x - y)
        simple = x - y + y**2 + scale / 2
        repeated = (x - y + scale / 4) ** 2 - scale * y + scale**2 / 3
        sx, sy = (strip * np.array([scale, 1])).T
        side = sx**3 * sy * (1 - sx - sy)
        ratios = (
            np.max(np.abs(weight * simple)) / scale**3,
            np.max(np.abs(weight * repeated)) / scale**4,
            np.max(np.abs(side)) / scale**3,
        )
        assert all(0.01 < ratio < 3 for ratio in ratios)
        print(scale, *(f"{ratio:.8g}" for ratio in ratios))


def _check_exponents() -> None:
    print("rows simple_corner repeated_corner side_cutoff exact_cutoff")
    expected = (Fraction(1, 2), Fraction(5, 6), Fraction(7, 6), Fraction(23, 16), Fraction(5, 3))
    for rows, target in zip(range(6, 11), expected, strict=True):
        remaining = rows - 5
        simple_corner = Fraction(2 * remaining + 1, 6)
        repeated_corner = Fraction(4 * remaining + 7, 16)
        side_cutoff = Fraction(rows, 6)
        assert min(simple_corner, repeated_corner, side_cutoff) == target
        for step in (100, 1000):
            eta = 2 * (target - Fraction(1, step)) / remaining
            assert Fraction(1, 2) < eta < 1
            assert remaining * (eta - Fraction(1, 2)) < 1
            assert 4 + remaining * (2 - 4 * eta) > 0
            assert 1 + remaining * (2 - 3 * eta) > 0
            assert Fraction(7, 2) + remaining * (2 - 4 * eta) > 0
            assert 5 + remaining * (1 - 3 * eta) > 0
        print(rows, simple_corner, repeated_corner, side_cutoff, target)


def _check_skeleton_counts() -> None:
    small_cutoffs = (Fraction(1, 2), Fraction(5, 6), Fraction(7, 6), Fraction(23, 16))
    print("moment edge_rows triangle_rows skeleton_rows")
    cases = ((Fraction(1), 38), (Fraction(7, 6), 42), (Fraction(2), 67))
    for order, expected in cases:
        edge = max(4, 8 * order // 1 + 1)
        triangle = next(
            (rows for rows, cutoff in enumerate(small_cutoffs, start=6) if order < cutoff),
            max(10, 6 * order // 1 + 1),
        )
        total = 3 + 3 * edge + triangle
        assert total == expected
        print(order, edge, triangle, total)


def main() -> None:
    _check_exponents()
    _check_skeleton_counts()
    _check_determinants(import_module("sympy"))
    _replay_shrinking_sites(import_module("numpy"))


if __name__ == "__main__":
    main()
