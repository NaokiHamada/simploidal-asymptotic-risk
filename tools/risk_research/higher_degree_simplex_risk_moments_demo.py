"""Replay conic and repeated-line degeneracies of fifth-degree triangle fits."""

from fractions import Fraction
from importlib import import_module


def _conic_y(x: Fraction) -> Fraction:
    return Fraction(1, 5) + (x - Fraction(1, 4)) ** 2


def _weighted_residual(x: Fraction, y: Fraction, residual: Fraction) -> Fraction:
    z = 1 - x - y
    assert min(x, y, z) > 0
    return x * y * z * residual


def main() -> None:
    sympy = import_module("sympy")
    locations = [Fraction(i, 16) for i in range(2, 7)]
    anchors = []
    for x in locations:
        y = _conic_y(x)
        anchors.append([1, x, y, x**2, x * y, y**2])
    anchor_matrix = sympy.Matrix(anchors)
    assert anchor_matrix.rank() == 5
    a, b, c, d, e, f = anchor_matrix.nullspace()[0]
    homogeneous = sympy.Matrix(((d, e / 2, b / 2), (e / 2, f, c / 2), (b / 2, c / 2, a)))
    determinant = homogeneous.det()
    assert determinant != 0
    print(f"exact_conic_anchor_rank=5 proper_columns=6 homogeneous_determinant={determinant}")

    print("width scaled_conic_projection scaled_repeated_line_projection")
    x = Fraction(1, 4)
    for depth in range(4, 9):
        width = Fraction(1, 2**depth)
        conic = _weighted_residual(x, _conic_y(x) + width, width)
        repeated = _weighted_residual(x, Fraction(1, 3) + width, width**2)
        assert Fraction(1, 100) < conic / width < Fraction(1, 20)
        assert Fraction(1, 100) < repeated / width**2 < Fraction(1, 20)
        print(width, f"{float(conic / width):.8f}", f"{float(repeated / width**2):.8f}")

    kappa = Fraction(3, 2)
    print("rows general_sufficient_power conic_power repeated_line_power edge_power")
    for rows in range(6, 13):
        sufficient = Fraction(rows - 5, 4)
        conic = Fraction(rows - 5, 2)
        repeated = Fraction(rows - 2, 4)
        edge = kappa * rows / 6
        assert (sufficient > 1) == (rows >= 10)
        assert (min(conic, repeated, edge) <= 1) == (rows <= 7)
        print(rows, sufficient, conic, repeated, edge)

    print("dirichlet_shape sufficient_mean_count")
    for shape, expected in ((Fraction(1), 10), (Fraction(6, 5), 9), (Fraction(4, 3), 9), (kappa, 8)):
        sufficient_rows = min(n for n in range(8, 12) if n - 5 > 4 / shape)
        assert sufficient_rows == expected
        print(shape, sufficient_rows)

    print("rows sharp_power_when_density_bounded_by_product")
    for rows in range(6, 13):
        threshold = min(Fraction(rows - 5, 2), Fraction(rows - 2, 4))
        assert (threshold > 1) == (rows >= 8)
        print(rows, threshold)


if __name__ == "__main__":
    main()
