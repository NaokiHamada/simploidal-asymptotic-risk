"""Replay the tilted-Dirichlet thresholds and boundary probability powers."""

from fractions import Fraction
from importlib import import_module
from itertools import combinations
from math import log
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _cutoffs(parameters: tuple[Fraction, Fraction, Fraction], rows: int) -> tuple[Fraction, ...]:
    residual = rows - 5
    pair = min(left + right for left, right in combinations(parameters, 2))
    return (
        Fraction(residual, 2),
        (1 + residual * pair) / 6,
        (Fraction(7, 2) + residual * pair) / 8,
        min(parameters) * rows / 6,
    )


def _replay_probability_powers(np: Any) -> None:
    shape = [1.025, 1.05, 1.04]
    nodes, weights = np.polynomial.legendre.leggauss(16)
    unit = (nodes + 1) / 2
    weights = weights / 2
    previous: dict[str, float] = {}
    ratio = 10
    print("scale region unnormalized_mass mass_scaling_power")
    for scale in (1e-2, 1e-3, 1e-4, 1e-5):
        x = (scale / 2) * (1 + unit[:, None])
        for name, y, area, expected in (
            ("side", 0.25 * (1 + unit[None, :]), scale / 8, shape[0]),
            ("corner", (scale / 2) * (1 + unit[None, :]), scale**2 / 4, sum(shape[:2])),
        ):
            density = x ** (shape[0] - 1) * y ** (shape[1] - 1) * (1 - x - y) ** (shape[2] - 1)
            mass = float(area * (weights @ density @ weights))
            slope = log(previous[name] / mass) / log(ratio) if name in previous else float("nan")
            print(scale, name, f"{mass:.8g}", f"{slope:.8g}")
            if scale <= 1e-4:
                assert abs(slope - expected) < 1e-4
            previous[name] = mass


def _replay_exact_side_mass() -> None:
    shape = Fraction(5, 4)
    normalizer = 1 / shape - 2 / (shape + 1) + 1 / (shape + 2)
    limit = 1 / (shape * normalizer)
    previous = Fraction(0)
    print("dirichlet_strip_width exact_mass scaled_mass")
    for power in (2, 3, 4):
        root = Fraction(1, 2**power)
        radius = root**4
        scaled = (1 / shape - 2 * radius / (shape + 1) + radius**2 / (shape + 2)) / normalizer
        probability = root**5 * scaled
        assert previous < scaled < limit
        previous = scaled
        print(radius, probability, f"{float(scaled):.6f}")
    assert abs(float(previous / limit) - 1) < 1e-4


def _replay_interior_quantiles(np: Any) -> None:
    _, _, gram = _symbolic_geometry(np, import_module("sympy"))
    rng = np.random.default_rng(20261206)
    print("dirichlet_rows shapes moment_guarantee median_risk 90th_percentile 99th_percentile")
    for rows, shapes, endpoint in (
        (27, (1.25, 1.5, 1.5), Fraction(45, 8)),
        (8, (1.3, 1.3, 1.3), Fraction(7, 6)),
    ):
        sites = rng.dirichlet(shapes, size=(4096, rows))[..., :2]
        quantiles = np.quantile(_risk(np, sites, gram), [0.5, 0.9, 0.99])
        print(rows, shapes, endpoint, *(f"{value:.6g}" for value in quantiles))


def main() -> None:
    maximum = Fraction(21, 20)
    asymmetric = (Fraction(1), Fraction(41, 40), maximum)
    symmetric = (maximum, maximum, maximum)
    print("rows asymmetric_cutoff symmetric_cutoff")
    for rows in range(6, 15):
        print(rows, min(_cutoffs(asymmetric, rows)), min(_cutoffs(symmetric, rows)))
    assert min(_cutoffs(asymmetric, 8)) == Fraction(283, 240)
    assert min(_cutoffs(asymmetric, 9)) == Fraction(29, 20)
    symmetric_ten = _cutoffs(symmetric, 10)
    assert symmetric_ten[2] == symmetric_ten[3] == min(symmetric_ten) == Fraction(7, 4)
    assert all(min(_cutoffs(asymmetric, rows)) == Fraction(rows, 6) for rows in range(10, 41))
    for shape, expected_rows in ((Fraction(5, 4), 18), (Fraction(7, 5), 45)):
        first_sharp = next(
            rows for rows in range(10, 100)
            if (Fraction(3, 2) - shape) * (rows - 5) >= 5 * shape - 3
        )
        assert first_sharp == expected_rows
        cutoff = min(_cutoffs((shape,) * 3, first_sharp))
        assert cutoff == shape * first_sharp / 6
        assert cutoff == Fraction(first_sharp - 5, 4) + Fraction(1, 2)
        print("side_dominated", shape, first_sharp, cutoff)
    for order, expected in ((1, 35), (2, 63)):
        edge = max(4, 8 * order // maximum + 1, 6 * order + 2)
        triangle = next(rows for rows in range(6, 20) if order < min(_cutoffs(symmetric, rows)))
        total = 3 + 3 * edge + triangle
        assert total == expected
        print("skeleton", order, edge, triangle, total)
    np = import_module("numpy")
    _replay_probability_powers(np)
    _replay_exact_side_mass()
    _replay_interior_quantiles(np)


if __name__ == "__main__":
    main()
