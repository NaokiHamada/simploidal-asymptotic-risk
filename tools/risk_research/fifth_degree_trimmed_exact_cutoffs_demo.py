"""Replay weighted-strip exponent conditions and trimmed uniform designs."""

from fractions import Fraction
from importlib import import_module
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _check_angular_powers() -> None:
    print("rows cutoff radial_margin simple_endpoint_margin double_endpoint_margin")
    for rows in range(6, 10):
        remaining = rows - 5
        cutoff = min(Fraction(remaining, 2), Fraction(rows, 6))
        eta = 2 * cutoff / remaining - Fraction(1, 1000)
        q = remaining + Fraction(1, 1000)
        b = eta - Fraction(1, 2)
        margins = (
            Fraction(3, 2) - remaining * b,
            1 - q * max(Fraction(0), 2 * eta - Fraction(3, 2)),
            3 - q * max(Fraction(0), 3 * eta - 2),
        )
        assert all(margin > 0 for margin in margins)
        assert q * (2 * eta - 1) < 3
        assert 5 + remaining * (1 - 3 * eta) > 0
        print(rows, cutoff, *margins)


def _trimmed_sites(np: Any, generator: Any, trials: int, width: int) -> Any:
    need = trials * width
    chunks = []
    while need:
        batch = generator.dirichlet(np.ones(3), size=2 * need)
        accepted = batch[batch.max(axis=1) <= 0.75][:need]
        chunks.append(accepted)
        need -= len(accepted)
    return np.concatenate(chunks).reshape(trials, width, 3)


def main() -> None:
    _check_angular_powers()
    np = import_module("numpy")
    sympy = import_module("sympy")
    _, _, gram = _symbolic_geometry(np, sympy)
    rng = np.random.default_rng(20261214)
    trials, max_rows = 4096, 9
    uniform = rng.dirichlet(np.ones(3), size=(trials, max_rows))
    trimmed = _trimmed_sites(np, rng, trials, max_rows)
    print("law rows median_risk 90th_percentile 99th_percentile")
    for name, points in (("uniform", uniform), ("trimmed", trimmed)):
        previous = np.full(trials, np.inf)
        for rows in (7, 8, 9):
            risk = _risk(np, points[:, :rows, :2], gram)
            assert np.all(risk <= previous * (1 + 1e-10))
            previous = risk
            print(name, rows, *(f"{value:.6g}" for value in np.quantile(risk, [0.5, 0.9, 0.99])))


if __name__ == "__main__":
    main()
