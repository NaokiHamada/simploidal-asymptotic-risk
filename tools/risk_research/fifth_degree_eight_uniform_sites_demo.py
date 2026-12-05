"""Check the corner-shell powers and replay nested seven-to-nine uniform designs."""

from fractions import Fraction
from importlib import import_module

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _check_powers() -> None:
    eta = Fraction(17, 25)
    p = Fraction(5, 4)
    b = eta - Fraction(1, 2)
    assert Fraction(33, 50) * Fraction(3, 4) + Fraction(19, 25) / 4 > eta
    assert 4 * b < 1 and 2 + 4 * (1 - 2 * eta) > 0
    assert Fraction(3, 2) * p < 2
    assert 15 * b < 3 and 15 * (3 * eta - 2) < 3 and eta + b < 1
    assert 3 * (2 * eta - 1) < 2
    powers = {
        "nonrepeated_weak_gradient": 12 - 16 * eta,
        "nonrepeated_strong_gradient": 9 - 12 * eta,
        "nonrepeated_gradient_shell": 3 - 4 * eta,
        "repeated_weak_gradient": Fraction(93, 10) - 12 * eta,
        "repeated_strong_gradient": 7 - 9 * eta,
        "repeated_gradient_shell": Fraction(23, 10) - 3 * eta,
        "near_side_square": 8 - 9 * eta,
    }
    assert all(power > 0 for power in powers.values())
    for name, power in powers.items():
        print(name, power)
    assert Fraction(3, 2) * eta == Fraction(51, 50)


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    _check_powers()
    _, _, gram = _symbolic_geometry(np, sympy)
    rng = np.random.default_rng(20261208)
    sites = rng.dirichlet(np.ones(3), size=(4096, 9))[..., :2]
    print("seed=20261208 trials=4096")
    print("uniform_rows median_risk 90th_percentile 99th_percentile")
    previous = np.full(len(sites), np.inf)
    for rows in (7, 8, 9):
        risk = _risk(np, sites[:, :rows], gram)
        assert np.all(risk <= previous * (1 + 1e-10))
        previous = risk
        print(rows, *(f"{value:.6g}" for value in np.quantile(risk, [0.5, 0.9, 0.99])))


if __name__ == "__main__":
    main()
