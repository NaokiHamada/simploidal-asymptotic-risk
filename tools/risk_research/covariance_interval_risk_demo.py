"""Replay sharp covariance-interval risk factors on a quadratic interval."""

from importlib import import_module
from math import comb, factorial
from typing import Any


def _extremum(np: Any, a: Any, b: Any, half_width: float, sign: int, bounds: Any) -> tuple[float, float]:
    lower, upper = map(float, bounds)
    for _ in range(54):
        factor = (lower + upper) / 2
        eigenvalues = np.linalg.eigvalsh(a - factor * b)
        difference = eigenvalues.sum() + sign * half_width * np.abs(eigenvalues).sum()
        if difference > 0:
            lower = factor
        else:
            upper = factor
    factor = (lower + upper) / 2
    eigenvalues, vectors = np.linalg.eigh(a - factor * b)
    covariance = (vectors * (1 + sign * half_width * np.sign(eigenvalues))) @ vectors.T
    assert np.all(np.abs(np.linalg.eigvalsh(covariance) - 1) <= half_width + 1e-12)
    realized = float(np.trace(covariance @ a) / np.trace(covariance @ b))
    assert abs(factor - realized) < 1e-12
    return factor, realized


def main() -> None:
    np = import_module("numpy")
    orders = np.arange(3)
    coefficients = np.array([1, 2, 1])

    def design(sites: tuple[float, ...]) -> Any:
        x = np.array(sites)[:, None]
        return coefficients * x**orders * (1 - x) ** (2 - orders)

    gram = np.array(
        [
            [comb(2, i) * comb(2, j) * factorial(i + j) * factorial(4 - i - j) / 120 for j in range(3)]
            for i in range(3)
        ]
    )
    root_variances = np.sqrt([0.5, 1.0, 3.0])

    def risk_matrix(sites: tuple[float, ...]) -> Any:
        cardinal = np.linalg.inv(design(sites)) * root_variances
        return cardinal.T @ gram @ cardinal

    a, b = risk_matrix((0, 0.55, 1)), risk_matrix((0, 0.5, 1))
    inverse_cholesky = np.linalg.inv(np.linalg.cholesky(b))
    unrestricted = np.linalg.eigvalsh(inverse_cholesky @ a @ inverse_cholesky.T)[[0, -1]]
    nominal = np.trace(a) / np.trace(b)
    print(f"nominal_factor={nominal:.9g} all_covariances={unrestricted.tolist()}")
    print("half_width lowest_factor highest_factor witness_low witness_high")
    for radius in (0.0, 0.2, 0.5, 0.9, 0.999):
        low, witness_low = _extremum(np, a, b, radius, -1, unrestricted)
        high, witness_high = _extremum(np, a, b, radius, 1, unrestricted)
        assert unrestricted[0] <= low + 1e-12 and high <= unrestricted[1] + 1e-12
        assert low <= nominal + 1e-12 and nominal <= high + 1e-12
        print(f"{radius:.6g} {low:.9g} {high:.9g} {witness_low:.9g} {witness_high:.9g}")


if __name__ == "__main__":
    main()
