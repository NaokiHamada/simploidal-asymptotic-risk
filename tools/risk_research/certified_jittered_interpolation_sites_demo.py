"""Replay the displacement certificate and local acceptance probabilities."""

from importlib import import_module
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _design, _symbolic_geometry


def _proposal_rows(
    np: Any, rng: Any, centers: Any, inverse: Any, disk_radius: float, trials: int,
) -> tuple[list[Any], list[Any], Any]:
    rows, distances, coefficients = [], [], []
    for i, center in enumerate(centers):
        angle = rng.uniform(0, 2 * np.pi, size=trials)
        radius = disk_radius * np.sqrt(rng.uniform(0, 1, size=trials))
        points = center + radius[:, None] * np.column_stack((np.cos(angle), np.sin(angle)))
        cardinal = _design(np, points) @ inverse
        delta = cardinal - np.eye(len(centers))[i]
        rows.append(cardinal)
        distances.append(np.linalg.norm(delta, axis=-1))
        step = 1e-6
        offset = step * np.eye(2)
        jacobian = ((_design(np, center + offset) - _design(np, center - offset)) @ inverse).T / (2 * step)
        area_factor = np.sqrt(np.linalg.det(jacobian.T @ jacobian))
        coefficients.append(area_factor * disk_radius**2)
    return rows, distances, np.array(coefficients)


def _replay_curvature(np: Any, center: Any, inverse: Any) -> None:
    offset = 1e-20 * np.eye(2)
    jacobian = (_design(np, center + 1j * offset) @ inverse).imag.T / 1e-20
    spectrum, frame = np.linalg.eigh(jacobian.T @ jacobian)
    transform = (frame / np.sqrt(spectrum)) @ frame.T
    angles = np.arange(256) * (2 * np.pi / 256)
    directions = np.column_stack((np.cos(angles), np.sin(angles))) @ transform.T
    origin = _design(np, center[None, :]) @ inverse

    def displacement(radii: Any) -> Any:
        return _design(np, center + radii[..., None] * directions) @ inverse - origin

    # Each cardinal is a degree-five polynomial, so six evaluations determine the radial coefficients.
    nodes = np.arange(-2, 4, dtype=float) / 16
    vandermonde = np.vander(nodes, N=6, increasing=True)
    coefficients = np.linalg.solve(vandermonde, displacement(nodes[:, None]).reshape(6, -1))
    first, second, third = coefficients[1:4].reshape(3, len(angles), -1)
    cubic = 2 * np.sum(first * second, axis=-1)
    quartic = np.sum(second**2 + 2 * first * third, axis=-1)
    correction = float(2 * np.mean(3 * cubic**2 / 4 - quartic / 2))
    assert abs(correction) > 0.01
    print("radius relative_area_correction predicted_correction")
    error = []
    for radius in (0.12, 0.06, 0.03, 0.015):
        lower, upper = np.zeros(len(angles)), np.full(len(angles), 2 * radius)
        assert np.all(np.linalg.norm(displacement(upper), axis=-1) > radius)
        for _ in range(48):
            mid = (lower + upper) / 2
            inside = np.linalg.norm(displacement(mid), axis=-1) <= radius
            lower, upper = np.where(inside, mid, lower), np.where(inside, upper, mid)
        assert np.all(np.linalg.norm(lower[:, None] * directions, axis=-1) < 0.08)
        measured = float((np.mean((lower / radius) ** 2) - 1) / radius**2)
        error.append(abs(measured - correction))
        print(radius, f"{measured:.8g}", f"{correction:.8g}")
    assert error[-1] < error[0] / 8
    assert error[-1] < 0.01


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    _, _, gram = _symbolic_geometry(np, sympy)
    lattice = np.array([(i, j) for i in range(3) for j in range(3 - i)]) / 2
    centers = 0.12 + 0.64 * lattice
    inverse = np.linalg.inv(_design(np, centers))
    reference_gram = inverse.T @ gram @ inverse
    reference_risk = np.trace(reference_gram)
    rng = np.random.default_rng(20261215)
    trials = 200_000
    rows, distances, coefficients = _proposal_rows(np, rng, centers, inverse, 0.08, trials)
    shares = np.sqrt(coefficients) / np.sum(np.sqrt(coefficients))
    optimum = np.sum(np.sqrt(coefficients)) ** 2
    print(f"seed=20261215 proposals_per_site={trials} reference_risk={reference_risk:.8g}")
    print("epsilon scaled_proposal_cost ellipsoid_limit min_risk_ratio max_risk_ratio")
    for epsilon in (0.24, 0.12, 0.08):
        radii = epsilon * np.sqrt(shares)
        accepted = [row[distance <= radius] for row, distance, radius in zip(rows, distances, radii, strict=True)]
        assert all(len(allowed) for allowed in accepted)
        proposal_cost = sum(trials / len(allowed) for allowed in accepted)
        matrices = np.stack(
            [allowed[rng.integers(len(allowed), size=1024)] for allowed in accepted], axis=1
        )
        inverse_relative = np.linalg.inv(matrices)
        risk = np.einsum("ij,...ik,...jk->...", reference_gram, inverse_relative, inverse_relative)
        relative = risk / reference_risk
        assert np.all(relative >= (1 + epsilon) ** -2 * (1 - 1e-10))
        assert np.all(relative <= (1 - epsilon) ** -2 * (1 + 1e-10))
        print(
            f"{epsilon:.6g} {epsilon**2 * proposal_cost:.8g} {optimum:.8g} "
            f"{relative.min():.8g} {relative.max():.8g}"
        )
    _replay_curvature(np, centers[0], inverse)


if __name__ == "__main__":
    main()
