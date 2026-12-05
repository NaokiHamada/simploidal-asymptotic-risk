"""Replay the sharp boundary-dominance rate along a quartic design mixture."""

from importlib import import_module
from itertools import permutations
from typing import Any

from tools.risk_research.certified_quartic_cubature_demo import _orbit_functions
from tools.risk_research.optimal_fixed_simplex_design_demo import _sites
from tools.risk_research.optimal_sites_with_boundary_uncertainty_demo import _bernstein_system


def _transfer_design(np: Any, sympy: Any) -> tuple[Any, Any]:
    # Rational point within the displayed digits of the isolated design radius.
    radius = sympy.Rational(-352238965048342462, 10**18)
    values_u, values_v, masses = _orbit_functions(sympy, radius)
    other = np.roots([1, -1, float(values_u[-1]), -float(values_v[-1])])
    assert np.max(np.abs(other.imag)) < 1e-12
    ring = np.full((3, 3), (1 - float(radius)) / 3) + float(radius) * np.eye(3)
    points = np.concatenate(([[1 / 3] * 3], ring, list(permutations(other.real))))
    weighted = np.repeat(np.array(masses, dtype=float) / [1, 3, 6], [1, 3, 6])
    weights = weighted / points.prod(axis=1)
    return points, weights / weights.sum()


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    optimize = import_module("scipy.optimize")
    indices, coefficients, gram = _bernstein_system(np)
    g, cross = gram[:3, :3], gram[:3, 3:]
    exact_transfer = np.linalg.solve(g, cross)

    def moments(points: Any, weights: Any) -> tuple[Any, Any]:
        rows = np.prod(points[:, None] ** indices, axis=-1) * coefficients
        proper, boundary = rows[:, :3], rows[:, 3:]
        return (proper.T * weights) @ proper, (proper.T * weights) @ boundary

    fixed, cross_fixed = moments(_sites(np, optimize, 3)[1], np.full(3, 1 / 3))
    transfer, cross_transfer = moments(*_transfer_design(np, sympy))
    np.testing.assert_allclose(np.linalg.solve(transfer, cross_transfer), exact_transfer, atol=1e-12)
    information_shift, cross_shift = fixed - transfer, cross_fixed - cross_transfer
    inverse = np.linalg.inv(transfer)
    derivative = -float(np.trace(g @ inverse @ information_shift @ inverse))
    transfer_derivative = np.linalg.solve(transfer, cross_shift - information_shift @ exact_transfer)
    curvature = float(np.sum(transfer_derivative * (g @ transfer_derivative)))
    coefficient = derivative**2 / (4 * curvature)
    baseline = float(np.trace(g @ inverse))
    print(f"limiting_interior_coefficient={baseline:.10f} mixture_improvement_coefficient={coefficient:.7f}")
    print("boundary_scale mixture_mass scaled_transfer_error scaled_risk_improvement")
    for scale in (100, 1000, 10_000, 100_000):
        def centered_risk(mass: float) -> float:
            information = transfer + mass * information_shift
            response = cross_transfer + mass * cross_shift
            error = np.linalg.solve(information, response) - exact_transfer
            return float(np.trace(np.linalg.solve(information, g)) + scale * np.sum(error * (g @ error)))

        optimum = optimize.minimize_scalar(centered_risk, bounds=(0, 1), method="bounded", options={"xatol": 1e-12})
        assert optimum.success
        mass = float(optimum.x)
        error = np.linalg.solve(transfer + mass * information_shift, cross_transfer + mass * cross_shift) - exact_transfer
        improvement = scale * (baseline - float(optimum.fun))
        print(scale, f"{mass:.8f}", f"{scale * np.linalg.norm(error):.7f}", f"{improvement:.7f}")
    assert abs(improvement / coefficient - 1) < 0.01


if __name__ == "__main__":
    main()
