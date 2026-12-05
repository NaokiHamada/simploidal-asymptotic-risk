"""Replay quartic interior design when independent boundary estimates carry noise."""

from fractions import Fraction
from importlib import import_module
from math import factorial, isclose, prod, sqrt
from typing import Any

from tools.risk_research.optimal_fixed_simplex_design_demo import _sites


def _bernstein_system(np: Any) -> tuple[Any, Any, Any]:
    indices = [(i, j, 4 - i - j) for i in range(5) for j in range(5 - i)]
    indices.sort(key=lambda index: not all(index))
    coefficients = [factorial(4) // prod(factorial(exponent) for exponent in index) for index in indices]
    gram = np.array(
        [
            [
                2 * left * right * prod(factorial(a + b) for a, b in zip(index, other, strict=True)) / factorial(10)
                for right, other in zip(coefficients, indices, strict=True)
            ]
            for left, index in zip(coefficients, indices, strict=True)
        ]
    )
    return np.array(indices), np.array(coefficients), gram


def _dirichlet_moment(exponents: tuple[int, int, int]) -> Fraction:
    return Fraction(factorial(5) * prod(factorial(exponent + 1) for exponent in exponents), factorial(5 + sum(exponents)))


def _verify_cubature(np: Any, points: Any, weights: Any) -> Any:
    for total in range(6):
        for i in range(total + 1):
            for j in range(total - i + 1):
                exponents = (i, j, total - i - j)
                moment = _dirichlet_moment(exponents)
                assert isclose(float(weights @ np.prod(points**exponents, axis=1)), float(moment), rel_tol=1e-12)
    design_weights = weights / points.prod(axis=1)
    return design_weights / design_weights.sum()


def _cubature(np: Any) -> tuple[Any, Any]:
    special = import_module("scipy.special")
    first, first_weights = special.roots_jacobi(3, 3, 1)
    second, second_weights = special.roots_jacobi(3, 1, 1)
    first, second = (first + 1) / 2, (second + 1) / 2
    points = np.array([(u, (1 - u) * v, (1 - u) * (1 - v)) for u in first for v in second])
    weights = np.outer(first_weights, second_weights).reshape(-1)
    weights /= weights.sum()
    return points, _verify_cubature(np, points, weights)


def _seven_site_design(np: Any) -> tuple[Any, Any]:
    minus, plus = (1 - sqrt(21)) / 10, (1 + sqrt(21)) / 10
    scaled_minus = (plus / 7 - 1 / 28) / (plus - minus)
    masses = (scaled_minus / minus**2, (1 / 7 - scaled_minus) / plus**2)
    rings = [np.full((3, 3), (1 - radius) / 3) + radius * np.eye(3) for radius in (minus, plus)]
    points = np.concatenate((np.full((1, 3), 1 / 3), *rings))
    weights = np.concatenate(([9 / 28], np.repeat(np.array(masses) / 3, 3)))
    assert min(weights) > 0 and isclose(float(weights.sum()), 1)
    return points, _verify_cubature(np, points, weights)


def _check_commutator() -> None:
    sympy = import_module("sympy")
    indices = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))

    def gram(dx: int, dy: int) -> Any:
        return sympy.Matrix([[_dirichlet_moment((i + k + dx, j + l + dy, 0)) for k, l in indices] for i, j in indices])

    inverse = gram(0, 0).inv()
    x, y = inverse * gram(1, 0), inverse * gram(0, 1)
    entry = (x * y - y * x)[0, 3]
    assert entry == sympy.Rational(-1, 300)
    print(f"degree_two_commutator_row1_col4={entry}")


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    indices, coefficients, gram = _bernstein_system(np)
    exact_radius, _ = _sites(np, optimize, 3)
    aa, ab, bb = gram[:3, :3], gram[:3, 3:], gram[3:, 3:]

    xy = np.array([(i / 150, j / 150) for i in range(151) for j in range(151 - i)])
    probes = np.column_stack((xy, 1 - xy.sum(axis=1)))
    probe_basis = np.prod(probes[:, None] ** indices, axis=-1) * coefficients
    proper_probes, boundary_probes = probe_basis[:, :3], probe_basis[:, 3:]

    def sensitivity(radius: float, boundary_scale: float, covariance: Any) -> Any:
        points = np.full((3, 3), (1 - radius) / 3) + radius * np.eye(3)
        rows = np.prod(points[:, None] ** indices, axis=-1) * coefficients
        proper, boundary = rows[:, :3], rows[:, 3:]
        transfer = np.linalg.solve(proper, boundary)
        inverse = np.linalg.inv(proper.T @ proper / 3)
        dual = inverse @ (aa @ transfer - ab) @ covariance
        interior = np.sum((proper_probes @ inverse @ aa @ inverse) * proper_probes, axis=1)
        relative_boundary = boundary_probes - proper_probes @ transfer
        return interior - 2 * boundary_scale * np.sum((proper_probes @ dual) * relative_boundary, axis=1)

    def terms(radius: float, covariance: Any) -> tuple[float, float]:
        points = np.full((3, 3), (1 - radius) / 3) + radius * np.eye(3)
        basis = np.prod(points[:, None] ** indices, axis=-1) * coefficients
        proper, boundary = basis[:, :3], basis[:, 3:]
        information = proper.T @ proper / 3
        transfer = np.linalg.solve(proper, boundary)
        interior_risk = float(np.trace(np.linalg.solve(information, aa)))
        propagated = bb - ab.T @ transfer - transfer.T @ ab + transfer.T @ aa @ transfer
        assert np.linalg.eigvalsh(propagated)[0] > -1e-11
        return interior_risk, float(np.trace(covariance @ propagated))

    def risk(radius: float, boundary_scale: float, covariance: Any) -> float:
        interior, boundary = terms(radius, covariance)
        return interior + boundary_scale * boundary

    print("boundary_model scale best_radius interior_coefficient boundary_coefficient improvement_over_exact_sites quadratic_prediction")
    cases = (("independent", np.eye(len(bb))), ("common_offset", np.ones(bb.shape)))
    for name, covariance in cases:
        step = 1e-4
        left, center, right = (terms(exact_radius + offset, covariance) for offset in (-step, 0, step))
        curvature = (left[0] + right[0] - 2 * center[0]) / step**2
        boundary_slope = (right[1] - left[1]) / (2 * step)
        quadratic = boundary_slope**2 / (2 * curvature)
        for boundary_scale in (0, 0.01, 0.02, 0.04, 0.08):
            result = optimize.minimize_scalar(
                risk, args=(boundary_scale, covariance), bounds=(0.2, 0.5), method="bounded",
                options={"xatol": 1e-12},
            )
            assert result.success
            radius = float(result.x)
            if boundary_scale == 0:
                assert isclose(radius, exact_radius, abs_tol=1e-6)
            interior, boundary = terms(radius, covariance)
            assert float(sensitivity(radius, boundary_scale, covariance).max()) <= interior * (1 + 1e-8)
            improvement = risk(exact_radius, boundary_scale, covariance) - float(result.fun)
            assert improvement >= -1e-9
            predicted = boundary_scale**2 * quadratic
            print(name, boundary_scale, f"{radius:.8f}", f"{interior:.8f}", f"{boundary:.8f}",
                  f"{improvement:.9f}", f"{predicted:.9f}")

    common_offset = np.ones(bb.shape)

    def joint(radius: float, noise_scale: float) -> float:
        interior, boundary = terms(radius, common_offset)
        return sqrt(interior) + noise_scale * sqrt(boundary)

    interior_at_zero, boundary_at_zero = terms(exact_radius, common_offset)
    fraction_slope = sqrt(boundary_at_zero / interior_at_zero)
    print("relative_noise best_radius boundary_budget_fraction first_order_fraction")
    for noise_scale in (0.01, 0.04, 0.08):
        result = optimize.minimize_scalar(
            joint, args=(noise_scale,), bounds=(0.2, 0.5), method="bounded", options={"xatol": 1e-12},
        )
        assert result.success
        radius = float(result.x)
        _, boundary = terms(radius, common_offset)
        fraction = noise_scale * sqrt(boundary) / float(result.fun)
        print(noise_scale, f"{radius:.8f}", f"{fraction:.8f}", f"{noise_scale * fraction_slope:.8f}")

    uniform_transfer = np.linalg.solve(aa, ab)
    uniform_boundary = float(np.trace(bb - ab.T @ uniform_transfer))
    _check_commutator()

    def cubature_coefficient(sites: Any, weights: Any) -> float:
        rows = np.prod(sites[:, None] ** indices, axis=-1) * coefficients
        proper, boundary = rows[:, :3], rows[:, 3:]
        information = (proper.T * weights) @ proper
        cubature_transfer = np.linalg.solve(information, (proper.T * weights) @ boundary)
        np.testing.assert_allclose(cubature_transfer, uniform_transfer, atol=1e-12)
        return float(np.trace(np.linalg.solve(information, aa)))

    product_rule = cubature_coefficient(*_cubature(np))
    cubature_interior = cubature_coefficient(*_seven_site_design(np))
    assert isclose(cubature_interior, float(Fraction(1341, 560)), rel_tol=1e-12)
    assert cubature_interior < product_rule < 3
    print(f"seven_site_coefficient={cubature_interior:.8f} nine_site_coefficient={product_rule:.8f}")
    print("boundary_scale uniform_design_risk cubature_risk best_symmetric_saturated_risk")
    for boundary_scale in (1, 100, 10_000):
        uniformly_sampled = 3 + boundary_scale * uniform_boundary
        cubature_risk = cubature_interior + boundary_scale * uniform_boundary
        saturated = optimize.minimize_scalar(
            risk, args=(boundary_scale, np.eye(len(bb))), bounds=(1e-5, 1 - 1e-5), method="bounded",
        )
        assert saturated.success
        print(boundary_scale, f"{uniformly_sampled:.8f}", f"{cubature_risk:.8f}", f"{saturated.fun:.8f}")


if __name__ == "__main__":
    main()
