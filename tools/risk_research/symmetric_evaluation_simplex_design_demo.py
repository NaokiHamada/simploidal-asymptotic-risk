"""Replay the change of optimal support under symmetric evaluation weights."""

from importlib import import_module
from math import exp, expm1, isclose, log1p, prod, sqrt
from typing import Any

from tools.risk_research.optimal_fixed_simplex_design_demo import _sites


def _log_f(radius: float, coordinates: int) -> float:
    return 2 * (log1p((coordinates - 1) * radius) + (coordinates - 1) * log1p(-radius))


def _centroid_threshold(radius: float, coordinates: int) -> float:
    logarithm = _log_f(radius, coordinates)
    return radius**2 * exp(logarithm) / (-expm1(logarithm))


def _evaluation_gram(np: Any, difference: float) -> Any:
    shapes = (1 + difference, 1, 1)
    denominator = prod(sum(shapes) + j for j in range(8))
    return np.array(
        [
            [prod(shape + j for k, shape in enumerate(shapes) for j in range(2 + (k == i) + (k == l))) / denominator
             for l in range(3)]
            for i in range(3)
        ]
    )


def _perturb(np: Any, optimize: Any) -> None:
    _, sites = _sites(np, optimize, 3)
    origin = np.concatenate((sites[:, :2].reshape(-1), np.full(2, 1 / 3)))
    transform = np.vstack((np.eye(2), -np.ones(2)))
    xy = np.array([(i / 150, j / 150) for i in range(151) for j in range(151 - i)])
    probes = np.column_stack((xy, 1 - xy.sum(axis=1)))
    probe_rows = probes.prod(axis=1, keepdims=True) * probes

    def objective(parameters: Any, gram: Any) -> tuple[float, Any]:
        first = parameters[:6].reshape(3, 2)
        points = np.column_stack((first, 1 - first.sum(axis=1)))
        weights = np.append(parameters[6:], 1 - parameters[6:].sum())
        products = points.prod(axis=1)
        rows = products[:, None] * points
        inverse = np.linalg.inv((rows.T * weights) @ rows)
        dual = inverse @ gram @ inverse
        projected = rows @ dual
        scores = np.sum(rows * projected, axis=1)
        products_derivative = products[:, None] * ((1 / points) @ transform)
        rows_derivative = products_derivative[:, None, :] * points[:, :, None] + products[:, None, None] * transform
        location_grad = -2 * weights[:, None] * np.einsum("ijk,ij->ik", rows_derivative, projected)
        weight_grad = scores[-1] - scores[:-1]
        return float(np.trace(gram @ inverse)), np.concatenate((location_grad.reshape(-1), weight_grad))

    print("evaluation_perturbation displacement displacement_over_perturbation")
    for change in (0.04, 0.02, 0.01):
        gram = _evaluation_gram(np, change)
        result = optimize.minimize(objective, origin, args=(gram,), jac=True, method="BFGS", options={"gtol": 1e-10})
        assert np.linalg.norm(result.jac) < 1e-7
        displacement = float(np.linalg.norm(result.x - origin))
        locations = result.x[:6].reshape(3, 2)
        chosen = np.column_stack((locations, 1 - locations.sum(axis=1)))
        weights = np.append(result.x[6:], 1 - result.x[6:].sum())
        assert min(chosen.min(), weights.min()) > 0
        fitted_rows = chosen.prod(axis=1, keepdims=True) * chosen
        inverse = np.linalg.inv((fitted_rows.T * weights) @ fitted_rows)
        sensitivities = np.sum((probe_rows @ inverse @ gram @ inverse) * probe_rows, axis=1)
        assert float(sensitivities.max()) <= float(result.fun) * (1 + 1e-8)
        print(change, f"{displacement:.8f}", f"{displacement / change:.8f}")


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    radial = np.linspace(0, 1 - 1e-10, 50_001)
    _perturb(np, optimize)
    print("dimension ratio_threshold evaluation_ratio orbit_radius orbit_mass centroid_mass")
    for coordinates in (3, 4, 5, 6):
        result = optimize.minimize_scalar(
            lambda radius: -_centroid_threshold(radius, coordinates), bounds=(1e-5, 0.999), method="bounded",
            options={"xatol": 1e-13},
        )
        assert result.success
        threshold_radius, threshold_sensitivity = float(result.x), -float(result.fun)
        threshold_ratio = (coordinates - 1) * threshold_sensitivity / threshold_radius**4
        threshold_product = exp(_log_f(threshold_radius, coordinates))
        radial_product = (1 + (coordinates - 1) * radial) ** 2 * (1 - radial) ** (2 * (coordinates - 1))

        def quartic(radius: float, ratio: float) -> float:
            return coordinates * ratio * radius**4 + (coordinates**2 - 1) * radius**2 - (coordinates - 2) * radius - 1

        for relative_ratio in (0.5, 1, 4):
            ratio = relative_ratio * threshold_ratio
            if relative_ratio <= 1:
                radius = float(optimize.brentq(quartic, 0, 1, args=(ratio,)))
                orbit_mass = 1.0
            else:
                radius = threshold_radius
                information_ratio = sqrt((coordinates - 1) * threshold_sensitivity / ratio)
                orbit_mass = information_ratio / (threshold_product * radius**2 + information_ratio * (1 - threshold_product))
            product = exp(_log_f(radius, coordinates))
            constant_info = 1 - orbit_mass + orbit_mass * product
            tangent_info = orbit_mass * product * radius**2
            criterion = ratio / constant_info + (coordinates - 1) / tangent_info
            sensitivity = radial_product * (ratio / constant_info**2 + (coordinates - 1) * radial**2 / tangent_info**2)
            assert float(sensitivity.max()) <= criterion * (1 + 5e-10)
            if relative_ratio > 1:
                assert isclose(float(sensitivity[0]), criterion, rel_tol=5e-10)
            print(coordinates - 1, f"{threshold_ratio:.3f}", f"{ratio:.3f}", f"{radius:.7f}", f"{orbit_mass:.7f}", f"{1-orbit_mass:.7f}")


if __name__ == "__main__":
    main()
