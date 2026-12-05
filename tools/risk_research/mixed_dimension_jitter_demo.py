"""Replay variance-weighted jitter on two glued cubic triangles."""

from fractions import Fraction
from importlib import import_module
from math import factorial, prod
from typing import Any


def _geometry(np: Any) -> tuple[Any, Any, list[tuple[int, Any]], Any]:
    multiindices = [(i, j, 3 - i - j) for i in range(4) for j in range(4 - i)]
    multinomial = [factorial(3) // prod(factorial(value) for value in row) for row in multiindices]
    keys: dict[tuple[tuple[int, int], ...], int] = {}
    local_to_global = []
    centers = []
    for triangle, vertices in enumerate(((0, 1, 2), (0, 1, 3))):
        mapping = []
        for alpha in multiindices:
            key = tuple((vertex, power) for vertex, power in zip(vertices, alpha, strict=True) if power)
            if key not in keys:
                keys[key] = len(keys)
                centers.append((triangle, np.array(alpha) / 3))
            mapping.append(keys[key])
        local_to_global.append(mapping)

    def basis(triangle: int, barycentric: Any) -> Any:
        local = np.prod(barycentric[..., None, :] ** np.array(multiindices), axis=-1) * multinomial
        rows = np.zeros((*barycentric.shape[:-1], len(keys)), dtype=barycentric.dtype)
        rows[..., local_to_global[triangle]] = local
        return rows

    local_gram = np.array(
        [
            [
                float(
                    Fraction(
                        multinomial[i] * multinomial[j] * prod(factorial(a + b) for a, b in zip(alpha, beta, strict=True)),
                        factorial(8),
                    )
                )
                for j, beta in enumerate(multiindices)
            ]
            for i, alpha in enumerate(multiindices)
        ]
    )
    gram = np.zeros((len(keys), len(keys)))
    for mapping in local_to_global:
        gram[np.ix_(mapping, mapping)] += local_gram
    inverse = np.linalg.inv(np.stack([basis(triangle, site) for triangle, site in centers]))
    assert len(centers) == 16
    return basis, gram, centers, inverse


def _radii(np: Any, dimensions: Any, coefficients: Any, epsilon: float) -> Any:
    half = dimensions / 2

    def squares(multiplier: float) -> Any:
        return (half * coefficients / multiplier) ** (1 / (half + 1))

    low, high = 1.0, 1.0
    while np.sum(squares(low)) < epsilon**2:
        low /= 2
    while np.sum(squares(high)) > epsilon**2:
        high *= 2
    for _ in range(60):
        mid = float(np.sqrt(low * high))
        if np.sum(squares(mid)) > epsilon**2:
            low = mid
        else:
            high = mid
    return np.sqrt(squares(high))


def _proposals(
    np: Any, rng: Any, centers: list[tuple[int, Any]], cardinal: Any, trials: int,
) -> tuple[list[Any], list[Any], Any, Any]:
    euclidean = np.eye(3)
    disk_axes = np.vstack(([1, -1, 0], [1, 1, -2])) / np.sqrt(np.array([2, 6]))[:, None]
    proposals, distances, dimensions, coefficients = [], [], [], []
    for i, (triangle, center) in enumerate(centers):
        support = np.flatnonzero(center)
        dimension = len(support) - 1
        if not dimension:
            proposals.append(cardinal(i, triangle, center[None, :]))
            continue
        if dimension == 1:
            axes = (euclidean[support[0]] - euclidean[support[1]])[None, :] / np.sqrt(2)
            offsets = rng.uniform(-0.1, 0.1, size=(trials, 1))
        else:
            axes = disk_axes
            angle = rng.uniform(0, 2 * np.pi, size=trials)
            radius = 0.1 * np.sqrt(rng.uniform(0, 1, size=trials))
            offsets = radius[:, None] * np.column_stack((np.cos(angle), np.sin(angle)))
        cardinal_rows = cardinal(i, triangle, center + offsets @ axes)
        proposals.append(cardinal_rows)
        distances.append(np.linalg.norm(cardinal_rows - np.eye(len(centers))[i], axis=-1))
        derivative = cardinal(i, triangle, center + 1e-20j * axes).imag / 1e-20
        coefficients.append(np.sqrt(np.linalg.det(derivative @ derivative.T)) * 0.1**dimension)
        dimensions.append(dimension)
    return proposals, distances, np.array(dimensions), np.array(coefficients)


def main() -> None:
    np = import_module("numpy")
    basis, gram, centers, inverse = _geometry(np)
    root_variance = np.sqrt(np.linspace(0.7, 1.8, len(centers)))
    reference_gram = (inverse * root_variance).T @ gram @ (inverse * root_variance)
    reference_risk = np.trace(reference_gram)
    rng = np.random.default_rng(20261217)

    def cardinal(site: int, triangle: int, barycentric: Any) -> Any:
        return (basis(triangle, barycentric) @ inverse) * (root_variance / root_variance[site])

    trials = 80_000
    proposals, distances, dimensions, coefficients = _proposals(np, rng, centers, cardinal, trials)
    assert np.count_nonzero(dimensions == 1) == 10
    assert np.count_nonzero(dimensions == 2) == 2
    limit = np.sum(np.sqrt(coefficients[dimensions == 2])) ** 2
    print(f"seed=20261217 proposals_per_site={trials} reference_risk={reference_risk:.8g}")
    print("epsilon mean_edge_radius mean_triangle_radius scaled_cost ellipsoid_cost max_risk_ratio")
    for epsilon in (0.4, 0.25, 0.15):
        radii = _radii(np, dimensions, coefficients, epsilon)
        bounds = iter(zip(distances, radii, strict=True))
        cost = 0.0
        rows = []
        for offered in proposals:
            if len(offered) == 1:
                rows.append(np.repeat(offered, 256, axis=0))
                continue
            distance, radius = next(bounds)
            accepted = offered[distance <= radius]
            assert len(accepted)
            cost += trials / len(accepted)
            rows.append(accepted[rng.integers(len(accepted), size=256)])
        inverse_relative = np.linalg.inv(np.stack(rows, axis=1))
        risk = np.einsum("ij,...ik,...jk->...", reference_gram, inverse_relative, inverse_relative) / reference_risk
        assert np.all(risk >= (1 + epsilon) ** -2)
        assert np.all(risk <= (1 - epsilon) ** -2)
        ellipsoid_cost = epsilon**2 * np.sum(coefficients / radii**dimensions)
        print(
            f"{epsilon:.5g} {radii[dimensions == 1].mean():.7g} "
            f"{radii[dimensions == 2].mean():.7g} {epsilon**2 * cost:.7g} {ellipsoid_cost:.7g} {risk.max():.7g}"
        )
    epsilon = 1e-6
    radii = _radii(np, dimensions, coefficients, epsilon)
    scaled = epsilon**2 * np.sum(coefficients / radii**dimensions)
    assert abs(scaled / limit - 1) < 0.01
    print(f"limiting_scaled_cost={limit:.7g} ellipsoid_cost_at_{epsilon:g}={scaled:.7g}")


if __name__ == "__main__":
    main()
