"""Replay a coordinate-only risk certificate for uniform quintic designs."""

from importlib import import_module
from itertools import combinations
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _design, _symbolic_geometry


def _relaxed_risk(np: Any, eigenvalues: Any, count: int, trace_budget: float) -> float:
    spectrum = np.maximum(eigenvalues, 0)
    for active in range(1, count + 1):
        level = (trace_budget + np.sum(spectrum[:active])) / active
        if active == count or level <= spectrum[active]:
            break
    spectrum[:count] = np.maximum(spectrum[:count], level)
    return float(np.sum(1 / spectrum)) if np.all(spectrum > 0) else float("inf")


def _augment(np: Any, rows: Any, fixed: Any, cap: float, a: float, b: float) -> tuple[int, int, int, float]:
    normal = rows.T @ rows
    eigenvalues, eigenvectors = np.linalg.eigh(normal)
    prior = np.sum(1 / eigenvalues) if eigenvalues[0] > 0 else np.inf
    if prior <= cap:
        return 0, 0, 0, float(prior)

    columns = len(normal)
    threshold = b * columns / (cap - columns / a)
    low = eigenvectors[:, eigenvalues < threshold]
    size = low.shape[1]
    assert size > 0
    projected = fixed @ low
    chosen = max(
        combinations(range(columns), size),
        key=lambda subset: np.linalg.slogdet(projected[list(subset)])[1],
    )
    added = fixed[list(chosen)]
    final_eigenvalues = np.linalg.eigvalsh(normal + added.T @ added)
    certified_information = 1 / (1 / a + b / threshold)
    assert final_eigenvalues[0] >= certified_information * (1 - 1e-10)
    final = float(np.sum(1 / final_eigenvalues))
    assert final <= cap * (1 + 1e-10)
    max_energy = np.max(np.sum(fixed**2, axis=-1))
    first = next(
        count
        for count in range(1, size + 1)
        if _relaxed_risk(np, eigenvalues, count, count * max_energy) <= cap * (1 + 1e-10)
    )
    for count in range(first, size):
        for subset in combinations(range(columns), count):
            candidate = fixed[list(subset)]
            spectrum = np.linalg.eigvalsh(normal + candidate.T @ candidate)
            if spectrum[0] > 0:
                risk = float(np.sum(1 / spectrum))
                if risk <= cap:
                    return first, size, count, risk
    return first, size, size, final


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    _, _, gram = _symbolic_geometry(np, sympy)
    whitening = np.linalg.cholesky(gram)

    def design(points: Any) -> Any:
        return np.linalg.solve(whitening, _design(np, points).T).T

    lattice = np.array([(i, j) for i in range(3) for j in range(3 - i)]) / 2
    fixed = design(0.12 + 0.64 * lattice)
    information = np.linalg.eigvalsh(fixed.T @ fixed)
    assert information[0] > 0
    columns = len(fixed)
    a = information[0] / (1 + columns**2 // 4)
    b = 1 + information[-1] / a
    rng = np.random.default_rng(20261213)
    points = rng.dirichlet(np.ones(3), size=(2048, 8))[..., :2]
    rows = [design(draw) for draw in points]
    stripe = np.column_stack((np.linspace(0.001, 0.002, 8), np.linspace(0.18, 0.65, 8) ** 1.05))
    stripe_rows = design(stripe)
    print("cap mean_lower_count mean_certified_count mean_minimal_count max_final_risk strip_count strip_final_risk")
    for factor in (1.1, 2.0, 5.0, 20.0):
        cap = float(factor * columns / a)
        repaired = [_augment(np, draw, fixed, cap, a, b) for draw in rows]
        _, _, strip_added, strip_risk = _augment(np, stripe_rows, fixed, cap, a, b)
        lower, certified, minimal, risks = zip(*repaired, strict=True)
        assert 0 < strip_added <= columns
        print(
            f"{cap:.6g} {np.mean(lower):.6g} {np.mean(certified):.6g} {np.mean(minimal):.6g} "
            f"{max(risks):.6g} {strip_added} {strip_risk:.6g}"
        )


if __name__ == "__main__":
    main()
