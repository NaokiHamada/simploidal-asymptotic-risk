"""Replay a joint structural discovery and conditional fitting budget on ZDT3."""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from math import comb, sqrt
from typing import Any

from tools.risk_research.zdt3_dominance_certificates_demo import _intervals, _query, _reference, _zdt3_slice

TOTAL_BUDGET = 384
STRUCTURAL_CALLS = 129
ROWS = 5
NOISE = 0.025


@dataclass(frozen=True)
class Risk:
    candidate_bias: float
    candidate_variance: float
    pareto_bias: float
    pareto_variance: float


def _components(points: dict[float, float]) -> list[tuple[float, float]]:
    retained: list[tuple[float, float]] = []
    for cell in _intervals(points):
        if cell.dominated:
            continue
        if retained and retained[-1][1] == cell.left:
            retained[-1] = (retained[-1][0], cell.right)
        else:
            retained.append((cell.left, cell.right))
    return retained


def _basis(np: Any, parameter: Any, degree: int) -> Any:
    return np.column_stack([
        comb(degree, i) * parameter**i * (1 - parameter) ** (degree - i) for i in range(degree + 1)
    ])


def _risk(np: Any, piece: tuple[float, float], truth: list[tuple[float, float]], degree: int) -> Risk:
    lower, upper = piece
    design = np.linspace(0, 1, ROWS)
    basis = _basis(np, design, degree)
    inv_gram = np.linalg.inv(basis.T @ basis)
    locations = lower + (upper - lower) * design
    exact = np.array([_zdt3_slice(float(s)) for s in locations])
    mean_controls = inv_gram @ basis.T @ exact
    quadrature, weights = np.polynomial.legendre.leggauss(48)

    def score(start: float, end: float) -> tuple[float, float]:
        radius = (end - start) / 2
        locations = (start + end) / 2 + radius * quadrature
        evaluation = _basis(np, (locations - lower) / (upper - lower), degree)
        exact_values = np.array([_zdt3_slice(float(s)) for s in locations])
        residual = evaluation @ mean_controls - exact_values
        # The target measure is ordinary length in t=s**2, not length in the query coordinate.
        measure = weights * radius * 2 * locations
        bias = float(measure @ residual**2)
        variance = float(measure @ np.einsum("ni,ij,nj->n", evaluation, inv_gram, evaluation))
        return bias, variance * NOISE**2

    candidate_bias, candidate_variance = score(lower, upper)
    target_bias = target_variance = 0.0
    for start, end in truth:
        overlap_left, overlap_right = max(lower, sqrt(start)), min(upper, sqrt(end))
        if overlap_left < overlap_right:
            bias, variance = score(overlap_left, overlap_right)
            target_bias += bias
            target_variance += variance
    return Risk(candidate_bias, candidate_variance, target_bias, target_variance)


def _blocks(risks: list[Risk], budget: int, optimal: bool) -> list[int]:
    counts = [1] * len(risks)
    for block in range(budget - len(risks)):
        if optimal:
            index = max(range(len(risks)), key=lambda i: risks[i].candidate_variance / (counts[i] * (counts[i] + 1)))
        else:
            index = block % len(risks)
        counts[index] += 1
    return counts


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    front = _reference(np, scipy)
    fit_budget = TOTAL_BUDGET - STRUCTURAL_CALLS
    assert fit_budget % ROWS == 0
    print(f"budget={TOTAL_BUDGET} structural={STRUCTURAL_CALLS} fit={fit_budget} noise={NOISE:g}")
    print("policy degree pieces candidate_t_length allocation candidate_bias candidate_variance pareto_bias pareto_variance")
    best_at_noise: list[tuple[str, float, int, float]] = []
    for policy in ("uniform_t", "adaptive"):
        points = _query(policy, STRUCTURAL_CALLS, _zdt3_slice)
        pieces = _components(points)
        for left, right in front:
            assert any(start**2 <= left + 1e-10 and end**2 >= right - 1e-10 for start, end in pieces)
        retained_length = sum(end**2 - start**2 for start, end in pieces)
        optimal_risks = []
        for degree in (1, 2, 3):
            risks = [_risk(np, piece, front, degree) for piece in pieces]
            candidate_bias = sum(risk.candidate_bias for risk in risks)
            pareto_bias = sum(risk.pareto_bias for risk in risks)
            for use_optimum in (False, True):
                counts = _blocks(risks, fit_budget // ROWS, use_optimum)
                assert ROWS * sum(counts) + len(points) == TOTAL_BUDGET
                candidate_variance = sum(risk.candidate_variance / n for risk, n in zip(risks, counts, strict=True))
                pareto_variance = sum(risk.pareto_variance / n for risk, n in zip(risks, counts, strict=True))
                label = "risk" if use_optimum else "equal"
                if use_optimum:
                    optimal_risks.append((degree, candidate_bias, candidate_variance / NOISE**2))
                print(
                    policy, degree, len(pieces), f"{retained_length:.6f}", label,
                    f"{candidate_bias:.8f}", f"{candidate_variance:.8f}",
                    f"{pareto_bias:.8f}", f"{pareto_variance:.8f}",
                )

        for scale in (0.025, 0.15, 0.5):
            degree, bias, variance = min(optimal_risks, key=lambda result: result[1] + scale**2 * result[2])
            best_at_noise.append((policy, scale, degree, bias + scale**2 * variance))
    print("policy noise oracle_best_degree candidate_risk")
    for policy, scale, degree, objective in best_at_noise:
        print(policy, scale, degree, f"{objective:.8f}")



if __name__ == "__main__":
    main()
