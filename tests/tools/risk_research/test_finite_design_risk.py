"""Exact checks for the finite-design chapter's examples."""

import math
from fractions import Fraction
from itertools import product

import pytest

from tests.sampling import _bernstein_moment, _exact_solve, _simplex_indices


def test_quadratic_midpoint_allocation_by_exact_gram() -> None:
    alphas = _simplex_indices(2, 2)
    gram = [[_bernstein_moment(a, b, frozenset(range(2)), 2) for b in alphas] for a in alphas]
    # A perturbation of each observed sample mean changes these controls.
    columns = [
        (Fraction(1), Fraction(-1, 2), Fraction(0)),
        (Fraction(0), Fraction(2), Fraction(0)),
        (Fraction(0), Fraction(-1, 2), Fraction(1)),
    ]
    energies = [sum((gram[i][j] * v[i] * v[j] for i, j in product(range(3), repeat=2)), Fraction(0)) for v in columns]
    assert energies == [Fraction(2, 15), Fraction(8, 15), Fraction(2, 15)]
    candidates = {
        (left, middle, 12 - left - middle): energies[0] / left + energies[1] / middle + energies[2] / (12 - left - middle)
        for left in range(1, 11)
        for middle in range(1, 12 - left)
    }
    assert min(candidates, key=candidates.__getitem__) == (3, 6, 3)
    assert candidates[(3, 6, 3)] == Fraction(8, 45)


def _lattice_matrix(
    alphas: list[tuple[int, ...]], degree: int
) -> list[list[Fraction]]:
    nodes = [tuple(Fraction(a, degree) for a in alpha) for alpha in alphas]
    return [
        [
            math.prod(t**a for t, a in zip(node, alpha, strict=True))
            * Fraction(math.factorial(degree), math.prod(math.factorial(a) for a in alpha))
            for alpha in alphas
        ]
        for node in nodes
    ]


@pytest.mark.parametrize("vertices, degree", [(1, 5), (2, 3), (3, 3), (3, 6), (4, 7)])
def test_shifted_lattice_proper_design_has_exact_inverse(vertices: int, degree: int) -> None:
    alphas = [alpha for alpha in _simplex_indices(vertices, degree) if min(alpha) > 0]
    design = _lattice_matrix(alphas, degree)
    n = len(design)
    identity = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    inverse = _exact_solve(design, identity)
    assert [
        [sum((design[i][k] * inverse[k][j] for k in range(n)), Fraction(0)) for j in range(n)] for i in range(n)
    ] == identity


def test_repeated_cubic_lattice_risk_by_exact_global_interpolation() -> None:
    alphas = _simplex_indices(5, 3)
    design = _lattice_matrix(alphas, 3)
    n = len(design)
    identity = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    inverse = _exact_solve(design, identity)
    face = frozenset(range(5))
    gram = [[_bernstein_moment(a, b, face, 3) for b in alphas] for a in alphas]
    triangles = [i for i, alpha in enumerate(alphas) if alpha.count(1) == 3]
    counts = [1] * n
    for i in triangles:
        counts[i] = 4
    counts[triangles[-1]] -= 1
    risk = Fraction(0)
    for column, count in zip(zip(*inverse, strict=True), counts, strict=True):
        weighted = [sum((a * b for a, b in zip(row, column, strict=True)), Fraction(0)) for row in gram]
        risk += sum((a * b for a, b in zip(weighted, column, strict=True)), Fraction(0)) / count
    assert sum(counts) == 64
    assert risk == Fraction(2557, 8400)


def test_planar_quadratic_shape_risk_by_projected_observation_impulses() -> None:
    proper: list[list[Fraction]] = []
    residuals: list[list[Fraction]] = []
    # Columns of the response are observation-coordinate impulses, with
    # two endpoint observations followed by two interior observations.
    for i, t in enumerate((Fraction(1, 4), Fraction(3, 4))):
        w = 3 * (1 - 2 * t)
        projection = [[w * w, -w], [-w, Fraction(1)]]
        projection = [[value / (1 + w * w) for value in row] for row in projection]
        for row in projection:
            proper.append([2 * t * (1 - t) * value for value in row])
            residual = [-(1 - t)**2 * value for value in row] + [-t**2 * value for value in row]
            residual.extend(Fraction(0) for _ in range(4))
            residual[4 + 2 * i : 6 + 2 * i] = row
            residuals.append(residual)

    def cross(right: list[list[Fraction]]) -> list[list[Fraction]]:
        return [
            [sum((proper[r][i] * right[r][j] for r in range(4)), Fraction(0)) for j in range(len(right[0]))]
            for i in range(2)
        ]

    fitted = _exact_solve(cross(proper), cross(residuals))
    # The midpoint has horizontal tangent. Its normal response is the
    # y coordinate with Bernstein weights (1/4, 1/2, 1/4).
    evaluated = [value / 2 for value in fitted[1]]
    evaluated[1] += Fraction(1, 4)
    evaluated[3] += Fraction(1, 4)
    assert sum(value**2 for value in evaluated[:4]) == Fraction(5, 9)
    assert sum(value**2 for value in evaluated[4:]) == Fraction(26, 9)
    assert sum(value**2 for value in evaluated) == Fraction(31, 9)
