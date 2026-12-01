"""Exact checks for the finite-design chapter's examples."""

import math
from fractions import Fraction
from itertools import combinations, permutations, product

import pytest

from tests.sampling import _bernstein_moment, _exact_solve, _simplex_indices


@pytest.mark.parametrize("exponents", [(0, 1), (0, 2), (0, 1, 2), (0, 3, 6), (0, 2, 3, 4), (0, 1, 3, 5)])
def test_curve_rank_witness_at_sharp_row_count(exponents: tuple[int, ...]) -> None:
    proper = exponents[-1]
    rank = len(exponents)
    count = (rank * proper + rank - 2) // (rank - 1)
    # Rows express the exact vanishing of each tangent cross product
    # with the curve derivative's first component, which is one.
    rows = []
    for i in range(1, count + 1):
        t = Fraction(i, count + 1)
        for j, power in enumerate(exponents[1:], start=1):
            row = [-t ** (power + d) for d in range(proper)] + [Fraction(0)] * (proper * (rank - 1))
            row[j * proper : (j + 1) * proper] = [t**d for d in range(proper)]
            rows.append(row)
    gram = [[sum((u * v for u, v in zip(a, b, strict=True)), Fraction(0)) for b in zip(*rows)] for a in zip(*rows)]
    rhs = [[Fraction(i == 0)] for i in range(proper * rank)]
    result = _exact_solve(gram, rhs)
    assert [sum(a * v[0] for a, v in zip(row, result, strict=True)) for row in gram] == [row[0] for row in rhs]
    assert (count - 1) * (rank - 1) < proper * rank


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


def test_beta_three_three_quadratic_expected_risk_by_exact_gram() -> None:
    alphas = _simplex_indices(2, 2)
    gram = [[_bernstein_moment(a, b, frozenset(range(2)), 2) for b in alphas] for a in alphas]
    # A Beta(3,3) interior row at t gives boundary transfer ratios
    # (1-t)/(2t) and t/(2(1-t)). Integrate their first two moments.
    def integral(left: int, right: int) -> Fraction:
        return Fraction(math.factorial(left) * math.factorial(right), math.factorial(left + right + 1))

    normalizer = integral(2, 2)
    first = integral(1, 3) / (2 * normalizer)
    second = integral(0, 4) / (4 * normalizer)
    interior = gram[1][1] * integral(0, 0) / (4 * normalizer)
    boundary = [gram[j][j] - 2 * first * gram[j][1] + second * gram[1][1] for j in (0, 2)]
    assert interior == 1
    assert boundary == [Fraction(1, 4)] * 2
    assert interior + sum(boundary) == Fraction(3, 2)


@pytest.mark.parametrize(
    ("proper", "rows", "beta", "left", "right"),
    [
        (3, 3, Fraction(2, 3), Fraction(1), Fraction(1)),
        (2, 4, Fraction(3, 2), Fraction(1), Fraction(1)),
        (2, 5, Fraction(2), Fraction(1), Fraction(1)),
        (2, 7, Fraction(3), Fraction(1), Fraction(1)),
        (3, 7, Fraction(2), Fraction(1), Fraction(1)),
        (2, 4, Fraction(2), Fraction(3, 2), Fraction(2)),
        (2, 6, Fraction(4), Fraction(2), Fraction(3)),
        (3, 6, Fraction(2), Fraction(5, 2), Fraction(3, 2)),
    ],
)
def test_interval_spacing_sectors_admit_an_integrable_subdesign(
    proper: int, rows: int, beta: Fraction, left: Fraction, right: Fraction
) -> None:
    # Check every choice of sorted spacing order directly by the individual
    # interpolation denominators, independently of the component-cap proof.
    selections = list(combinations(range(1, rows + 1), proper))
    scale = math.lcm(beta.denominator, left.denominator, right.denominator)
    exponent_scale = int(beta * scale)
    edge_weights = [int((shape - 1) * scale) for shape in (left, right)]
    for ranks in permutations(range(1, rows + 2)):
        max_gap = [
            [max(ranks[i:j], default=0) for j in range(rows + 2)]
            for i in range(rows + 1)
        ]
        endpoints = [(max_gap[0][i], max_gap[i][-1]) for i in range(rows + 1)]
        density_powers = [0] * (rows + 2)
        for endpoint_ranks in endpoints[1:]:
            for rank, weight in zip(endpoint_ranks, edge_weights, strict=True):
                density_powers[rank] += weight
        integrable_prefix = [
            rank * scale + sum(density_powers[: rank + 1]) for rank in range(1, rows + 1)
        ]
        for indices in selections:
            admissible = True
            for i in indices:
                factors = sorted(
                    (
                        *endpoints[i],
                        *(max_gap[min(i, j)][max(i, j)] for j in indices if i != j),
                    )
                )
                if any(
                    k * exponent_scale >= integrable_prefix[rank - 1]
                    for k, rank in enumerate(factors, 1)
                    if rank <= rows
                ):
                    admissible = False
                    break
            if admissible:
                break
        else:
            pytest.fail(f"no integrable selection for spacing ranks {ranks}")


def test_glued_quadratic_lattice_weights_from_global_interpolation() -> None:
    # Node and coefficient ordering: two exterior endpoints flanking the
    # shared endpoint, followed by the two midpoints.
    design = [[Fraction(i == j) for j in range(5)] for i in range(5)]
    for midpoint, endpoints in ((3, (0, 1)), (4, (1, 2))):
        design[midpoint][midpoint] = Fraction(1, 2)
        for vertex in endpoints:
            design[midpoint][vertex] = Fraction(1, 4)
    inverse = _exact_solve(design, [[Fraction(i == j) for j in range(5)] for i in range(5)])
    alphas = _simplex_indices(2, 2)
    local = [[_bernstein_moment(a, b, frozenset(range(2)), 2) for b in alphas] for a in alphas]
    gram = [[Fraction(0) for _ in range(5)] for _ in range(5)]
    for columns, mass in (((0, 3, 1), Fraction(1, 4)), ((1, 4, 2), Fraction(3, 4))):
        for i, j in product(range(3), repeat=2):
            gram[columns[i]][columns[j]] += mass * local[i][j]
    weights = [
        sum((inverse[i][k] * gram[i][j] * inverse[j][k] for i, j in product(range(5), repeat=2)), Fraction(0))
        for k in range(5)
    ]
    assert weights == [Fraction(1, 30), Fraction(2, 15), Fraction(1, 10), Fraction(2, 15), Fraction(2, 5)]
    counts = (1, 2, 1, 1, 2)
    assert sum(weight / count for weight, count in zip(weights, counts, strict=True)) == Fraction(8, 15)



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


def _lattice_node_energies(alphas: list[tuple[int, ...]]) -> list[Fraction]:
    degree = sum(alphas[0])
    design = _lattice_matrix(alphas, degree)
    n = len(design)
    identity = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    inverse = _exact_solve(design, identity)
    face = frozenset(range(len(alphas[0])))
    gram = [[_bernstein_moment(a, b, face, degree) for b in alphas] for a in alphas]
    energies = []
    for column in zip(*inverse, strict=True):
        weighted = [sum((a * b for a, b in zip(row, column, strict=True)), Fraction(0)) for row in gram]
        energies.append(sum((a * b for a, b in zip(weighted, column, strict=True)), Fraction(0)))
    return energies


def test_repeated_cubic_lattice_risk_by_exact_global_interpolation() -> None:
    alphas = _simplex_indices(5, 3)
    triangles = [i for i, alpha in enumerate(alphas) if alpha.count(1) == 3]
    counts = [1] * len(alphas)
    for i in triangles:
        counts[i] = 4
    counts[triangles[-1]] -= 1
    energies = _lattice_node_energies(alphas)
    risk = sum(value / count for value, count in zip(energies, counts, strict=True))
    assert sum(counts) == 64
    assert risk == Fraction(2557, 8400)


@pytest.mark.parametrize("vertices", [1, 2, 3, 5, 6])
def test_cubic_cardinal_weights_against_exact_interpolation(vertices: int) -> None:
    alphas = _simplex_indices(vertices, 3)
    energies = _lattice_node_energies(alphas)
    denominator = math.prod(range(vertices, vertices + 6))
    numerators = [
        2 * vertices**4 - 26 * vertices**3 + 196 * vertices**2 - 772 * vertices + 1320,
        81 * (vertices**2 - 9 * vertices + 38),
        5832,
    ]
    groups = [sum(a > 0 for a in alpha) - 1 for alpha in alphas]
    assert energies == [Fraction(numerators[i], denominator) for i in groups]
    if vertices == 5:
        counts = [1] * len(alphas)
        for _ in range(64 - len(alphas)):
            i = max(range(len(alphas)), key=lambda j: energies[j] / (counts[j] * (counts[j] + 1)))
            counts[i] += 1
        assert [counts[i] for i, group in enumerate(groups) if group == 2] == [3] * 10
        assert sorted(counts[i] for i, group in enumerate(groups) if group == 1) == [1] * 11 + [2] * 9
        assert sum(value / count for value, count in zip(energies, counts, strict=True)) == Fraction(4871, 16800)


def _integer_cardinal_weight(alpha: tuple[int, ...]) -> int:
    """Evaluate the common-scale weight without a rational interpolation solve."""
    degree, vertices = sum(alpha), len(alpha)

    def multiply(left: list[int], right: list[int]) -> list[int]:
        result = [0] * (len(left) + len(right) - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i + j] += a * b
        return result

    combined = [1]
    for a in alpha:
        power = [1]
        for k in range(a):
            power = multiply(power, [k * k, -2 * degree * k, degree * degree])
        combined = multiply(combined, [b * math.factorial(j) for j, b in enumerate(power)])
    multinomial = math.factorial(degree) // math.prod(math.factorial(a) for a in alpha)
    return multinomial**2 * sum(
        coefficient * math.prod(range(vertices + j, vertices + 2 * degree))
        for j, coefficient in enumerate(combined)
    )


@pytest.mark.parametrize("vertices, degree", [(1, 3), (2, 1), (2, 5), (3, 4), (5, 3)])
def test_integer_cardinal_weights_against_exact_interpolation(vertices: int, degree: int) -> None:
    alphas = _simplex_indices(vertices, degree)
    scale = math.factorial(degree) ** 2 * math.prod(range(vertices, vertices + 2 * degree))
    weights = [_integer_cardinal_weight(alpha) for alpha in alphas]
    assert [Fraction(weight, scale) for weight in weights] == _lattice_node_energies(alphas)
    assert all(weight > 0 for weight in weights)


def test_tenfold_product_has_the_stated_optimal_risk() -> None:
    factor_weights = [_integer_cardinal_weight(alpha) for alpha in _simplex_indices(2, 1)]
    assert factor_weights == [2, 2]
    weight = Fraction(factor_weights[0] ** 10, 6**10)
    assert weight * (2**10 - 7 + Fraction(7, 2)) == Fraction(2041, 118098)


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

    # Apply the rank-one factor (1, 2, 3) independently to each observation.
    in_plane = [x + 2 * y for x, y in zip(evaluated[::2], evaluated[1::2], strict=True)]
    assert sum(value**2 for value in in_plane) == Fraction(113, 18)

    # In the exterior direction, solve the ordinary scalar problem for the
    # middle control after subtracting its two fitted endpoints.
    left = [Fraction(9, 16), Fraction(1, 16)]
    right = list(reversed(left))
    middle = [1 - a - b for a, b in zip(left, right, strict=True)]
    scalar_response = [w / (2 * sum(x**2 for x in middle)) for w in middle]
    exterior = [
        Fraction(1, 4) - sum(a * b for a, b in zip(boundary, scalar_response, strict=True))
        for boundary in (left, right)
    ] + scalar_response
    assert sum(value**2 for value in exterior) == Fraction(17, 18)
    assert sum(x**2 + (3 * y)**2 for x, y in zip(in_plane, exterior, strict=True)) == Fraction(133, 9)

    def shared_risk(groups: tuple[tuple[int, ...], ...]) -> Fraction:
        total = Fraction(0)
        for group in groups:
            in_response = sum(in_plane[i] for i in group)
            out_response = 3 * sum(exterior[i] for i in group)
            total += in_response * in_response + out_response * out_response
        return total

    assert shared_risk(((0, 2), (1,), (3,))) == Fraction(116, 9)
    assert shared_risk(((0, 1, 2, 3),)) == 13


@pytest.mark.parametrize(
    ("vertices", "expected"),
    [
        ((2,), Fraction(2, 15)),
        ((3,), Fraction(1, 70)),
        ((4,), Fraction(8, 5775)),
        ((2, 3), Fraction(1, 525)),
    ],
)
def test_one_proper_control_energy_by_bernstein_moment(vertices: tuple[int, ...], expected: Fraction) -> None:
    direct = Fraction(1)
    formula = Fraction(1)
    for k in vertices:
        alpha = (1,) * k
        direct *= _bernstein_moment(alpha, alpha, frozenset(range(k)), k)
        formula *= Fraction(math.factorial(k) ** 2 * math.factorial(k - 1) * 2**k, math.factorial(3 * k - 1))
    assert direct == formula == expected
