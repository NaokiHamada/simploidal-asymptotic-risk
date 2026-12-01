"""Independent exact oracles extracted from PyTorch-BSF tests/sampling.py."""

import math
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb


def _simplex_indices(n_vertices: int, degree: int) -> list[tuple[int, ...]]:
    """The multi-indices of length ``n_vertices`` summing to ``degree``, in reverse lexicographic order."""
    if n_vertices == 1:
        return [(degree,)]
    return [(i,) + rest for i in range(degree, -1, -1) for rest in _simplex_indices(n_vertices - 1, degree - i)]


def _exact_solve(matrix: list[list[Fraction]], rhs: list[list[Fraction]]) -> list[list[Fraction]]:
    """Gauss-Jordan elimination over the rationals (the Gram blocks are positive definite)."""
    n = len(matrix)
    rows = [matrix[i][:] + rhs[i][:] for i in range(n)]
    for col in range(n):
        pivot = next(r for r in range(col, n) if rows[r][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [x / rows[col][col] for x in rows[col]]
        for r in range(n):
            if r != col and rows[r][col]:
                rows[r] = [x - rows[r][col] * y for x, y in zip(rows[r], rows[col], strict=True)]
    return [row[n:] for row in rows]


def _bernstein_moment(a: tuple[int, ...], b: tuple[int, ...], face: frozenset[int], degree: int) -> Fraction:
    """The Gram entry of the Bernstein polynomials ``a`` and ``b`` under the uniform distribution on ``face``."""
    k = len(face) - 1
    multinomials = Fraction(math.factorial(degree) ** 2, math.prod(math.factorial(x) for x in a + b))
    moment = Fraction(math.factorial(k) * math.prod(math.factorial(a[i] + b[i]) for i in face))
    return multinomials * moment / math.factorial(2 * degree + k)


@cache  # Pure; callers only read the returned lists.
def _exact_coefficients(
    n_vertices: int, degree: int
) -> tuple[list[Fraction], list[list[list[Fraction]]], list[list[Fraction]]]:
    """An independent rational evaluation of the risk coefficients, the Gram matrices it solves with, and the errors.

    ``errors[i][k]`` is the error of control ``i`` per unit error of the interior control ``k`` of its face, in the
    order of :func:`_simplex_indices`.
    """
    alpha = _simplex_indices(n_vertices, degree)
    support = [frozenset(i for i, a in enumerate(x) if a) for x in alpha]
    n = len(alpha)
    errors = [[Fraction(0)] * n for _ in range(n)]
    blocks = []
    for size in range(1, min(degree, n_vertices) + 1):
        for vertices in combinations(range(n_vertices), size):
            face = frozenset(vertices)
            interior = [i for i in range(n) if support[i] == face]
            boundary = [i for i in range(n) if support[i] < face]
            g_tt = [[_bernstein_moment(alpha[i], alpha[j], face, degree) for j in interior] for i in interior]
            g_tb = [[_bernstein_moment(alpha[i], alpha[j], face, degree) for j in boundary] for i in interior]
            rhs = [
                [sum((g_tb[r][c] * errors[boundary[c]][k] for c in range(len(boundary))), Fraction(0)) for k in range(n)]
                for r in range(len(interior))
            ]
            for r, row in enumerate(_exact_solve(g_tt, rhs)):
                errors[interior[r]] = [-x for x in row]
                errors[interior[r]][interior[r]] = Fraction(1)
            blocks.append((size, interior, g_tt))
    full = [[_bernstein_moment(a, b, frozenset(range(n_vertices)), degree) for b in alpha] for a in alpha]
    coefficients = [Fraction(0)] * n_vertices
    for size, interior, g_tt in blocks:
        e = [[errors[i][j] for j in interior] for i in range(n)]
        ge = [[sum((full[i][k] * e[k][j] for k in range(n)), Fraction(0)) for j in range(len(interior))] for i in range(n)]
        ete = [
            [sum((e[k][i] * ge[k][j] for k in range(n)), Fraction(0)) for j in range(len(interior))]
            for i in range(len(interior))
        ]
        solved = _exact_solve(g_tt, ete)
        coefficients[size - 1] += comb(n_vertices, size) * sum(solved[i][i] for i in range(len(interior)))
    return coefficients, [full] + [g_tt for _, _, g_tt in blocks], errors


_RISK_POLYNOMIALS = {
    (1, 0): (Fraction(2), (1,)),
    (2, 0): (Fraction(3, 2), (3, -15, 28)),
    (2, 1): (Fraction(120), (1,)),
    (3, 0): (Fraction(1, 2), (9, -114, 835, -2610, 3320)),
    (3, 1): (Fraction(360), (3, -21, 58)),
    (3, 2): (Fraction(20160), (1,)),
    (4, 0): (Fraction(5, 8), (5, -115, 1825, -14765, 71250, -174840, 181152)),
    (4, 1): (Fraction(105, 2), (63, -1050, 9481, -38654, 67512)),
    (4, 2): (Fraction(136080), (3, -27, 94)),
    (4, 3): (Fraction(6652800), (1,)),
    (5, 0): (Fraction(1, 128), (225, -8100, 223650, -3352440, 33885265, -210684820, 810530924, -1692775952, 1526667648)),
    (5, 1): (Fraction(840), (7, -203, 3573, -34441, 201644, -629700, 867312)),
    (5, 2): (Fraction(56700), (45, -930, 9971, -49694, 106152)),
    (5, 3): (Fraction(79833600), (3, -33, 136)),
    (5, 4): (Fraction(3632428800), (1,)),
    (6, 0): (
        Fraction(7, 1536),
        (
            189,
            -9765,
            416010,
            -9917418,
            170241981,
            -1939736421,
            15319824604,
            -79461497164,
            261855225632,
            -485208011456,
            394380100608,
        ),
    ),
    (6, 1): (
        Fraction(63, 40),
        (4725, -207900, 5933250, -99912240, 1132957965, -8261943780, 38361752764, -100723167440, 118578731904),
    ),
    (6, 2): (Fraction(155925), (55, -1925, 38401, -431519, 2952160, -11026484, 18273744)),
    (6, 3): (Fraction(21621600), (117, -2886, 35695, -208734, 519368)),
    (6, 4): (Fraction(68108040000), (3, -39, 184)),
    (6, 5): (Fraction(2964061900800), (1,)),
    (7, 0): (
        Fraction(1, 10368),
        (
            3969,
            -277830,
            16911909,
            -585892314,
            15245701191,
            -274563067842,
            3631411308511,
            -34078439471286,
            227106974533684,
            -1028193132036840,
            3014866953859072,
            -5083595030097792,
            3804385671687168,
        ),
    ),
    (7, 1): (
        Fraction(315, 8),
        (
            189,
            -11655,
            488100,
            -12550518,
            229047537,
            -2894482743,
            25831659094,
            -156730040300,
            621915070424,
            -1437930406240,
            1507450665216,
        ),
    ),
    (7, 2): (
        Fraction(31185, 4),
        (2475, -128700, 4016430, -76100640, 969732275, -8107098420, 43614175604, -135327928048, 189756997248),
    ),
    (7, 3): (Fraction(151351200), (91, -3731, 83699, -1072645, 8358906, -36008544, 68795424)),
    (7, 4): (Fraction(363242880000), (9, -258, 3607, -24086, 67896)),
    (7, 5): (Fraction(80029671321600), (3, -45, 238)),
    (7, 6): (Fraction(3379030566912000), (1,)),
    (8, 0): (
        Fraction(1, 1536),
        (
            243,
            -22113,
            1822905,
            -86413257,
            3170012139,
            -82654759071,
            1640539616043,
            -24125599635171,
            266382561743494,
            -2157428183555988,
            12638903353801912,
            -51381774261439680,
            137262734136374272,
            -214224590422872576,
            149755742713294848,
        ),
    ),
    (8, 1): (
        Fraction(55, 384),
        (
            43659,
            -3580038,
            206363619,
            -7485895494,
            199202107797,
            -3823026542874,
            54535243641473,
            -568795558812642,
            4306623724542524,
            -22811488486847928,
            80426058871064384,
            -168310145729971584,
            161038581507542016,
        ),
    ),
    (8, 2): (
        Fraction(27027, 16),
        (
            19305,
            -1383525,
            61604400,
            -1734571410,
            34500231285,
            -483666978405,
            4831926907690,
            -33375332254980,
            152661774969416,
            -413966621739552,
            513284796940032,
        ),
    ),
    (8, 3): (
        Fraction(4729725, 2),
        (20475, -1228500, 42200550, -891274440, 12638555275, -118800088180, 722231576084, -2559256843376, 4107713331840),
    ),
    (8, 4): (Fraction(1543782240000), (17, -799, 19941, -286433, 2496802, -12115512, 26028000)),
    (8, 5): (Fraction(31678411564800), (171, -5586, 86965, -650590, 2040000)),
    (8, 6): (Fraction(124179373334016000), (3, -51, 298)),
    (8, 7): (Fraction(5129368400572416000), (1,)),
}


def _risk_polynomial_coefficients(degree: int, m: int) -> list[Fraction]:
    """The coefficients of P_{D,m}, from the highest power of M."""
    factor, coefficients = _RISK_POLYNOMIALS[degree, m]
    return [factor * c for c in coefficients]


def _risk_polynomial(degree: int, m: int, n_vertices: int) -> Fraction:
    value = Fraction(0)
    for c in _risk_polynomial_coefficients(degree, m):
        value = value * n_vertices + c
    return value


def _rising(n_vertices: int, k: int) -> int:
    """The rising factorial (M)_k."""
    return math.prod(range(n_vertices, n_vertices + k))


def _tabulated_coefficient(degree: int, m: int, n_vertices: int) -> Fraction:
    return comb(n_vertices, m + 1) ** 2 * _risk_polynomial(degree, m, n_vertices) / _rising(n_vertices, 2 * degree)


def _large_dimension_limit(degree: int, m: int) -> Fraction:
    """The uniform limit in the theory, including vertices and the two highest active skeletons."""
    size = m + 1
    n = degree - size
    return Fraction(
        math.factorial(3 * size - 1) * comb(n + 3 * size - 1, n) ** 2,
        math.factorial(size - 1) * math.factorial(size) ** 2 * 4**n,
    )


def _harmonic(n: int) -> Fraction:
    return sum((Fraction(1, j) for j in range(1, n + 1)), Fraction(0))


def _triangle_edge_risk(degree: int) -> Fraction:
    return 18 * (_harmonic(degree - 1) + _harmonic(2 * degree + 2) - _harmonic(degree + 3)) / (2 * degree + 3)


@cache
def _vertex_kernel_power(s: int, p: int, q: int) -> Fraction:
    """[x^p y^q](F - 1)^s of thm-skeleton-vertex-sum, using only rational arithmetic."""
    if s == 0:
        return Fraction(int(p == q == 0))
    if s > p + q:
        return Fraction(0)
    return sum(
        (
            Fraction(comb(i + j, i), (i + 1) * (j + 1)) * _vertex_kernel_power(s - 1, p - i, q - j)
            for i in range(p + 1)
            for j in range(q + 1)
            if i + j
        ),
        Fraction(0),
    )


def _vertex_kernel(r: int, p: int, q: int) -> Fraction:
    return sum((comb(r, s) * _vertex_kernel_power(s, p, q) for s in range(min(r, p + q) + 1)), Fraction(0))


def _scalar_risk_sum(n_vertices: int, degree: int, size: int) -> Fraction:
    """The scalar angular-mode sum, with no propagation solve or Gram inverse."""
    n = degree - size
    total = Fraction(0)
    for k in range(n + 1):
        multiplicity = comb(k + size - 2, size - 2) if size >= 2 else int(k == 0)
        radial = [(-1) ** h * comb(n - k, h) * comb(n + k + 3 * size - 1, h) for h in range(n - k + 1)]
        total += multiplicity * sum(
            (
                radial[h]
                * radial[ell]
                * math.factorial(2 * degree + size - h - ell - 1)
                * math.factorial(h)
                * math.factorial(ell)
                * _vertex_kernel(n_vertices - size, h, ell)
                for h in range(n - k + 1)
                for ell in range(n - k + 1)
            ),
            Fraction(0),
        )
    return comb(n_vertices, size) ** 2 * total / (math.factorial(size - 1) * _rising(n_vertices, 2 * degree))


def _triangle_vertex_risk(degree: int) -> Fraction:
    d = degree
    bracket = (
        4 * _harmonic(d)
        - 2 * _harmonic(2 * d + 1)
        + Fraction(1, d)
        + Fraction(1, d + 1)
        + Fraction(1, d + 2)
        - Fraction(1, d * (2 * d + 1) * comb(2 * d, d))
    )
    return Fraction(18, d * (d + 1) * (d + 2) * (d + 3)) * bracket
