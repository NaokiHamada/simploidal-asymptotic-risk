"""Certify near-optimal fifth-degree triangle designs with rational arithmetic."""

from fractions import Fraction
from math import comb, factorial, lcm, prod

from .rational_lattice import _inverse

_POWERS = ((3, 1, 1), (1, 3, 1), (1, 1, 3), (2, 2, 1), (1, 2, 2), (2, 1, 2))
_DEGREE = 10
_CAP = Fraction(3757, 1000)

_Point = tuple[Fraction, Fraction, Fraction]
_Site = tuple[_Point, Fraction]
_Grid = list[list[int]]


def _design(coordinates: tuple[int, int], masses: tuple[Fraction, Fraction]) -> tuple[_Site, ...]:
    sites: list[_Site] = []
    if remainder := 1 - masses[0] - masses[1]:
        sites.append(((Fraction(1, 3),) * 3, remainder))
    for numerator, mass in zip(coordinates, masses, strict=True):
        coordinate = Fraction(numerator, 100000)
        other = 1 - 2 * coordinate
        assert coordinate != other
        points = ((other, coordinate, coordinate), (coordinate, other, coordinate), (coordinate, coordinate, other))
        sites.extend((point, mass / 3) for point in points)
    assert all(weight > 0 and min(point) > 0 for point, weight in sites)
    return tuple(sites)


def _moments(
    design: tuple[_Site, ...],
) -> tuple[Fraction, list[list[Fraction]]]:
    rows = [
        ([prod(x**power for x, power in zip(point, powers, strict=True)) for powers in _POWERS], weight)
        for point, weight in design
    ]
    size = len(_POWERS)
    gram = [
        [
            Fraction(2 * prod(factorial(a + b) for a, b in zip(left, right, strict=True)), factorial(12))
            for right in _POWERS
        ]
        for left in _POWERS
    ]
    information = [
        [sum((weight * row[i] * row[j] for row, weight in rows), Fraction()) for j in range(size)]
        for i in range(size)
    ]
    inverse = _inverse(information)
    left = [
        [sum((inverse[i][k] * gram[k][j] for k in range(size)), Fraction()) for j in range(size)]
        for i in range(size)
    ]
    risk = sum((left[i][i] for i in range(size)), Fraction())
    sensitivity = [
        [sum((left[i][k] * inverse[k][j] for k in range(size)), Fraction()) for j in range(size)]
        for i in range(size)
    ]
    return risk, sensitivity


def _control_net(matrix: list[list[Fraction]]) -> tuple[_Grid, int]:
    """Map each barycentric monomial to its tensor Bernstein coefficients."""
    control = [[Fraction() for _ in range(_DEGREE + 1)] for _ in range(_DEGREE + 1)]
    binomial = [comb(_DEGREE, i) for i in range(_DEGREE + 1)]
    for powers, row in zip(_POWERS, matrix, strict=True):
        for other, coefficient in zip(_POWERS, row, strict=True):
            a, b, c = (x + y for x, y in zip(powers, other, strict=True))
            assert a + b + c == _DEGREE
            for k in range(a + 1):
                control[a][b + k] += coefficient * Fraction(comb(a, k), binomial[a] * binomial[b + k])
    scale = lcm(*(value.denominator for row in control for value in row))
    return [[int(scale * value) for value in row] for row in control], scale


def _split_line(line: list[int]) -> tuple[list[int], list[int]]:
    # Store each midpoint sum without dividing by two. At level k the
    # accumulated denominator is 2**k. The output uses 2**degree throughout.
    left, right = [], []
    for shift in range(len(line) - 1, -1, -1):
        left.append(line[0] << shift)
        right.append(line[-1] << shift)
        line = [a + b for a, b in zip(line[:-1], line[1:], strict=True)]
    return left, right[::-1]


def _transpose(grid: _Grid) -> _Grid:
    return [list(column) for column in zip(*grid, strict=True)]


def _certify_cap(control: _Grid, scale: int, cap: Fraction) -> int:
    # Transposition swaps the active axis after each bisection.
    pending = [(control, scale * cap.numerator, 0)]
    boxes = 0
    while pending:
        grid, bound, depth = pending.pop()
        if max(max(line) for line in grid) * cap.denominator <= bound:
            boxes += 1
            continue
        if depth == 30:
            raise ValueError("sensitivity cap could not be certified")
        halves = [_split_line(line) for line in grid]
        for side in (0, 1):
            child = _transpose([parts[side] for parts in halves])
            pending.append((child, bound << _DEGREE, depth + 1))
    return boxes


def main() -> None:
    reference = _design((15253, 42655), (Fraction(45781, 100000), Fraction(46370, 100000)))
    weighted_risk, sensitivity = _moments(reference)
    control, scale = _control_net(sensitivity)
    certified_boxes = _certify_cap(control, scale, _CAP)
    lower = weighted_risk**2 / _CAP
    print(f"certified boxes: {certified_boxes}")
    print(f"sensitivity upper bound: {float(_CAP):.9f}")
    print(f"universal coefficient lower bound: {float(lower):.9f}")
    print(f"weighted design coefficient: {float(weighted_risk):.9f}")

    for count, coordinates, orbit_count, maximum_gap in (
        (6, (14907, 41697), 3, Fraction(11, 1000)),
        (7, (15563, 43377), 3, Fraction(9, 1000)),
        (20, (15363, 42921), 9, Fraction(1, 1000)),
    ):
        mass = Fraction(orbit_count, count)
        design = _design(coordinates, (mass, mass))
        assert all((count * weight).denominator == 1 for _, weight in design)
        risk, _ = _moments(design)
        gap = risk / lower - 1
        assert gap < maximum_gap
        print(f"{count:2d} readings: coefficient {float(risk):.9f}, relative gap bound {float(gap):.6%}")


if __name__ == "__main__":
    main()
