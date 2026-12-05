"""Check the Bézier chord allowance and its subdivision scaling exactly."""

from __future__ import annotations

from fractions import Fraction
from math import sqrt

Point = tuple[Fraction, Fraction]


def _lerp(first: Point, second: Point, fraction: Fraction) -> Point:
    return (
        (1 - fraction) * first[0] + fraction * second[0],
        (1 - fraction) * first[1] + fraction * second[1],
    )


def _split(controls: tuple[Point, ...]) -> tuple[tuple[Point, ...], tuple[Point, ...]]:
    left, right = [controls[0]], [controls[-1]]
    while len(controls) > 1:
        controls = tuple(_lerp(first, second, Fraction(1, 2)) for first, second in zip(controls[:-1], controls[1:], strict=True))
        left.append(controls[0])
        right.append(controls[-1])
    return tuple(left), tuple(reversed(right))


def _deviation_squared(controls: tuple[Point, ...]) -> Fraction:
    degree = len(controls) - 1
    distances = []
    for i, control in enumerate(controls):
        chord = _lerp(controls[0], controls[-1], Fraction(i, degree))
        distances.append(sum(((x - y) ** 2 for x, y in zip(control, chord, strict=True)), Fraction(0)))
    return max(distances)


def main() -> None:
    print("degree level pieces max_control_deviation analytic_bound")
    for raw in (((0, 0), (1, 2), (2, 0)), ((0, 0), (1, 3), (2, -1), (3, 2)),
                ((0, 0), (1, 4), (2, -3), (3, 2), (4, 0), (5, 1))):
        parent = tuple((Fraction(x), Fraction(y)) for x, y in raw)
        degree = len(parent) - 1
        second_difference_squared = max(
            sum(((x - 2 * y + z) ** 2 for x, y, z in zip(first, middle, last, strict=True)), Fraction(0))
            for first, middle, last in zip(parent[:-2], parent[1:-1], parent[2:], strict=True)
        )
        quadratic_factor = max(i * (degree - i) for i in range(degree + 1))
        pieces: tuple[tuple[Point, ...], ...] = (parent,)
        for level in range(4):
            length = Fraction(1, 2**level)
            bound_squared = (length**2 * quadratic_factor / 2) ** 2 * second_difference_squared
            actual_squared = max(_deviation_squared(piece) for piece in pieces)
            assert actual_squared <= bound_squared
            print(degree, level, len(pieces), f"{sqrt(actual_squared):.6f}", f"{sqrt(bound_squared):.6f}")
            pieces = tuple(child for piece in pieces for child in _split(piece))


if __name__ == "__main__":
    main()
