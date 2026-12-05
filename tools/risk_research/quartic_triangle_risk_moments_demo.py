"""Replay exact exponents and three quartic-triangle Gram degeneracies."""

from fractions import Fraction
from math import prod

Point = tuple[Fraction, Fraction]


def _projected_energy(points: list[Point], normal: tuple[Fraction, Fraction, Fraction]) -> Fraction:
    squared = Fraction()
    for x, y in points:
        z = 1 - x - y
        assert min(x, y, z) > 0
        projection = normal[0] * x + normal[1] * y + normal[2] * z
        squared += (x * y * z * projection) ** 2
    return squared / sum(entry**2 for entry in normal)


def _energies(h: Fraction) -> tuple[Fraction, Fraction, Fraction]:
    interior = [(Fraction(1, 4), Fraction(height, 8)) for height in (1, 3)]
    interior.append((Fraction(1, 4) + h, Fraction(1, 4)))
    low_line = _projected_energy(interior, (Fraction(3, 4), Fraction(-1, 4), Fraction(-1, 4)))

    vertex = [(Fraction(height, 8) - h, Fraction(height, 4)) for height in (1, 2)]
    vertex.extend([(h, h / 2), (h / 2, h)])
    low_vertex = _projected_energy(vertex, (1 + h, h - Fraction(1, 2), h))

    edge = [(h / width, Fraction(height, 8)) for width, height in ((1, 1), (2, 2), (4, 3), (3, 4))]
    low_edge = _projected_energy(edge, (Fraction(1), Fraction(0), Fraction(0)))
    return low_line, low_vertex, low_edge


def _tail_power(rows: int, shape: Fraction) -> Fraction:
    q = rows - 2
    return min(Fraction(q, 2), (2 * shape * q + 1) / 6, rows * shape / 4)


def _check_shape_transition() -> None:
    print("shape seven_row_threshold")
    for shape in (Fraction(1), Fraction(8, 7), Fraction(7, 6), Fraction(5, 4), Fraction(3, 2), Fraction(2)):
        threshold = _tail_power(7, shape)
        assert (threshold > 2) == (shape > Fraction(8, 7))
        print(shape, threshold)
        for rows in range(3, 13):
            q = rows - 2
            upper = q * min(Fraction(1), (2 * shape + Fraction(1, q)) / 3, shape / 2 + shape / q) / 2
            assert upper == _tail_power(rows, shape)


def _check_interior_planes() -> None:
    for dimension in range(1, 6):
        center = Fraction(1, dimension + 1)
        normal = [1 - center] + [-center] * dimension
        centroid = [center] * (dimension + 1)
        offset = center / 4
        anchors = [centroid]
        for index in range(1, dimension):
            point = centroid.copy()
            point[index] += offset
            point[-1] -= offset
            anchors.append(point)
        assert len(anchors) == dimension
        assert all(sum(value * coefficient for value, coefficient in zip(point, normal, strict=True)) == 0 for point in anchors)
        for scale in (offset, offset / 2):
            point = centroid.copy()
            point[0] += scale
            point[1] -= scale
            projection = prod(point) * sum(value * coefficient for value, coefficient in zip(point, normal, strict=True))
            assert projection == scale * prod(point)
        print(f"interior_plane_dimension={dimension} rank_rows={dimension + 1} second_moment_rows={dimension + 5}")


def main() -> None:
    print("rows line_exponent vertex_exponent edge_exponent sharp_threshold")
    for n in range(3, 13):
        q = n - 2
        lower_exponents = (Fraction(q, 2), Fraction(2 * q + 1, 6), Fraction(n, 4))
        upper_exponents = (Fraction(1), (2 + Fraction(1, q)) / 3, Fraction(1, 2) + Fraction(1, q))
        threshold = min(lower_exponents)
        assert threshold == q * min(upper_exponents) / 2
        expected = (Fraction(1, 2), Fraction(5, 6), Fraction(7, 6))
        assert threshold == (expected[n - 3] if n < 6 else Fraction(n, 4))
        print(n, *(str(exponent) for exponent in lower_exponents), threshold)

    for sample_count in (7, 8):
        assert Fraction(sample_count, 4) <= 2 < Fraction(sample_count - 2, 2)
    print("minimum_second_moment_rows uniform=9 dirichlet_2=7")
    _check_shape_transition()
    _check_interior_planes()

    print("h line_energy_over_h2 vertex_energy_over_h6 edge_energy_over_h4")
    for power in range(5, 10):
        h = Fraction(1, 2**power)
        energies = _energies(h)
        scaled = [energy / h**order for energy, order in zip(energies, (2, 6, 4), strict=True)]
        assert all(Fraction(1, 10_000) < value < 8 for value in scaled)
        print(h, *(f"{float(value):.8g}" for value in scaled))


if __name__ == "__main__":
    main()
