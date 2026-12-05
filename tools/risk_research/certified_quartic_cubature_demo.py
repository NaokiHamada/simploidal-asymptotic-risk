"""Verify an algebraic certificate for the optimal quartic transfer cubature."""

from importlib import import_module
from typing import Any

Interval = tuple[Any, Any]


def _multiply(left: Interval, right: Interval) -> Interval:
    products = tuple(x * y for x in left for y in right)
    return min(products), max(products)


def _horner(coefficients: list[Interval], box: Interval) -> Interval:
    value = (0, 0)
    for lower, upper in coefficients:
        left, right = _multiply(value, box)
        value = left + lower, right + upper
    return value


def _sign(box: Interval) -> int:
    if box[0] > 0:
        return 1
    assert box[1] < 0
    return -1


def _bounds(sympy: Any, expression: Any, parameter: Any, box: Interval) -> Interval:
    numerator, denominator = sympy.cancel(expression).as_numer_denom()

    def polynomial(part: Any) -> Interval:
        coefficients = [(entry, entry) for entry in sympy.Poly(part, parameter).all_coeffs()]
        return _horner(coefficients, box)

    bottom = polynomial(denominator)
    _sign(bottom)
    return _multiply(polynomial(numerator), (1 / bottom[1], 1 / bottom[0]))


def _polynomial_bounds(sympy: Any, polynomial: Any, box: Interval, parameter: Any, parameter_box: Interval) -> Interval:
    coefficients = [_bounds(sympy, entry, parameter, parameter_box) for entry in polynomial.all_coeffs()]
    return _horner(coefficients, box)


def _orbit_functions(sympy: Any, parameter: Any) -> tuple[tuple[Any, ...], tuple[Any, ...], tuple[Any, ...]]:
    rational, cancel = sympy.Rational, sympy.cancel
    u0, v0 = rational(1, 3), rational(1, 27)
    u1, v1 = (1 - parameter**2) / 3, (1 - 3 * parameter**2 + 2 * parameter**3) / 27
    line_slope = cancel((v1 - v0) / (u1 - u0))
    line_offset = cancel(v0 - line_slope * u0)
    mean_u, mean_v, mean_uu, mean_uv = rational(2, 7), rational(1, 42), rational(1, 12), rational(1, 140)
    residual = cancel(mean_v - line_offset - line_slope * mean_u)
    u2 = cancel((mean_uv - line_offset * mean_u - line_slope * mean_uu) / residual)

    def weight(x: Any, y: Any, z: Any) -> Any:
        return cancel((mean_uu - (y + z) * mean_u + y * z) / ((x - y) * (x - z)))

    masses = weight(u0, u1, u2), weight(u1, u0, u2), weight(u2, u0, u1)
    v2 = cancel(line_offset + line_slope * u2 + residual / masses[2])
    return (u0, u1, u2), (v0, v1, v2), masses


def _dual_functions(sympy: Any, values_u: tuple[Any, ...], values_v: tuple[Any, ...], u: Any) -> tuple[Any, Any]:
    cancel = sympy.cancel
    u0, u1, u2 = values_u
    v0, v1, v2 = values_v
    a0, b0 = cancel(2 / v2), cancel(1 / v2**2)
    x0, x1 = cancel(u0 - u2), cancel(u1 - u2)
    y0, y1 = cancel(v2 - v0), cancel(v2 - v1)
    target0, target1 = cancel(1 / v0 - a0 + b0 * v0), cancel(1 / v1 - a0 + b0 * v1)
    determinant = cancel(x0**2 * x1 * y1 - x1**2 * x0 * y0)
    quadratic_a = cancel((target0 * x1 * y1 - target1 * x0 * y0) / determinant)
    slope_b = cancel((x0**2 * target1 - x1**2 * target0) / determinant)
    return a0 + slope_b * v2 * (u - u2) + quadratic_a * (u - u2)**2, b0 + slope_b * (u - u2)


def main() -> None:
    sympy = import_module("sympy")
    rational, cancel = sympy.Rational, sympy.cancel
    t, r, u, v, z = sympy.symbols("t r u v z")
    values_u, values_v, masses = _orbit_functions(sympy, t)
    cost = cancel(sum(weight / product for weight, product in zip(masses, values_v, strict=True)) / 20)
    derivative = sympy.Poly(cancel(cost.diff(t)).as_numer_denom()[0], t)
    intervals = derivative.intervals(inf=rational(-353, 1000), sup=rational(-352, 1000), eps=rational(1, 10**27))
    assert len(intervals) == 1 and intervals[0][1] == 1
    parameter_box = intervals[0][0]

    target = (1, rational(2, 7), rational(1, 42), rational(1, 12), rational(1, 140))
    powers = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1))
    for (i, j), expected in zip(powers, target, strict=True):
        actual = sum(weight * x**i * y**j for weight, x, y in zip(masses, values_u, values_v, strict=True))
        assert cancel(actual - expected) == 0
    assert all(_sign(_bounds(sympy, mass, t, parameter_box)) == 1 for mass in masses)
    cubic = z**3 - z**2 + values_u[-1] * z - values_v[-1]
    for left, right in ((1260963, 1260964), (1688495, 1688496), (7050541, 7050542)):
        signs = [_sign(_bounds(sympy, cubic.subs(z, rational(endpoint, 10**7)), t, parameter_box)) for endpoint in (left, right)]
        assert signs[0] * signs[1] == -1

    a, b = _dual_functions(sympy, values_u, values_v, u)
    objective = v * (a - b * v)
    for x, y in zip(values_u, values_v, strict=True):
        assert cancel(objective.subs({u: x, v: y}) - 1) == 0
    radial_expression = cancel(objective.subs({u: (1 - r**2) / 3, v: (1 - 3 * r**2 + 2 * r**3) / 27}))
    radial = sympy.Poly(radial_expression, r)
    quotient = sympy.Poly(cancel(radial_expression.diff(r) / (r * (r - 1))), r)
    assert quotient.degree() == 5
    assert _sign(_bounds(sympy, quotient.LC(), t, parameter_box))

    radial_boxes = [
        (rational(left, 10**12), rational(right, 10**12))
        for left, right in (
            (-352238965049, -352238965047),
            (-206202636247, -206202636245),
            (300446037484, 300446037487),
            (565364965108, 565364965112),
            (1188740707039, 1188740707043),
        )
    ]
    quotient_coefficients = [_bounds(sympy, coefficient, t, parameter_box) for coefficient in quotient.all_coeffs()]
    for left, right in radial_boxes:
        signs = [_sign(_horner(quotient_coefficients, (endpoint, endpoint))) for endpoint in (left, right)]
        assert signs[0] * signs[1] == -1
    assert radial_boxes[0][0] < parameter_box[0] <= parameter_box[1] < radial_boxes[0][1]
    radial_at_parameter = cancel(quotient.eval(t))
    numerator, denominator = radial_at_parameter.as_numer_denom()
    assert sympy.Poly(numerator, t).rem(derivative).is_zero
    assert _sign(_bounds(sympy, denominator, t, parameter_box))
    radial_coefficients = [_bounds(sympy, coefficient, t, parameter_box) for coefficient in radial.all_coeffs()]
    for box in radial_boxes[1:4]:
        assert _horner(radial_coefficients, box)[1] < 1
    assert cancel(radial.eval(0) - 1) == cancel(radial.eval(1)) == cancel(radial.eval(-rational(1, 2))) == 0

    assert _sign(_bounds(sympy, b.diff(u), t, parameter_box))
    stationary_v = a.diff(u) / b.diff(u)
    stationary = sympy.Poly(a - 2 * b * stationary_v, u)
    assert stationary.degree() == 2
    assert cancel(stationary.eval(values_u[-1])) == 0
    lead = _bounds(sympy, stationary.LC(), t, parameter_box)
    _sign(lead)
    linear = _bounds(sympy, -stationary.nth(1), t, parameter_box)
    root_sum = _multiply(linear, (1 / lead[1], 1 / lead[0]))
    known_u = _bounds(sympy, values_u[-1], t, parameter_box)
    other_box = root_sum[0] - known_u[1], root_sum[1] - known_u[0]
    assert cancel(stationary_v.subs(u, values_u[-1]) - values_v[-1]) == 0
    other_v = _polynomial_bounds(sympy, sympy.Poly(stationary_v, u), other_box, t, parameter_box)
    other_a = _polynomial_bounds(sympy, sympy.Poly(a, u), other_box, t, parameter_box)
    other_bv = _multiply(_polynomial_bounds(sympy, sympy.Poly(b, u), other_box, t, parameter_box), other_v)
    other_value = _multiply(other_v, (other_a[0] - other_bv[1], other_a[1] - other_bv[0]))
    assert other_value[1] < 1

    lower, upper = _bounds(sympy, cost, t, parameter_box)
    print(f"optimal_radius_bounded_by=[{parameter_box[0].evalf(22)}, {parameter_box[1].evalf(22)}]")
    print(f"optimal_coefficient_bounded_by=[{lower.evalf(22)}, {upper.evalf(22)}]")
    print("certified global optimum with ten sites")


if __name__ == "__main__":
    main()
