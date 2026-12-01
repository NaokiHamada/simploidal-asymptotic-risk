"""Replay certified numerical constants for the proportional crossover."""

from dataclasses import dataclass
from fractions import Fraction

from .proportional_crossover import Interval, ONE, ZERO, _log_bounds, _sum_xlogx, _xlogx

TIGHT_LO = Fraction("12.00774584172715815")
TIGHT_HI = Fraction("12.00774584172715816")
Point = tuple[Fraction, Fraction, Fraction, Fraction]
AffineTerm = tuple[int, Fraction, tuple[int, int, int]]
POINT_LO: Point = (
    Fraction(".802108292655343811600332542163379"),
    Fraction(".001212029689640779276226061801540"),
    Fraction(".000020710014023714610582168211660"),
    Fraction(".035914851619023068489936875522596"),
)
POINT_HI: Point = (
    Fraction(".802108292655343811601327546420121"),
    Fraction(".001212029689640779274029966248624"),
    Fraction(".000020710014023714610544918180988"),
    Fraction(".035914851619023068457400862474897"),
)


SADDLE_BOX: tuple[Interval, Interval, Interval] = (
    (Fraction(3, 4), Fraction(7, 8)),
    (ZERO, Fraction(1, 50)),
    (ZERO, Fraction(1, 400)),
)
SADDLE_DEVIATIONS = (Fraction("2e-9"), Fraction("1e-9"), Fraction("1e-10"))
RADIUS_BOUNDS = Fraction(".035914850"), Fraction(".035914854")


def _saddle_box() -> tuple[Interval, Interval, Interval]:
    u, k, m, _ = POINT_LO
    du, dk, dm = SADDLE_DEVIATIONS
    return (u - du, u + du), (k - dk, k + dk), (m - dm, m + dm)


def _kernel_terms() -> tuple[Fraction, ...]:
    return (ONE,) + tuple(
        Fraction(2, n * (n + 1) if n % 2 else (n + 1) * (n + 2))
        for n in range(1, 21)
    )


def _kernel_bounds(radius: Fraction) -> tuple[Interval, Interval]:
    coeffs = _kernel_terms()
    value = sum((weight * radius**n for n, weight in enumerate(coeffs)), ZERO)
    slope = sum(
        (n * weight * radius ** (n - 1) for n, weight in enumerate(coeffs) if n),
        ZERO,
    )
    first = len(coeffs)
    power = radius**first
    gap = 1 - radius
    return (value, value + power / gap), (
        slope,
        slope + first * radius ** (first - 1) / gap + power / gap**2,
    )


def _entropy_terms(ratio: Fraction, point: Point) -> tuple[AffineTerm, ...]:
    u, k, m, _ = point
    l, j = 1 - u - k, 1 - u - k - m
    return (
        (4, ratio, (0, 0, 0)),
        (-4, u, (1, 0, 0)),
        (-2, ratio - u, (-1, 0, 0)),
        (-1, ratio + 2, (0, 0, 0)),
        (-1, ratio + 1, (0, 0, 0)),
        (1, u + k, (1, 1, 0)),
        (-1, k, (0, 1, 0)),
        (2, l, (-1, -1, 0)),
        (2, 1 + 2 * u + k, (2, 1, 0)),
        (-2, j, (-1, -1, -1)),
        (-1, m, (0, 0, 1)),
        (-1, 3 * u + 2 * k + m, (3, 2, 1)),
    )


def _point_lower(ratio: Fraction, point: Point) -> Fraction:
    u, k, m, radius = point
    codimension, j = ratio - u, 1 - u - k - m
    polynomial = _kernel_bounds(radius)[0][0]
    coeffs = _kernel_terms()
    masses = [codimension * weight * radius**n / polynomial for n, weight in enumerate(coeffs)]
    masses[1] = 2 * j - sum((n * mass for n, mass in enumerate(masses) if n >= 2), ZERO)
    masses[0] = codimension - sum(masses[1:], ZERO)
    if min(masses) <= 0:
        raise ArithmeticError("nonpositive mass in the radial lower witness")
    terms = _entropy_terms(ratio, point)
    lower = _sum_xlogx((multiplier, value) for multiplier, value, _ in terms)[0]
    lower += _xlogx(codimension)[0]
    lower -= sum((_xlogx(mass)[1] for mass in masses), ZERO)
    return lower + sum(
        (mass * _log_bounds(weight)[0] for mass, weight in zip(masses, coeffs, strict=True)),
        ZERO,
    )


def _tangent_upper(ratio: Fraction, point: Point) -> Fraction:
    u, k, m, radius = point
    j, codimension = 1 - u - k - m, ratio - u
    psi_log_lo, psi_log_hi = _log_bounds(_kernel_bounds(radius)[0][1])
    radius_log_lo, radius_log_hi = _log_bounds(radius)
    terms = _entropy_terms(ratio, point)
    upper = _sum_xlogx((multiplier, value) for multiplier, value, _ in terms)[1]
    upper += codimension * psi_log_hi - 2 * j * radius_log_lo
    for index, (box_lo, box_hi) in enumerate(SADDLE_BOX):
        derivative_lo, derivative_hi = 2 * radius_log_lo, 2 * radius_log_hi
        if index == 0:
            derivative_lo -= psi_log_hi
            derivative_hi -= psi_log_lo
        for multiplier, value, gradient in terms:
            component = multiplier * gradient[index]
            if not component:
                continue
            lo, hi = _log_bounds(value)
            if component < 0:
                lo, hi = hi, lo
            derivative_lo += component * (1 + lo)
            derivative_hi += component * (1 + hi)
        upper += max(
            derivative * (endpoint - point[index])
            for derivative in (derivative_lo, derivative_hi)
            for endpoint in (box_lo, box_hi)
        )
    return upper


def _radius_tilt(radius: Fraction) -> Interval:
    (value_lo, value_hi), (slope_lo, slope_hi) = _kernel_bounds(radius)
    return radius * slope_lo / (2 * value_hi), radius * slope_hi / (2 * value_lo)


def _shift_bounds() -> Interval:
    u, k, m, _ = POINT_LO
    (u_lo, u_hi), _, _ = _saddle_box()
    j = 1 - u - k - m
    j_radius = sum(SADDLE_DEVIATIONS, ZERO)
    expected_lo = (j - j_radius) / (TIGHT_HI - u_lo)
    expected_hi = (j + j_radius) / (TIGHT_LO - u_hi)
    radius_lo, radius_hi = RADIUS_BOUNDS
    if not _radius_tilt(radius_lo)[1] < expected_lo <= expected_hi < _radius_tilt(radius_hi)[0]:
        raise ArithmeticError("the saddle radius was not enclosed")

    ratio_lo = TIGHT_LO**4 / ((TIGHT_HI - u_lo)**2 * (TIGHT_HI + 2) * (TIGHT_HI + 1))
    ratio_hi = TIGHT_HI**4 / ((TIGHT_LO - u_hi)**2 * (TIGHT_LO + 2) * (TIGHT_LO + 1))
    slope_lo = _log_bounds(ratio_lo)[0] + _log_bounds(_kernel_bounds(radius_lo)[0][0])[0]
    slope_hi = _log_bounds(ratio_hi)[1] + _log_bounds(_kernel_bounds(radius_hi)[0][1])[1]
    if slope_hi >= 0:
        raise ArithmeticError("the crossover slope was not certified negative")
    return 1 / (2 * slope_hi), 1 / (2 * slope_lo)


def _verify_rate_and_log_shift() -> Interval:
    if _point_lower(TIGHT_LO, POINT_LO) <= Fraction("3e-19"):
        raise ArithmeticError("the lower endpoint did not certify a positive rate")
    if _tangent_upper(TIGHT_HI, POINT_HI) >= Fraction("-2e-19"):
        raise ArithmeticError("the upper endpoint did not certify a negative rate")
    gap = _tangent_upper(TIGHT_LO, POINT_LO) - _point_lower(TIGHT_HI, POINT_LO)
    half_curvatures = Fraction(1, 5), Fraction(3, 2), Fraction(68)
    if not ZERO <= gap < Fraction("6.5e-19") or any(
        gap >= curvature * deviation**2
        for curvature, deviation in zip(half_curvatures, SADDLE_DEVIATIONS, strict=True)
    ):
        raise ArithmeticError("the maximizer location was not certified tightly enough")
    shift_lo, shift_hi = _shift_bounds()
    if not Fraction("-8.294386") < shift_lo <= shift_hi < Fraction("-8.294385"):
        raise ArithmeticError("the logarithmic shift was not tightly enclosed")
    return shift_lo, shift_hi


@dataclass(frozen=True, slots=True)
class _Bounds:
    lower: Fraction
    upper: Fraction

    @staticmethod
    def enclose(lo: Fraction, hi: Fraction) -> "_Bounds":
        # Round away from the interval interior while bounding denominator size.
        scale = 10**50
        return _Bounds(Fraction((lo * scale) // 1, scale), Fraction(-((-hi * scale) // 1), scale))

    def __add__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        b = _as_bounds(other)
        return _Bounds.enclose(self.lower + b.lower, self.upper + b.upper)

    __radd__ = __add__

    def __neg__(self) -> "_Bounds":
        return _Bounds(-self.upper, -self.lower)

    def __sub__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        return self + (-_as_bounds(other))

    def __rsub__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        return _as_bounds(other) + (-self)

    def __mul__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        b = _as_bounds(other)
        products = [x * y for x in (self.lower, self.upper) for y in (b.lower, b.upper)]
        return _Bounds.enclose(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        b = _as_bounds(other)
        if b.lower <= 0 <= b.upper:
            raise ArithmeticError("interval division by an enclosure containing zero")
        return self * _Bounds.enclose(1 / b.upper, 1 / b.lower)

    def __rtruediv__(self, other: "_Bounds | Fraction | int") -> "_Bounds":
        return _as_bounds(other) / self

    def __pow__(self, power: int) -> "_Bounds":
        result = _as_bounds(1)
        for _ in range(power):
            result = result * self
        return result

    def log(self) -> "_Bounds":
        return _Bounds(_log_bounds(self.lower)[0], _log_bounds(self.upper)[1])


def _as_bounds(value: _Bounds | Fraction | int) -> _Bounds:
    if isinstance(value, _Bounds):
        return value
    point = Fraction(value)
    return _Bounds(point, point)


def _kernel_second_bounds(radius: Fraction) -> Interval:
    coeffs = _kernel_terms()
    partial = sum(
        (n * (n - 1) * weight * radius ** (n - 2) for n, weight in enumerate(coeffs) if n >= 2),
        ZERO,
    )
    first = len(coeffs)
    gap = 1 - radius
    tail = (
        first * (first - 1) * radius ** (first - 2) / gap
        + 2 * first * radius ** (first - 1) / gap**2
        + 2 * radius**first / gap**3
    )
    return partial, partial + tail


def _mixed_kernel_bounds(radius: Fraction) -> Interval:
    partial = sum((Fraction(n, n + 1) * radius ** (2 * n - 2) for n in range(1, 21)), ZERO)
    return partial, partial + radius**40 / (1 - radius**2)


def _pi_enclosure() -> _Bounds:
    def arctan(x: Fraction) -> _Bounds:
        lower = sum(((-1)**n * x**(2*n+1) / (2*n+1) for n in range(20)), ZERO)
        return _Bounds(lower, lower + x**41 / 41)

    return 16 * arctan(Fraction(1, 5)) - 4 * arctan(Fraction(1, 239))


def _prefactor_square_and_slope() -> tuple[_Bounds, _Bounds]:
    A = _Bounds(TIGHT_LO, TIGHT_HI)
    u, k, m = (_Bounds(*interval) for interval in _saddle_box())
    r = _Bounds(*RADIUS_BOUNDS)
    B, T = A - u, 2 + u
    l = 1 - u - k
    j = l - m
    T_l = 1 + 2 * u + k
    T_l_j = 3 * u + 2 * k + m

    at_lo, at_hi = _kernel_bounds(r.lower), _kernel_bounds(r.upper)
    psi = _Bounds(at_lo[0][0], at_hi[0][1])
    derivative = _Bounds(at_lo[1][0], at_hi[1][1])
    second = _Bounds(_kernel_second_bounds(r.lower)[0], _kernel_second_bounds(r.upper)[1])
    log_derivative = derivative / psi
    log_second = second / psi - log_derivative**2
    mixed = _Bounds(_mixed_kernel_bounds(r.lower)[0], _mixed_kernel_bounds(r.upper)[1])
    symmetric = (r * log_derivative + r**2 * log_second) / 2
    antisymmetric = symmetric - 2 * r**2 * (mixed / psi - log_derivative**2 / 4)
    determinant_kernel = symmetric * antisymmetric

    radial_curvature = B * (log_second + log_derivative / r)
    mixed_radial = (2 / r - log_derivative, 2 / r, 2 / r)
    entropy = (
        (4, u, (1, 0, 0)),
        (2, B, (-1, 0, 0)),
        (-1, u + k, (1, 1, 0)),
        (1, k, (0, 1, 0)),
        (-2, l, (-1, -1, 0)),
        (-2, T_l, (2, 1, 0)),
        (2, j, (-1, -1, -1)),
        (1, m, (0, 0, 1)),
        (1, T_l_j, (3, 2, 1)),
    )
    hessian = [
        [
            mixed_radial[a] * mixed_radial[b] / radial_curvature
            + sum((scale * grad[a] * grad[b] / arg for scale, arg, grad in entropy), _as_bounds(0))
            for b in range(3)
        ]
        for a in range(3)
    ]
    aa, ab, ac = hessian[0]
    _, bb, bc = hessian[1]
    _, _, cc = hessian[2]
    angular_det = bb * cc - bc**2
    full_det = aa * angular_det - ab * (ab * cc - ac * bc) + ac * (ab * bc - ac * bb)

    weight_squared = (
        (A / (u * B))**2
        * (u * (2 + A) / (A * T))
        * (u / (u + k))**4
        * (u + k) / (u * k)
        * l / (j * m) * T_l / (j * T_l_j) / (T / (l * T_l))
        * (T * T_l_j / T_l**2)**2
        * (A + 1) / A
        / (B**2 * (1 + r)**4 * determinant_kernel)
    )
    prefactor_square = 4 * weight_squared * angular_det / (2 * _pi_enclosure() * full_det**2)
    slope = (A**4 / (B**2 * (A + 2) * (A + 1))).log() + psi.log()
    return prefactor_square, slope


def _verify_prefactor_and_offset() -> Interval:
    prefactor_square, slope = _prefactor_square_and_slope()
    if not (
        Fraction(".215865")**2 < prefactor_square.lower
        <= prefactor_square.upper < Fraction(".215871")**2
    ):
        raise ArithmeticError("the risk prefactor was not tightly enclosed")
    offset = -prefactor_square.log() / (2 * slope)
    if not Fraction("-25.433") < offset.lower <= offset.upper < Fraction("-25.431"):
        raise ArithmeticError("the constant shift was not tightly enclosed")
    return offset.lower, offset.upper


def verify_crossover_constants() -> tuple[Interval, Interval]:
    """Replay the root, rate slope, risk prefactor and center enclosures."""
    for point in (POINT_LO, POINT_HI):
        if not all(
            lo <= coordinate <= hi
            for coordinate, (lo, hi) in zip(point[:3], SADDLE_BOX, strict=True)
        ) or not (ZERO < point[1] and ZERO < point[2] and ZERO < point[3] < ONE):
            raise ArithmeticError("a rational witness is outside the saddle domain")
    shift = _verify_rate_and_log_shift()
    offset = _verify_prefactor_and_offset()
    return shift, offset


def main() -> None:
    verify_crossover_constants()
    print("12.00774584172715815 < A_* < 12.00774584172715816")
    print("-8.294386 < logarithmic shift coefficient < -8.294385")
    print("0.215865 < risk prefactor < 0.215871")
    print("-25.433 < constant shift < -25.431")


if __name__ == "__main__":
    main()
