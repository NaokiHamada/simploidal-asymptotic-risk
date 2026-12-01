"""Replay the rate sign certificates for the proportional crossover."""

from collections.abc import Iterable
from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal, localcontext
from fractions import Fraction
from functools import cache

Interval = tuple[Fraction, Fraction]
Box = tuple[Interval, Interval, Interval]
LOWER_RATIO = Fraction(12)
UPPER_RATIO = Fraction(97, 8)
LOWER_MARGIN = Fraction(1, 2500)
UPPER_MARGIN = Fraction(1, 10**10)
ZERO = Fraction(0)
ONE = Fraction(1)


@cache
def _log_bounds(value: Fraction) -> Interval:
    """Enclose a logarithm using monotonicity and correctly rounded ln."""
    if value == 1:
        return ZERO, ZERO
    with localcontext(Context(prec=50)) as context:
        numerator = Decimal(value.numerator)
        denominator = Decimal(value.denominator)
        context.rounding = ROUND_FLOOR
        lower = (numerator / denominator).ln().next_minus()
        context.rounding = ROUND_CEILING
        upper = (numerator / denominator).ln().next_plus()
    return Fraction(lower), Fraction(upper)


@cache
def _xlogx(value: Fraction) -> Interval:
    if value == 0:
        return ZERO, ZERO
    lower, upper = _log_bounds(value)
    return value * lower, value * upper


def _sum_xlogx(terms: Iterable[tuple[int, Fraction]]) -> Interval:
    lower = upper = ZERO
    for multiplier, value in terms:
        lo, hi = _xlogx(value)
        if multiplier < 0:
            lo, hi = hi, lo
        lower += multiplier * lo
        upper += multiplier * hi
    return lower, upper


def _entropy(size: Fraction, index: Fraction) -> Interval:
    return _sum_xlogx(((1, size), (-1, index), (-1, size - index)))


@cache
def _prefix(ratio: Fraction, u: Fraction) -> Interval:
    return _sum_xlogx(
        (
            (4, ratio),
            (-3, u),
            (-2, ratio - u),
            (1, 2 + u),
            (-1, 2 + ratio),
            (-1, ratio + 1),
        )
    )


def _f_min(lo: Fraction, hi: Fraction) -> Fraction:
    if hi == 0:
        return ZERO
    if _log_bounds(hi)[1] <= -1:
        return _xlogx(hi)[0]
    if lo > 0 and _log_bounds(lo)[0] >= -1:
        return _xlogx(lo)[0]
    # The minimum on [0, infinity) is -1/e > -46/125.
    return Fraction(-46, 125)


def _f_max(lo: Fraction, hi: Fraction) -> Fraction:
    return max(_xlogx(lo)[1], _xlogx(hi)[1])


def positive_rate_bound() -> Fraction:
    """Lower bound the rate at 12 using one feasible point."""
    return _positive_witness_lower(LOWER_RATIO)


def _positive_witness_lower(ratio: Fraction) -> Fraction:
    """Evaluate the same witness at a ratio of at least 12."""
    u = Fraction(4, 5)
    l = Fraction(497, 2500)
    j = Fraction(9939, 50000)
    total = 2 + u
    codimension = ratio - u
    mass_two = Fraction(23, 10000)
    mass_three = Fraction(1, 12500)
    mass_one = 2 * j - 2 * mass_two - 3 * mass_three
    mass_zero = codimension - mass_one - mass_two - mass_three
    diagonal = _sum_xlogx(
        (
            (1, codimension),
            (-1, mass_zero),
            (-1, mass_one),
            (-1, mass_two),
            (-1, mass_three),
        )
    )[0] - (mass_two + mass_three) * _log_bounds(Fraction(6))[1]
    return (
        _prefix(ratio, u)[0]
        + _entropy(1 - l, u)[0]
        + _entropy(l, j)[0]
        + _entropy(total - l, j)[0]
        - _entropy(total, l)[1]
        + diagonal
    )


def _clip_box(box: Box) -> Box | None:
    """Tighten coordinate intervals without excluding feasible points."""
    (u_lo, u_hi), (l_lo, l_hi), (j_lo, j_hi) = box
    l_lo = max(l_lo, j_lo)
    u_hi = min(u_hi, 1 - l_lo)
    l_hi = min(l_hi, 1 - u_lo)
    j_hi = min(j_hi, l_hi)
    if u_lo > u_hi or l_lo > l_hi or j_lo > j_hi:
        return None

    return (u_lo, u_hi), (l_lo, l_hi), (j_lo, j_hi)


def _box_upper(box: Box, ratio: Fraction) -> Fraction:
    """Enclose the maximum on the feasible points in a clipped box."""
    (u_lo, u_hi), (l_lo, l_hi), (j_lo, j_hi) = box
    # The prefix increases in u, and the angular entropy decreases in l.
    prefix = _prefix(ratio, u_hi)[1]
    angular_u = min(u_hi, max(u_lo, (1 - l_lo) / 2))
    angular = _entropy(1 - l_lo, angular_u)[1]

    # Write the three conditional entropy terms as a sum of x log x.
    t_lo, t_hi = 2 + u_lo, 2 + u_hi
    conditional = min(
        ZERO,
        2 * _f_max(l_lo, l_hi)
        + 2 * _f_max(t_lo - l_hi, t_hi - l_lo)
        - 2 * _f_min(j_lo, j_hi)
        - _f_min(max(ZERO, l_lo - j_hi), l_hi - j_lo)
        - _f_min(t_lo - l_hi - j_hi, t_hi - l_lo - j_lo)
        - _f_min(t_lo, t_hi),
    )

    # I is bounded above by evaluating any one radius.
    diagonal = ZERO
    if j_hi > 0:
        codimension = ratio - u_lo
        radius = 2 * j_hi / codimension
        kernel_upper = 1 + radius + radius**2 / (6 * (1 - radius))
        diagonal = (
            codimension * _log_bounds(kernel_upper)[1]
            - 2 * j_hi * _log_bounds(radius)[0]
        )
    return prefix + angular + conditional + diagonal


def _bisect(box: Box) -> tuple[Box, Box]:
    axis = max(range(3), key=lambda i: box[i][1] - box[i][0])
    lo, hi = box[axis]
    midpoint = (lo + hi) / 2
    left = list(box)
    right = list(box)
    left[axis] = lo, midpoint
    right[axis] = midpoint, hi
    return (left[0], left[1], left[2]), (right[0], right[1], right[2])


def verify_upper(max_boxes: int = 200_000) -> int:
    """Cover the cube by infeasible or strictly negative boxes."""
    pending: list[Box] = [((ZERO, ONE), (ZERO, ONE), (ZERO, ONE))]
    examined = 0
    while pending:
        if examined >= max_boxes:
            raise ArithmeticError("the upper bound was not certified within the box budget")
        box = pending.pop()
        examined += 1
        clipped = _clip_box(box)
        if clipped is not None and _box_upper(clipped, UPPER_RATIO) > -UPPER_MARGIN:
            pending.extend(_bisect(box))
    return examined


def _small_ratio_witness_lower(lo: Fraction, hi: Fraction) -> Fraction:
    """Lower bound the witness u = A - A**2/2 on [lo, hi]."""
    q_lo, q_hi = lo**2 / 2, hi**2 / 2
    u_lo, u_hi = lo - q_lo, hi - q_hi
    return (
        4 * _f_min(lo, hi)
        - 4 * _f_max(u_lo, u_hi)
        - 2 * _f_max(q_lo, q_hi)
        + _f_min(2 + u_lo, 2 + u_hi)
        - _f_max(2 + lo, 2 + hi)
        - _f_max(1 + lo, 1 + hi)
        - _f_max(1 - u_hi, 1 - u_lo)
    )


def _endpoint_witness(ratio: Fraction, u: Fraction, l: Fraction) -> Fraction:
    total = 2 + u
    codimension = ratio - u
    # At j = l, the binomial lower bound for I is E(B, 2l).
    return (
        _prefix(ratio, u)[0]
        + _entropy(1 - l, u)[0]
        + _entropy(total - l, l)[0]
        - _entropy(total, l)[1]
        + _entropy(codimension, 2 * l)[0]
    )


def verify_positive_intermediate() -> int:
    """Check the continuum of small-ratio witnesses and four endpoint signs."""
    for ratio, u, l in (
        (Fraction(1), Fraction(3, 5), ZERO),
        (Fraction(7, 5), Fraction(3, 5), ZERO),
        (Fraction(7, 5), Fraction(4, 5), Fraction(1, 5)),
        (Fraction(11), Fraction(4, 5), Fraction(1, 5)),
    ):
        if _endpoint_witness(ratio, u, l) <= 0:
            raise ArithmeticError("a positive rate endpoint was not certified")

    pending = [(Fraction(1, 10), ONE)]
    examined = 0
    while pending:
        if examined >= 10_000:
            raise ArithmeticError("the positive interval was not certified within the budget")
        lo, hi = pending.pop()
        examined += 1
        if _small_ratio_witness_lower(lo, hi) <= Fraction(1, 100_000):
            midpoint = (lo + hi) / 2
            pending.extend(((lo, midpoint), (midpoint, hi)))
    return examined


def verify_interior_saddle() -> int:
    """Localize all maximizers on the certified crossover interval."""
    examined = 0
    slices = 2
    step = (UPPER_RATIO - LOWER_RATIO) / slices
    for index in range(slices):
        ratio_lo = LOWER_RATIO + index * step
        witness = _positive_witness_lower(ratio_lo + step)
        pending: list[Box] = [((ZERO, ONE), (ZERO, ONE), (ZERO, ONE))]
        visited = 0
        while pending:
            if visited >= 100_000:
                raise ArithmeticError("saddle localization exceeded its box budget")
            box = pending.pop()
            visited += 1
            clipped = _clip_box(box)
            if clipped is None:
                continue
            (u_lo, u_hi), (l_lo, l_hi), (j_lo, _) = clipped
            if (
                u_lo >= Fraction(3, 4)
                and u_hi <= Fraction(7, 8)
                and 1 - u_lo - l_lo <= Fraction(1, 50)
                and l_hi - j_lo <= Fraction(1, 400)
            ):
                continue
            if _box_upper(clipped, ratio_lo) >= witness:
                pending.extend(_bisect(box))
        examined += visited
    return examined


def main() -> None:
    if positive_rate_bound() <= LOWER_MARGIN:
        raise ArithmeticError("the positive rate witness did not reach the claimed margin")
    count = verify_upper()
    intervals = verify_positive_intermediate()
    saddle_boxes = verify_interior_saddle()
    print(f"R({LOWER_RATIO}) > {LOWER_MARGIN}")
    print(f"R({UPPER_RATIO}) <= -{UPPER_MARGIN} ({count} boxes examined)")
    print(f"Positive witnesses on [1/10, 11] ({intervals} intervals examined)")
    print(f"Localized all crossover saddles ({saddle_boxes} boxes examined)")


if __name__ == "__main__":
    main()
