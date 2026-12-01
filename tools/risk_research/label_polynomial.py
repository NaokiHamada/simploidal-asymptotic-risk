"""Integer coefficients of products of powered scalar-label polynomials."""

from collections.abc import Mapping, Sequence
from math import prod


def _multiply(left: Sequence[int], right: Sequence[int]) -> list[int]:
    coefficients = [0] * (len(left) + len(right) - 1)
    left_terms = [(i, value) for i, value in enumerate(left) if value]
    right_terms = [(j, value) for j, value in enumerate(right) if value]
    for i, x in left_terms:
        for j, y in right_terms:
            coefficients[i + j] += x * y
    return coefficients


def powered_product(powers: Mapping[tuple[int, ...], int]) -> list[int]:
    """Return ascending coefficients using the logarithmic derivative identity.

    Each polynomial has a positive constant coefficient and a nonzero leading
    coefficient. The inputs are multiplicities of the distinct polynomials.
    """
    numerator = [0]
    denominator = [1]
    for polynomial, count in powers.items():
        if len(polynomial) == 1:
            continue
        derivative = [count * j * value for j, value in enumerate(polynomial) if j]
        numerator = _multiply(numerator, polynomial)
        correction = _multiply(denominator, derivative)
        for j, value in enumerate(correction):
            numerator[j] += value
        denominator = _multiply(denominator, polynomial)

    recurrence = [
        (j, numerator[j - 1], value)
        for j, value in enumerate(denominator)
        if j and (value or numerator[j - 1])
    ]
    degree = sum((len(polynomial) - 1) * count for polynomial, count in powers.items())
    coefficients = [prod(polynomial[0] ** count for polynomial, count in powers.items())]
    for n in range(1, degree + 1):
        value = sum(
            (b - (n - j) * a) * coefficients[n - j] for j, b, a in recurrence if j <= n
        )
        coefficient, remainder = divmod(value, n * denominator[0])
        if remainder:
            raise ArithmeticError("nonintegral coefficient in integer polynomial product")
        coefficients.append(coefficient)
    return coefficients
