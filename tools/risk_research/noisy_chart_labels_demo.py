"""Replay support identifiability and testing with misclassified chart labels."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from typing import Any


def _power(binom: Any, sites: int, null: float, alternative: float, size: float) -> float:
    # Reject above the critical count and randomize at that count to attain the stated size.
    critical = int(binom.isf(size, sites, null))
    tail = float(binom.sf(critical, sites, null))
    atom = float(binom.pmf(critical, sites, null))
    chance_at_critical = min(1.0, max(0.0, (size - tail) / atom))
    return float(binom.sf(critical, sites, alternative) + chance_at_critical * binom.pmf(critical, sites, alternative))


def _minimum_sites(binom: Any, error: float, omission: float) -> int:
    null = error
    alternative = error + (1 - 2 * error) * omission
    left, right = 0, 1
    while _power(binom, right, null, alternative, 0.05) < 0.8:
        right *= 2
    while right - left > 1:
        middle = (left + right) // 2
        if _power(binom, middle, null, alternative, 0.05) >= 0.8:
            right = middle
        else:
            left = middle
    assert _power(binom, right, null, alternative, 0.05) >= 0.8
    assert right == 1 or _power(binom, right - 1, null, alternative, 0.05) < 0.8
    return right


def _check_alias() -> None:
    chart_probabilities = (Fraction(1, 3),) * 3
    channel = (
        (Fraction(1), Fraction(0), Fraction(1, 2)),
        (Fraction(0), Fraction(1), Fraction(1, 2)),
    )
    first = (Fraction(1, 2),) * 3
    second = (Fraction(3, 5), Fraction(3, 5), Fraction(3, 10))

    def observed_b(probability_b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        return tuple(
            sum((q * m * p for q, m, p in zip(chart_probabilities, row, probability_b, strict=True)), Fraction(0))
            for row in channel
        )

    def target(probability_b: tuple[Fraction, ...], chart3_contains_b: bool) -> Fraction:
        first_omitted, second_contains, third_contains_b = probability_b
        omitted = (first_omitted, 1 - second_contains, 0 if chart3_contains_b else third_contains_b)
        return sum((q * value for q, value in zip(chart_probabilities, omitted, strict=True)), Fraction(0))

    observed = observed_b(first)
    assert observed == observed_b(second)
    expected = target(first, chart3_contains_b=True)
    assert expected == target(second, chart3_contains_b=True)
    assert expected == chart_probabilities[1] + observed[0] - observed[1]
    assert target(first, chart3_contains_b=False) != target(second, chart3_contains_b=False)
    print("rank-deficient label channel", observed, "identifiable mass", expected)
    print("aliased masses after shrinking chart three", target(first, False), target(second, False))



def _check_reference_alias() -> None:
    maximum_error = Fraction(1, 10)
    omission = Fraction(1, 100)
    delta = (1 - 2 * maximum_error) * omission
    error_under_alternative = maximum_error - 2 * delta
    error_under_null = error_under_alternative + (1 - 2 * error_under_alternative) * omission
    assert maximum_error / 2 <= error_under_alternative < error_under_null <= maximum_error
    assert error_under_null - error_under_alternative == delta * (1 + 4 * omission)
    print("common validation disagreement", error_under_null, "alternative reference disagreement", error_under_alternative)

def main() -> None:
    stats = import_module("scipy.stats")
    _check_alias()
    _check_reference_alias()
    print("label_error omission min_sites scaling_proxy")
    for error in (0.0, 0.01, 0.10, 0.30, 0.45):
        for omission in (0.02, 0.005):
            delta = (1 - 2 * error) * omission
            n = _minimum_sites(stats.binom, error, omission)
            print(f"{error:.2f} {omission:.3f} {n:d} {(error + delta) / delta**2:.1f}")


if __name__ == "__main__":
    main()
