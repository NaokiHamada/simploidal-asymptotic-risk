"""Replay an information lower bound around a change of optimal depth."""

from fractions import Fraction
from math import isqrt, log1p, sqrt


def _risk_coefficient(depth: int, shared: Fraction) -> Fraction:
    return (6 + depth) * (shared + Fraction(1, depth))


def main() -> None:
    dimension = 2
    minimum_shared = Fraction(3, 4)
    maximum_best_cost = 9
    print("budget total_variation_upper scaled_risk_excess_lower")
    for budget in (2**28, 2**32, 2**36):
        shift = Fraction(1, 8 * isqrt(budget))
        minus, plus = 1 - shift, 1 + shift
        alternatives = ((minus, 3), (plus, 2))
        largest_covariance_change = 2 * shift / minimum_shared
        divergence_upper = dimension * float(largest_covariance_change**2) * budget / 14
        variation_upper = sqrt(divergence_upper / 2)
        assert variation_upper < 0.5
        for depth in (1, 2, 3, 4, 8, 16, 1024):
            change = float((minus - plus) / (plus + Fraction(1, depth)))
            divergence = dimension / 2 * (change - log1p(change))
            assert (budget // 7) * divergence <= divergence_upper

        uniform_gaps = []
        for shared, best in alternatives:
            oracle_coefficient = _risk_coefficient(best, shared)
            # All depths above 64 have coefficient greater than twice the optimum.
            assert 64 * minimum_shared >= 2 * oracle_coefficient
            gaps = {
                depth: 1 - oracle_coefficient / _risk_coefficient(depth, shared)
                for depth in range(1, 65)
                if depth != best
            }
            minimum_gap = min(gaps.values())
            assert 0 < minimum_gap <= Fraction(1, 2)
            uniform_gaps.append(minimum_gap)

        gap = min(uniform_gaps)
        for left_share, right_share, unused in (
            (Fraction(1), Fraction(0), Fraction(0)),
            (Fraction(0), Fraction(1), Fraction(0)),
            (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)),
        ):
            for shared, best in alternatives:
                oracle_coefficient = _risk_coefficient(best, shared)
                loss = 1 - oracle_coefficient * (
                    left_share / _risk_coefficient(2, shared)
                    + right_share / _risk_coefficient(3, shared)
                )
                assert loss >= unused
                assert loss >= gap * (1 - right_share if best == 3 else right_share)

        risk_excess = (1 - maximum_best_cost / budget) * (
            1 + float(gap) * (1 - variation_upper) / 2
        ) - 1
        assert risk_excess > 0
        print(f"{budget} {variation_upper:.9g} {sqrt(budget) * risk_excess:.9g}")


if __name__ == "__main__":
    main()
