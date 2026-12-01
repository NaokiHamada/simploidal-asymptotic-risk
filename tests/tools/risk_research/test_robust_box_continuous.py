"""Check continuous box weights and their maximizing linear response."""

from fractions import Fraction
from random import Random

from tools.risk_research.robust_box_continuous import continuous_box_saddle_weights


def test_continuous_box_weights_handle_unclipped_and_bound_coordinates() -> None:
    costs = (1, 4, 9)
    assert continuous_box_saddle_weights(costs, (0, 0, 0), (1, 1, 1)) == (
        Fraction(1, 14),
        Fraction(2, 7),
        Fraction(9, 14),
    )
    assert continuous_box_saddle_weights(
        costs, (Fraction(1, 4), 0, 0), (1, 1, Fraction(1, 4))
    ) == (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))
    fixed = (Fraction(1, 4), Fraction(3, 4), Fraction(0))
    assert continuous_box_saddle_weights(costs, fixed, (1, 1, 1)) == fixed
    assert continuous_box_saddle_weights(costs, (0, 0, 0), fixed) == fixed


def test_continuous_box_weights_maximize_the_linear_response_at_their_design() -> None:
    rng = Random(701)
    denominator = 20
    for _ in range(300):
        size = rng.randrange(1, 10)
        cuts = [
            0,
            *sorted(rng.choices(range(denominator + 1), k=size - 1)),
            denominator,
        ]
        nominal = [b - a for a, b in zip(cuts[:-1], cuts[1:], strict=True)]
        lower = tuple(
            Fraction(rng.randrange(mass + 1), denominator) for mass in nominal
        )
        upper = tuple(
            Fraction(rng.randrange(mass, denominator + 1), denominator)
            for mass in nominal
        )
        costs = tuple(
            Fraction(rng.randrange(1, 10), rng.randrange(1, 10)) for _ in range(size)
        )
        weights = continuous_box_saddle_weights(costs, lower, upper)
        assert sum(weights) == 1
        assert all(
            a <= mass <= b for a, mass, b in zip(lower, weights, upper, strict=True)
        )
        # A feasible transfer from a donor to a recipient cannot increase
        # linear risk. Squaring their positive marginal responses keeps
        # this check exact and avoids floating-point square roots.
        for donor, current in enumerate(weights):
            if current <= lower[donor]:
                continue
            for recipient, proposed in enumerate(weights):
                if proposed < upper[recipient]:
                    assert proposed > 0
                    assert costs[recipient] / proposed <= costs[donor] / current
        assert (
            continuous_box_saddle_weights(
                tuple(7 * cost for cost in costs), lower, upper
            )
            == weights
        )
