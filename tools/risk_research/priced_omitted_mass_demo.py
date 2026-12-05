"""Replay omitted-mass testing as site-opening prices increase."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from statistics import median

from tools.risk_research.adaptive_omitted_mass_demo import CAP, NULL_EDGE, OUTSIDE, _adaptive, _readings

BUDGET = 16_384
TRIALS = 256
SEED = 7_812_605


def _chart_allocation_fixture() -> None:
    weights = (Fraction(1, 2), Fraction(3, 10), Fraction(1, 5))
    charges = (1, 5, 25)
    mixture = (Fraction(4, 5), Fraction(3, 20), Fraction(1, 20))
    print("weighted_omission threshold active_chart_probabilities passive_mixture_mass")
    for tolerance, expected in (
        (Fraction(1, 10), Fraction(1, 70)),
        (Fraction(1, 2), Fraction(3, 20)),
        (Fraction(4, 5), Fraction(3, 5)),
    ):
        active = list(range(len(charges)))
        remaining = tolerance
        for largest in sorted(active, key=charges.__getitem__, reverse=True):
            rate = sum(weights[i] * charges[i] for i in active)
            threshold = remaining / rate
            if threshold * charges[largest] <= 1:
                break
            remaining -= weights[largest]
            active.remove(largest)
        assert threshold == expected
        assert sum(weight * min(Fraction(1), threshold * charge)
                   for weight, charge in zip(weights, charges, strict=True)) == tolerance
        active_mass = sum(weights[i] for i in active)
        probabilities = tuple(weights[i] / active_mass if i in active else Fraction(0)
                              for i in range(len(charges)))
        remaining = tolerance
        passive_mass = Fraction(0)
        for i in sorted(range(len(weights)), key=lambda index: mixture[index] / weights[index]):
            fraction = min(Fraction(1), remaining / weights[i])
            passive_mass += mixture[i] * fraction
            remaining -= weights[i] * fraction
        print(tolerance, threshold, ",".join(map(str, probabilities)), passive_mass)


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    midpoint = (NULL_EDGE + OUTSIDE) / 2
    print(f"seed={SEED} trials={TRIALS} budget={BUDGET} cap={CAP}")
    print("opening_price omitted_mass adaptive_sites fixed_sites adaptive_reject fixed_reject median_charge")
    for opening_cost in (0, 32, 256):
        adaptive_sites = BUDGET // (opening_cost + 16)
        fixed_sites = BUDGET // (opening_cost + CAP)
        for mass in (0.0, 0.003, 0.01):
            adaptive_reject = fixed_reject = 0
            charges = []
            for _ in range(TRIALS):
                x = _readings(np, rng, adaptive_sites, mass, NULL_EDGE)
                reject, cost, _ = _adaptive(
                    np, x, budget=BUDGET, opening_cost=opening_cost
                )
                adaptive_reject += reject
                charges.append(cost)
                y = _readings(np, rng, fixed_sites, mass, NULL_EDGE)
                fixed_reject += int(np.any(np.abs(y.mean(axis=1)) > midpoint))
            print(
                opening_cost, mass, adaptive_sites, fixed_sites,
                adaptive_reject, fixed_reject, median(charges),
            )

    _chart_allocation_fixture()


if __name__ == "__main__":
    main()
