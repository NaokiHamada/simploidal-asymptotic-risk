"""Check optimal batch allocations under a fixed opening charge."""

from collections.abc import Iterator
from fractions import Fraction
from functools import cache
from itertools import product


def _precision(count: int, shared: Fraction) -> Fraction:
    return count / (1 + shared * count)


def _balanced_optimum(
    budget: int, opening: int, price: int, shared: Fraction
) -> tuple[Fraction, int, int, int]:
    options = []
    for batches in range(1, budget // (opening + price) + 1):
        readings = (budget - batches * opening) // price
        depth, larger = divmod(readings, batches)
        precision = (batches - larger) * _precision(depth, shared)
        precision += larger * _precision(depth + 1, shared)
        options.append((precision, batches, depth, larger))
    return max(options)


def _recursive_precision(
    budget: int, opening: int, price: int, shared: Fraction
) -> Fraction:
    @cache
    def best(remaining: int) -> Fraction:
        return max(
            (
                _precision(depth, shared) + best(remaining - opening - depth * price)
                for depth in range(1, (remaining - opening) // price + 1)
            ),
            default=Fraction(0),
        )

    return best(budget)


def _check_uncertain_shared_variance() -> None:
    intervals = (
        (Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1)),
        (Fraction(1, 16), Fraction(1, 4)),
        (Fraction(1, 8), Fraction(2)),
    )
    checked = 0
    for opening, price, (lower, upper) in product(range(1, 5), (1, 2), intervals):
        grid = [lower + (upper - lower) * Fraction(step, 8) for step in range(9)]
        for budget in range(opening + price, 18):
            oracle_on_grid = [
                _recursive_precision(budget, opening, price, t) for t in grid
            ]
            oracle_lower = _balanced_optimum(budget, opening, price, lower)[0]
            oracle_upper = _balanced_optimum(budget, opening, price, upper)[0]
            for depth in range(1, (budget - opening) // price + 1):
                batches = budget // (opening + price * depth)
                worst_endpoint = max(
                    oracle_lower / (batches * _precision(depth, lower)),
                    oracle_upper / (batches * _precision(depth, upper)),
                )
                worst_grid = max(
                    value / (batches * _precision(depth, t))
                    for value, t in zip(oracle_on_grid, grid, strict=True)
                )
                assert worst_endpoint == worst_grid
                checked += 1
    print(f"uncertain_shared_variance_depth_checks={checked}")


def _weighted_risk(
    covariance_factors: tuple[Fraction, ...], weights: tuple[Fraction, ...]
) -> Fraction:
    return sum(
        (
            factor * weight**2
            for factor, weight in zip(covariance_factors, weights, strict=True)
        ),
        Fraction(0),
    )


def _weighted_bounds(
    counts: tuple[int, ...],
    endpoints: tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]],
) -> tuple[Fraction, Fraction, tuple[Fraction, ...]]:
    lowers, uppers = (
        tuple(precision * (shared + Fraction(1, count)) for count in counts)
        for shared, precision in endpoints
    )

    def risks(mixing: Fraction) -> tuple[Fraction, Fraction, tuple[Fraction, ...]]:
        reciprocals = tuple(
            1 / (mixing * a + (1 - mixing) * b)
            for a, b in zip(lowers, uppers, strict=True)
        )
        normalizer = sum(reciprocals, Fraction(0))
        weights = tuple(value / normalizer for value in reciprocals)
        return _weighted_risk(lowers, weights), _weighted_risk(uppers, weights), weights

    risk_a, risk_b, weights = risks(Fraction(0))
    if risk_a <= risk_b:
        return risk_b, risk_b, weights
    risk_a, risk_b, weights = risks(Fraction(1))
    if risk_a >= risk_b:
        return risk_a, risk_a, weights

    lo, hi = Fraction(0), Fraction(1)
    for _ in range(32):
        mixing = (lo + hi) / 2
        risk_a, risk_b, weights = risks(mixing)
        if risk_a > risk_b:
            lo = mixing
        else:
            hi = mixing
    return mixing * risk_a + (1 - mixing) * risk_b, max(risk_a, risk_b), weights


def _feasible_depths(
    budget: int, opening: int, price: int, minimum: int = 1
) -> Iterator[tuple[int, ...]]:
    for depth in range(minimum, (budget - opening) // price + 1):
        yield (depth,)
        remainder = budget - opening - depth * price
        for suffix in _feasible_depths(remainder, opening, price, depth):
            yield (depth, *suffix)


def _check_fixed_weights() -> None:
    checked = strict_improvements = 0
    for opening, price, budget in product((1, 3, 7), (1, 2), (16, 21)):
        for a, b in ((Fraction(0), Fraction(1)), (Fraction(1, 8), Fraction(2))):
            endpoints = (
                (a, _recursive_precision(budget, opening, price, a)),
                (b, _recursive_precision(budget, opening, price, b)),
            )
            balanced = []
            for groups in range(1, budget // (opening + price) + 1):
                depth, larger = divmod((budget - groups * opening) // price, groups)
                counts = (depth,) * (groups - larger) + (depth + 1,) * larger
                _, upper, weights = _weighted_bounds(counts, endpoints)
                balanced.append((upper, counts, weights))
            upper, counts, weights = min(balanced)
            global_lower = min(
                _weighted_bounds(candidate, endpoints)[0]
                for candidate in _feasible_depths(budget, opening, price)
            )
            assert 0 <= upper - global_lower <= Fraction(1, 10**8)
            for step in range(1, 8):
                shared = a + (b - a) * Fraction(step, 8)
                precision = _recursive_precision(budget, opening, price, shared)
                factors = tuple(
                    precision * (shared + Fraction(1, count)) for count in counts
                )
                assert _weighted_risk(factors, weights) <= upper
            uniform_upper = min(
                max(
                    precision
                    * (shared + Fraction(1, depth))
                    / (budget // (opening + price * depth))
                    for shared, precision in endpoints
                )
                for depth in range(1, (budget - opening) // price + 1)
            )
            strict_improvements += upper < uniform_upper
            checked += 1
    assert strict_improvements > 0
    print(
        f"fixed_weight_allocation_checks={checked} strict_improvements={strict_improvements}"
    )


def main() -> None:
    cases = product(
        range(1, 5),
        (1, 2, 3),
        (Fraction(0), Fraction(1, 8), Fraction(1, 2), Fraction(2)),
    )
    checked = 0
    for opening, price, shared in cases:
        for budget in range(opening + price, 30):
            precision, _, _, _ = _balanced_optimum(budget, opening, price, shared)
            assert precision == _recursive_precision(budget, opening, price, shared)
            checked += 1
    print(f"exact_budget_checks={checked}")
    print("shared preferred_depth batches smaller_depth larger_batches precision")
    opening, price, budget = 12, 2, 137
    for shared in (Fraction(1, 100), Fraction(1, 8), Fraction(1, 2), Fraction(2)):
        depth = 1
        while depth * (depth + 1) * price * shared < opening:
            depth += 1
        best, batches, smaller, larger = _balanced_optimum(
            budget, opening, price, shared
        )
        unit_precision = _precision(depth, shared)
        upper = budget * unit_precision / (opening + depth * price)
        lower = (budget // (opening + depth * price)) * unit_precision
        assert lower <= best <= upper and upper - lower < unit_precision
        print(f"{shared} {depth} {batches} {smaller} {larger} {float(best):.9g}")
    _check_uncertain_shared_variance()
    _check_fixed_weights()


if __name__ == "__main__":
    main()
