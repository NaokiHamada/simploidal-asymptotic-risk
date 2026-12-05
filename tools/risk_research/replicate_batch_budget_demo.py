"""Check optimal batch allocations under a fixed opening charge."""

from fractions import Fraction
from functools import lru_cache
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


def _recursive_precision(budget: int, opening: int, price: int, shared: Fraction) -> Fraction:
    @lru_cache(maxsize=None)
    def best(remaining: int) -> Fraction:
        return max(
            (
                _precision(depth, shared) + best(remaining - opening - depth * price)
                for depth in range(1, (remaining - opening) // price + 1)
            ),
            default=Fraction(0),
        )

    return best(budget)


def main() -> None:
    cases = product(range(1, 5), (1, 2, 3), (Fraction(0), Fraction(1, 8), Fraction(1, 2), Fraction(2)))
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
        best, batches, smaller, larger = _balanced_optimum(budget, opening, price, shared)
        unit_precision = _precision(depth, shared)
        upper = budget * unit_precision / (opening + depth * price)
        lower = (budget // (opening + depth * price)) * unit_precision
        assert lower <= best <= upper and upper - lower < unit_precision
        print(f"{shared} {depth} {batches} {smaller} {larger} {float(best):.9g}")


if __name__ == "__main__":
    main()
