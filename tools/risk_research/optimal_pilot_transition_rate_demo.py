"""Check expected risk with geometric, stage-dependent stopping radii."""

from math import e, exp, log, sqrt
from random import Random

from tools.risk_research.sequential_pilot_depth_demo import _projected_pilot_estimate


def _blocks(budget: int) -> tuple[int, ...]:
    blocks = []
    total, block = 0, 2
    while total + block <= budget // 16:
        blocks.append(block)
        total += block
        block *= 2
    return tuple(blocks)


def _coefficient(depth: int, shared: float) -> float:
    return (6 + depth) * (shared + 1 / depth)


def _risk_ratio(budget: int, pilots: int, estimate: float, shared: float) -> float:
    depth = 2 if estimate >= 1.0 else 3
    fresh = (budget - 8 * pilots) // (6 + depth)
    estimated_pilot = (estimate + 0.5) / pilots
    estimated_fresh = (estimate + 1 / depth) / fresh
    weight = estimated_fresh / (estimated_fresh + estimated_pilot)
    actual = (
        weight**2 * (shared + 0.5) / pilots
        + (1 - weight) ** 2 * (shared + 1 / depth) / fresh
    )
    return actual * budget / min(_coefficient(m, shared) for m in (2, 3))


def _expected_upper(
    budget: int,
    shared: float,
    blocks: tuple[int, ...],
    radii: tuple[float, ...],
    tail: float,
) -> float:
    distance = abs(shared - 1)
    largest = blocks[-1]
    wrong = 4 * exp(-tail * largest * distance**2)
    wrong += sum(
        4 * (block / (e * largest)) ** 2 * exp(-tail * block * distance**2)
        for block in blocks[:-1]
    )
    expected_pilots = float(blocks[0])
    for previous, current, radius in zip(
        blocks[:-1], blocks[1:], radii[:-1], strict=True
    ):
        reach = min(1.0, 4 * exp(-tail * previous * max(0.0, distance - radius) ** 2))
        expected_pilots += current * reach

    rounding_spend = budget - 9
    oracle_coefficient = min(_coefficient(m, shared) for m in (2, 3))
    per_unit_loss = distance / oracle_coefficient
    pilot_excess = 8 * expected_pilots / rounding_spend * per_unit_loss
    fitting_excess = min(1.0, wrong) * per_unit_loss
    minimum_fresh = (budget / 2 - 9) / 9
    beta = 0.75 + 1 / 3
    mean_square_penalty = (
        2
        * (0.5 - 1 / 3) ** 2
        / (minimum_fresh * beta**4)
        * sum(min(block * 0.5**2, 4 / tail) for block in blocks)
    )
    return (
        budget
        / rounding_spend
        * (
            1
            + pilot_excess
            + fitting_excess
            + (1 + per_unit_loss) * mean_square_penalty
        )
    )


def main() -> None:
    lower, upper = 0.75, 1.25
    tail = 1 / (256 * (upper + 0.5) ** 2)
    rng = Random(20261206)
    print("budget maximum_scaled_mean_excess maximum_scaled_bound")
    for budget in (2**20, 2**24, 2**28, 2**32):
        blocks = _blocks(budget)
        largest = blocks[-1]
        radii = tuple(sqrt(2 * log(e * largest / g) / (tail * g)) for g in blocks)
        multipliers = (
            lower,
            upper,
            *(
                min(upper, max(lower, 1 + offset / sqrt(largest)))
                for offset in (-64, -16, 0, 16, 64)
            ),
        )
        means, bounds = [], []
        for shared in multipliers:
            total = 0.0
            for _ in range(384):
                pilots = 0
                for block, radius in zip(blocks, radii, strict=True):
                    pilots += block
                    estimate = _projected_pilot_estimate(
                        rng, block, shared, lower, upper
                    )
                    if abs(estimate - 1) > radius:
                        break
                assert pilots * 8 <= budget / 2
                total += _risk_ratio(budget, pilots, estimate, shared)
            mean = total / 384
            bound = _expected_upper(budget, shared, blocks, radii, tail)
            assert 1 - 1e-12 <= mean <= bound
            means.append(sqrt(budget) * (mean - 1))
            bounds.append(sqrt(budget) * (bound - 1))
        print(f"{budget} {max(means):.8g} {max(bounds):.8g}")


if __name__ == "__main__":
    main()
