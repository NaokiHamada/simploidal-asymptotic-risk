"""Exact row budgets for tractable probability boxes on overlapping charts."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator, Sequence
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate, chain, pairwise
from math import ceil, gcd, isqrt, lcm
from typing import NamedTuple

from tools.risk_research.endpoint_marginals import (
    _endpoint_transfer_counts,
    _minimum_counts_near_mixture_bound,
    _mixture_slice_counts,
    _tied_endpoint_counts,
)
from tools.risk_research.finite_marginals import minimum_marginal_allocation
from tools.risk_research.robust_bounded_profiles import minimum_bounded_robust_counts
from tools.risk_research.robust_box_weights import _rational
from tools.risk_research.robust_capped_shared import (
    minimum_capped_shared_face_robust_counts,
)
from tools.risk_research.robust_dual_budget import (
    _fold_unary_profiles,
    _validate_profiles,
)
from tools.risk_research.robust_two_face_target import minimum_two_face_robust_counts
from tools.risk_research.symmetric_chart_families import (
    _TwoOrbitResidueWorkLimit,
    minimum_symmetric_chart_family_counts,
    minimum_two_orbit_chart_counts,
    symmetric_chart_families,
    two_disjoint_chart_orbits,
)
from tools.risk_research.target_risk_budget import (
    _first_true,
    _minimum_target_risk_budget,
)
from tools.risk_research.unrestricted_chart_families import (
    _UnrestrictedChartWorkExhausted,
    binding_chart_positions,
    minimum_unrestricted_shared_chart_counts,
    unrestricted_shared_chart_layout,
)


def _endpoint_mixture_candidates(
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    budget: int,
) -> tuple[tuple[Fraction, ...], ...]:
    lo, hi = Fraction(0), Fraction(1)

    def mixture(weight: Fraction) -> tuple[Fraction, ...]:
        return tuple(
            weight * a + (1 - weight) * b for a, b in zip(first, second, strict=True)
        )

    for _ in range(min(192, budget.bit_length() + 12)):
        weight = (lo + hi) / 2
        plan = minimum_marginal_allocation(mixture(weight), floors, budget)
        direction = sum(
            ((a - b) / n for a, b, n in zip(first, second, plan, strict=True)),
            Fraction(0),
        )
        if not direction:
            return (mixture(weight),)
        if direction > 0:
            lo = weight
        else:
            hi = weight
    weight = (lo + hi) / 2
    return tuple(
        dict.fromkeys((mixture(weight.limit_denominator(1024)), mixture(weight)))
    )


def _minimum_one_chart_profile(
    profile: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    equal = ceil(sum(profile, Fraction(0)) / target)
    sufficient = sum(max(0, equal - floor) for floor in floors)
    return minimum_bounded_robust_counts(
        (profile,), floors, (target,), min(allowance, sufficient)
    )


def _try_endpoint_certificates(
    first: Sequence[Fraction],
    second: Sequence[Fraction],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[
    bool, tuple[int, ...] | None, tuple[tuple[Fraction, ...], tuple[int, ...]] | None
]:
    tested: set[tuple[Fraction, ...]] = set()
    trials: tuple[tuple[Fraction, ...], ...] = (
        tuple(first),
        tuple(second),
        tuple((a + b) / 2 for a, b in zip(first, second, strict=True)),
    )
    budget = sum(floors)
    best_risk = Fraction(0)
    bound: tuple[tuple[Fraction, ...], tuple[int, ...]] | None = None
    for _ in range(8):
        previous = budget
        for fixed in trials:
            if fixed in tested:
                continue
            tested.add(fixed)
            witness = _minimum_one_chart_profile(fixed, floors, target, allowance)
            if witness is None:
                return True, None, None
            risk_first = sum(
                (cost / n for cost, n in zip(first, witness, strict=True)), Fraction(0)
            )
            risk_second = sum(
                (cost / n for cost, n in zip(second, witness, strict=True)), Fraction(0)
            )
            if max(risk_first, risk_second) <= target:
                return True, witness, None
            tied = _tied_endpoint_counts(fixed, first, second, floors, witness, target)
            if tied is not None:
                return True, tuple(tied), None
            total = sum(witness)
            mixture_risk = sum(
                (cost / n for cost, n in zip(fixed, witness, strict=True)), Fraction(0)
            )
            if total >= budget and (
                bound is None or total > budget or mixture_risk > best_risk
            ):
                budget = total
                best_risk = mixture_risk
                bound = fixed, witness
        if allowance <= 512 or budget == previous:
            break
        # A newly certified integer lower bound is a better reference than a loose cap.
        trials = _endpoint_mixture_candidates(first, second, floors, budget)
    return False, None, bound


def _minimum_restricted_two_face_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    support: Sequence[int],
) -> tuple[int, ...] | None:
    first, second = support
    selected = minimum_two_face_robust_counts(
        [(row[first], row[second]) for row in profiles],
        (floors[first], floors[second]),
        target,
        maximum_total=floors[first] + floors[second] + allowance,
    )
    if selected is None:
        return None
    counts = list(floors)
    counts[first], counts[second] = selected
    return tuple(counts)


def _minimum_endpoint_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    before, after = profiles
    if all(a <= b for a, b in zip(before, after, strict=True)):
        profiles = (after,)
    elif all(b <= a for a, b in zip(before, after, strict=True)):
        profiles = (before,)
    if len(profiles) == 1:
        return _minimum_one_chart_profile(profiles[0], floors, target, allowance)
    support = [i for i in range(len(floors)) if any(row[i] for row in profiles)]
    if len(support) == 2:
        return _minimum_restricted_two_face_counts(
            profiles, floors, target, allowance, support
        )
    if len(profiles) == 2:
        resolved, certified, bound = _try_endpoint_certificates(
            before, after, floors, target, allowance
        )
        if resolved:
            return certified
        if bound is not None:
            fixed, witness = bound

            budget = sum(witness)

            def solve(raised: list[int], remaining: int) -> tuple[int, ...] | None:
                start = sum(raised)
                low, high = max(start, budget), start + remaining

                def at(total: int) -> list[int] | None:
                    optimum = list(minimum_marginal_allocation(fixed, raised, total))
                    return _mixture_slice_counts(
                        fixed, (before, after), raised, optimum, target
                    )

                counts = at(high)
                if counts is None:
                    return None
                while low < high:
                    middle = (low + high) // 2
                    candidate = at(middle)
                    if candidate is None:
                        low = middle + 1
                    else:
                        counts, high = candidate, middle
                return tuple(counts)

            def feasible_at(cap: int) -> tuple[int, ...] | None:
                counts = (
                    list(witness)
                    if cap == sum(witness)
                    else list(minimum_marginal_allocation(fixed, floors, cap))
                )
                neighbor = _endpoint_transfer_counts(
                    before, after, floors, counts, target
                )
                return None if neighbor is None else tuple(neighbor)

            tangent_reference = minimum_marginal_allocation(
                fixed, floors, max(sum(floors), budget - 1)
            )
            return _minimum_counts_near_mixture_bound(
                fixed,
                (before, after),
                tangent_reference,
                floors,
                witness,
                target,
                allowance,
                solve,
                feasible_at,
            )
    return minimum_bounded_robust_counts(
        profiles, floors, (target,) * len(profiles), allowance
    )


def _shares_only_one_face(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    shared: int,
) -> bool:
    _, binding = _fold_unary_profiles(profiles, floors, (target,) * len(profiles))
    occurrences = Counter(
        i for row, _ in binding for i, cost in enumerate(row) if cost and i != shared
    )
    return all(count == 1 for count in occurrences.values())


def minimum_shared_chart_box_counts(
    coefficients: Sequence[Sequence[int | Fraction]],
    floors: Sequence[int],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
    target: int | Fraction,
    allowance: int,
    *,
    shared: int,
) -> tuple[int, ...] | None:
    """Reduce fixed, two-chart, and unrestricted weights to robust target budgets."""
    if not (len(coefficients) == len(lower) == len(upper)):
        raise ValueError("Provide one pair of probability bounds per evaluation chart.")
    if type(allowance) is not int or allowance < 0:
        raise ValueError("The allowance must be a nonnegative integer.")
    if type(shared) is not int or not 0 <= shared < len(floors):
        raise ValueError("shared must index a fitted face.")
    rows = [tuple(map(_rational, row)) for row in coefficients]
    goal = _rational(target)
    if goal < 0:
        raise ValueError("The target must be nonnegative.")
    _validate_profiles(rows, floors, (Fraction(1),) * len(rows))
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("The chart intervals must admit a probability vector.")
    if not goal:
        available = 1 - sum(lo, Fraction(0))
        possible = (
            row for row, a, b in zip(rows, lo, hi, strict=True) if min(b, a + available)
        )
        return None if any(any(row) for row in possible) else tuple(floors)
    fixed = lo if sum(lo) == 1 else hi if sum(hi) == 1 else None
    variable = [i for i, (a, b) in enumerate(zip(lo, hi, strict=True)) if a < b]
    if fixed is None and len(variable) == 1:
        i = variable[0]
        mass = lo[i] + 1 - sum(lo, Fraction(0))
        fixed = (*lo[:i], mass, *lo[i + 1 :])
    if fixed is not None:
        costs = [
            sum(
                (weight * row[i] for weight, row in zip(fixed, rows, strict=True)),
                Fraction(0),
            )
            for i in range(len(floors))
        ]
        return _minimum_one_chart_profile(costs, floors, goal, allowance)
    active = [i for i, cap in enumerate(hi) if cap]
    profiles = [rows[i] for i in active]
    unrestricted = not any(lo) and all(cap in (0, 1) for cap in hi)
    if unrestricted:
        profiles = list(dict.fromkeys(profiles))
        if len(profiles) == 2 and not _shares_only_one_face(
            profiles, floors, goal, shared
        ):
            return _minimum_endpoint_counts(profiles, floors, goal, allowance)
        return minimum_capped_shared_face_robust_counts(
            profiles,
            floors,
            (goal,) * len(profiles),
            shared,
            sum(floors) + allowance,
        )
    if len(active) == 2:
        first, second = active
        endpoints = (max(lo[first], 1 - hi[second]), min(hi[first], 1 - lo[second]))
        constraints = [
            tuple(
                w * a + (1 - w) * b
                for a, b in zip(rows[first], rows[second], strict=True)
            )
            for w in endpoints
        ]
        return _minimum_endpoint_counts(constraints, floors, goal, allowance)
    raise ValueError(
        "Overlap requires fixed weights, two active charts, or unrestricted weights."
    )


_ChartProfile = Sequence[tuple[int, Fraction]]
_SharedChartBlocks = tuple[_ChartProfile, Sequence[_ChartProfile]]


def _symmetric_shared_chart_support(
    profiles: Sequence[_ChartProfile], floors: Sequence[int]
) -> _SharedChartBlocks | None:
    if len(profiles) < 3 or any(len(profile) < 2 for profile in profiles):
        return None
    charts = [dict(profile) for profile in profiles]
    shared = set(charts[0]).intersection(*charts[1:])
    if not shared:
        return None
    common = tuple((i, cost) for i, cost in profiles[0] if i in shared)
    if any(chart[i] != cost for chart in charts[1:] for i, cost in common):
        return None
    private = [
        sorted(
            ((i, cost) for i, cost in profile if i not in shared),
            key=lambda entry: (entry[1], floors[entry[0]]),
        )
        for profile in profiles
    ]
    template = [(cost, floors[i]) for i, cost in private[0]]
    seen: set[int] = set()
    for group in private:
        indices = {i for i, _ in group}
        if (
            not template
            or not seen.isdisjoint(indices)
            or [(cost, floors[i]) for i, cost in group] != template
        ):
            return None
        seen.update(indices)
    return common, private


def _minimum_symmetric_shared_chart_counts(
    support: _SharedChartBlocks,
    floors: Sequence[int],
    lower: Fraction,
    upper: Fraction,
    target: Fraction,
    allowance: int,
) -> list[int] | None:
    common, private = support
    floor_risk = sum(
        (cost / floors[i] for i, cost in (*common, *private[0])), Fraction(0)
    )
    if floor_risk <= target:
        return list(floors)
    size = len(private)
    common_costs, private_costs = (
        [cost for _, cost in group] for group in (common, private[0])
    )
    common_floors, private_floors = (
        [floors[i] for i, _ in group] for group in (common, private[0])
    )
    shared_minimum, private_minimum = sum(common_floors), sum(private_floors)
    minimum = shared_minimum + size * private_minimum
    balanced = ceil((sum(common_costs) + sum(private_costs)) / target)
    maximum = min(
        minimum + allowance,
        sum(max(floor, balanced) for floor in common_floors)
        + size * sum(max(floor, balanced) for floor in private_floors),
    )

    def count_solver(
        total: int, minima: list[int], costs: list[Fraction]
    ) -> tuple[int, ...]:
        return minimum_marginal_allocation(costs, minima, total)

    @lru_cache(maxsize=256)
    def block_risk(subtotal: int, *, shared: bool) -> Fraction:
        costs, minima = (
            (common_costs, common_floors) if shared else (private_costs, private_floors)
        )
        if len(costs) == 1:
            return costs[0] / subtotal
        counts = count_solver(subtotal, minima, costs)
        return sum(
            (cost / count for cost, count in zip(costs, counts, strict=True)),
            Fraction(0),
        )

    def optimum(total: int) -> tuple[Fraction, int]:
        def for_residue(residue: int) -> tuple[Fraction, int]:
            first = shared_minimum + residue
            smaller, raised = divmod(total - first, size)
            mass = min((size - raised) * upper, 1 - raised * lower)

            def risk(
                step: int,
                first: int = first,
                smaller: int = smaller,
                mass: Fraction = mass,
            ) -> Fraction:
                count = smaller - step
                return (
                    block_risk(first + step * size, shared=True)
                    + mass * block_risk(count, shared=False)
                    + (1 - mass) * block_risk(count + 1, shared=False)
                )

            # With the residue fixed, the mixture weights stay fixed
            # and each optimal block score is discretely convex.
            last = smaller - private_minimum
            step = _first_true(0, last, lambda k: risk(k) <= risk(k + 1))
            return risk(step), first + step * size

        return min(
            for_residue(residue) for residue in range(min(size, total - minimum + 1))
        )

    initial = min(maximum, minimum + 1)
    if initial < maximum and optimum(initial)[0] > target:
        uniform = dict(common)
        uniform.update((i, cost / size) for group in private for i, cost in group)
        lower_floors = [floors[i] for i in uniform]
        necessary = _minimum_one_chart_profile(
            list(uniform.values()), lower_floors, target, maximum - minimum
        )
        if necessary is None:
            return None
        initial = max(initial, sum(necessary))
    first = last = initial
    step = 1
    while optimum(last)[0] > target:
        if last == maximum:
            return None
        first, last = last + 1, min(maximum, last + step)
        step *= 2
    total = _first_true(first, last, lambda n: optimum(n)[0] <= target)
    _, shared = optimum(total)
    smaller, raised = divmod(total - shared, size)
    counts = list(floors)
    common_plan = count_solver(shared, common_floors, common_costs)
    plans = [
        count_solver(smaller + k, private_floors, private_costs)
        for k in range(1 + bool(raised))
    ]
    private_plans = [plans[i < raised] for i in range(size)]
    for group, plan in zip(
        (common, *private), (common_plan, *private_plans), strict=True
    ):
        for (face, _), count in zip(group, plan, strict=True):
            counts[face] = count
    return counts


def _separating_chart_weights(
    risks: Sequence[Fraction], lower: Sequence[Fraction], upper: Sequence[Fraction]
) -> tuple[Fraction, ...]:
    weights = list(lower)
    remaining = 1 - sum(lower, Fraction(0))
    for chart in sorted(range(len(risks)), key=risks.__getitem__, reverse=True):
        added = min(remaining, upper[chart] - lower[chart])
        weights[chart] += added
        remaining -= added
        if not remaining:
            break
    return tuple(weights)


def _binding_profile_components(
    profiles: Sequence[Sequence[Fraction]],
) -> Iterator[tuple[list[int], list[tuple[Fraction, ...]]]]:
    parents: dict[int, int] = {}

    def root(i: int) -> int:
        parents.setdefault(i, i)
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    sparse = [
        {i: cost for i, cost in enumerate(profile) if cost} for profile in profiles
    ]
    for row in sparse:
        first = next(iter(row))
        for i in row:
            parents[root(i)] = root(first)
    linked: dict[int, list[dict[int, Fraction]]] = defaultdict(list)
    for row in sparse:
        linked[root(next(iter(row)))].append(row)
    for rows in linked.values():
        faces = sorted(set().union(*rows))
        yield faces, [tuple(row.get(i, Fraction(0)) for i in faces) for row in rows]


def _minimum_binding_component_counts(
    active: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    if len(active) == 1:
        return _minimum_one_chart_profile(active[0], floors, target, allowance)
    if len(active) == 2:
        return _minimum_endpoint_counts(active, floors, target, allowance)
    occurrences = Counter(i for row in active for i, cost in enumerate(row) if cost)
    support = sorted(occurrences)
    if len(support) == 2:
        return _minimum_restricted_two_face_counts(
            active, floors, target, allowance, support
        )
    shared = [i for i, count in occurrences.items() if count > 1]
    targets = (target,) * len(active)
    if len(shared) <= 1:
        return minimum_capped_shared_face_robust_counts(
            active, floors, targets, shared[0] if shared else 0, sum(floors) + allowance
        )
    return minimum_bounded_robust_counts(active, floors, targets, allowance)


def _minimum_separated_profile_counts(
    profiles: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    targets = (target,) * len(profiles)
    raised, binding = _fold_unary_profiles(profiles, floors, targets)
    allowance -= sum(raised) - sum(floors)
    if allowance < 0:
        return None
    active = [row for row, _ in binding]
    if not active:
        return tuple(raised)
    for faces, component in _binding_profile_components(active):
        local_floors = [raised[i] for i in faces]
        counts = _minimum_binding_component_counts(
            component, local_floors, target, allowance
        )
        if counts is None:
            return None
        allowance -= sum(counts) - sum(local_floors)
        for i, count in zip(faces, counts, strict=True):
            raised[i] = count
    return tuple(raised)


_ChartMassCurve = tuple[list[Fraction], list[Fraction], list[Fraction]]


class _ChartMassCurveData(NamedTuple):
    curve: _ChartMassCurve
    origin: Fraction


class _ChartFamilyKnot(NamedTuple):
    mass: Fraction
    reflected: bool

    def first_mass(self, available: Fraction) -> Fraction:
        return available - self.mass if self.reflected else self.mass

    def coordinates(self, available: Fraction) -> tuple[Fraction, Fraction]:
        complement = available - self.mass
        return (complement, self.mass) if self.reflected else (self.mass, complement)


class _ChartFamilyCurves(NamedTuple):
    directions: tuple[tuple[Fraction, ...], tuple[Fraction, ...]]
    first: _ChartMassCurve
    second: _ChartMassCurve
    available: Fraction
    knots: list[_ChartFamilyKnot]
    references: tuple[tuple[Fraction, ...], tuple[Fraction, ...]] | None = None
    unshifted: tuple[_ChartMassCurve, _ChartMassCurve, Fraction] | None = None


def _chart_family_starting_sum(
    terms: Iterable[Fraction], check: bool, *, group_budget: int | None = None
) -> Fraction | None:
    if not check:
        return sum(terms, Fraction(0))
    # Combine equal denominators before measuring growth so their
    # numerators can cancel without building any long rational prefix.
    grouped: dict[int, int] = {}
    for term in terms:
        denominator = term.denominator
        previous = grouped.get(denominator)
        if previous is None:
            if group_budget is not None:
                group_budget -= denominator.bit_length()
                if group_budget < 0:
                    return None
            previous = 0
        grouped[denominator] = previous + term.numerator
    limit = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(
        (denominator.bit_length() for denominator in grouped), default=0
    )
    entries = [(denominator, Fraction(numerator, denominator)) for denominator, numerator in grouped.items() if numerator]
    values = [value for _, value in entries]
    if group_budget is None and len(values) <= _CHART_FAMILY_UNGUARDED_CHARTS:
        combined = sum(values, Fraction(0))
        return combined if combined.denominator.bit_length() <= limit else None

    by_input_denominator = [value for _, value in sorted(entries)]
    for order in (by_input_denominator, sorted(values, key=lambda value: value.denominator), values):
        total = Fraction(0)
        for value in order:
            total += value
            if total.denominator.bit_length() > limit:
                break
        else:
            return total
    return None


def _common_chart_family_scale(charts: Sequence[tuple[Fraction, Fraction, Fraction]]) -> Fraction:
    # Coefficients from float inputs have a shared binary grid. Use its
    # primitive integer scales for the budget, keeping chart risks in
    # their original units when evaluating the resulting curve.
    denominators = [scale.denominator.bit_length() for scale, _, _ in charts]
    # Near-equal denominator lengths can admit a common grid about
    # twice as wide without increasing the primitive representation.
    aggregate = 2 * sum(denominators) // len(denominators) - 1
    limit = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(max(denominators), aggregate)
    grid = 1
    for scale, _, _ in charts:
        grid = lcm(grid, scale.denominator)
        if grid.bit_length() > limit:
            return Fraction(1)
    divisor = 0
    for scale, _, _ in charts:
        divisor = gcd(divisor, scale.numerator)
        if divisor == 1:
            break
    return Fraction(divisor, grid)


def _chart_family_rescaling_fits(charts: Sequence[tuple[Fraction, Fraction, Fraction]], unit: Fraction) -> bool:
    unit_denominator = unit.denominator.bit_length()
    if unit_denominator <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
        return True
    unit_numerator = unit.numerator.bit_length()
    growth = 0
    for scale, floor, capacity in charts:
        if floor or capacity:
            numerator = scale.numerator.bit_length()
            denominator = scale.denominator.bit_length()
            # Primitive scales are integers equal to the product of
            # scale.numerator / unit.numerator and unit.denominator / scale.denominator.
            projected = numerator - unit_numerator + 1 + unit_denominator - denominator + 1
            growth += projected - numerator - denominator - _CHART_FAMILY_DENOMINATOR_GROWTH_BITS
    return growth <= 0


def _chart_family_moment_factors_fit(
    changes: Sequence[tuple[Fraction, Fraction]], mass_bits: int, shared_credit: tuple[int, int]
) -> bool:
    # The exact moment denominator divides the product of the capacity
    # and scale grids, even when individual moments cancel some factors.
    scale_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(scale.denominator.bit_length() for scale, _ in changes)
    mass_grid = scale_grid = 1
    for scale, capacity in changes:
        mass_grid = lcm(mass_grid, capacity.denominator)
        scale_grid = lcm(scale_grid, scale.denominator)
        if not _chart_family_denominator_fits(mass_grid, mass_bits, shared_credit) or scale_grid.bit_length() > scale_bits:
            return False
    return True


def _chart_zero_capacity_grid(denominators: Sequence[int]) -> int:
    limit = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(map(int.bit_length, denominators), default=1)
    grid = 1
    for denominator in denominators:
        grid = lcm(grid, denominator)
        if grid.bit_length() > limit:
            return 1
    return grid


def _chart_family_capacity_budget(
    changes: Sequence[tuple[Fraction, Fraction]], zero_grid: int
) -> tuple[int, tuple[int, int]]:
    mass_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(capacity.denominator.bit_length() for _, capacity in changes)
    if zero_grid == 1:
        return mass_bits, (1, 0)
    shared = 1
    for _, capacity in changes:
        shared = lcm(shared, gcd(zero_grid, capacity.denominator))
    if shared == 1:
        return mass_bits, (1, 0)
    # Compare growth with the shared factors canceled, retaining
    # the original grid's rounding at the bit-length boundary.
    limit = (1 << (zero_grid.bit_length() + _CHART_FAMILY_DENOMINATOR_GROWTH_BITS)) - 1
    return mass_bits, (shared, limit // zero_grid)


def _chart_family_denominator_fits(denominator: int, bits: int, shared_credit: tuple[int, int]) -> bool:
    if denominator.bit_length() <= bits:
        return True
    shared, limit = shared_credit
    return limit > 0 and denominator // gcd(denominator, shared) <= limit


def _check_widened_chart_prefix(denominator: int, local_bits: int, terms: int) -> None:
    bits = denominator.bit_length()
    if bits > local_bits and terms * bits > _CHART_FAMILY_PREFIX_BIT_BUDGET:
        raise _ChartFamilyArithmeticLimit("the widened chart prefix exceeds the probe budget")


def _chart_family_shifted_masses(masses: Iterable[Fraction], floor: Fraction) -> list[Fraction] | None:
    remaining = _CHART_FAMILY_PREFIX_BIT_BUDGET
    shifted = []
    for mass in masses:
        absolute = mass + floor
        remaining -= absolute.denominator.bit_length()
        if remaining < 0:
            return None
        shifted.append(absolute)
    return shifted


def _chart_family_added_mass_bits(absolute: Fraction, floor: Fraction, bits: int, floor_bits: int) -> int:
    # The floor denominator divides lcm(den(absolute), den(absolute-floor)).
    # With at most half the floor width, the added-width charge is zero.
    if 2 * bits <= floor_bits:
        return 0
    absolute_den, floor_den = absolute.denominator, floor.denominator
    absolute_dyadic = not absolute_den & (absolute_den - 1)
    floor_dyadic = not floor_den & (floor_den - 1)
    if (absolute_dyadic and floor_den & 1) or (floor_dyadic and absolute_den & 1):
        # Coprime input denominators survive subtraction in full.
        return 0
    if absolute_dyadic and floor_dyadic:
        common_bits = max(bits, floor_bits)
        numerator = (absolute.numerator << (common_bits - bits)) - (floor.numerator << (common_bits - floor_bits))
        # On this grid, reducing the difference removes its trailing zeros.
        added_bits = max(1, common_bits + 1 - (numerator & -numerator).bit_length()) if numerator else 1
    elif absolute_den == floor_den:
        numerator = absolute.numerator - floor.numerator
        added_bits = (absolute_den // gcd(numerator, absolute_den)).bit_length()
    else:
        added_bits = (absolute - floor).denominator.bit_length()
    return max(0, bits - added_bits)


class _ChartAbsoluteBracket(NamedTuple):
    masses: tuple[Fraction, ...]
    canceled: bool
    probe: int | None
    charged_predecessor: bool


def _chart_family_absolute_bracket(
    prefixes: Iterator[Fraction], minimum: Fraction, mass_bits: int | None, narrow_bits: int, probe: int | None,
    scan: int,
) -> _ChartAbsoluteBracket | None:
    previous = None
    canceled = charged_predecessor = False
    for mass in prefixes:
        if mass >= minimum:
            if previous is not None and mass != minimum:
                return _ChartAbsoluteBracket((previous, mass), canceled, probe, charged_predecessor)
            return _ChartAbsoluteBracket((mass,), canceled, probe, False)
        bits = mass.denominator.bit_length()
        if mass_bits is not None and bits > mass_bits:
            return None
        scan -= bits
        if scan < 0:
            raise _ChartFamilyClippedScanLimit
        charged_predecessor = False
        if probe is not None and not canceled:
            probe -= bits
            if probe < 0:
                return None
            charged_predecessor = True
        canceled = canceled or bits < narrow_bits
        previous = mass
    assert previous is not None
    return _ChartAbsoluteBracket((previous,), canceled, probe, charged_predecessor)


def _chart_family_absolute_grid_fits(
    floor: Fraction, changes: Sequence[tuple[Fraction, Fraction]], mass_bits: int | None
) -> bool:
    if mass_bits is None:
        return True
    grid = floor.denominator
    if grid.bit_length() > mass_bits:
        return False
    for denominator in dict.fromkeys(capacity.denominator for _, capacity in changes):
        grid = lcm(grid, denominator)
        if grid.bit_length() > mass_bits:
            return False
    return True


def _chart_family_absolute_masses(
    changes: Sequence[tuple[Fraction, Fraction]],
    floor: Fraction,
    mass_bits: int | None,
    *,
    late_cancellation: bool,
    require_cancellation: bool = False,
    minimum_absolute: Fraction | None = None,
    terminal: Fraction | None = None,
) -> list[Fraction] | None:
    remaining = _CHART_FAMILY_PREFIX_BIT_BUDGET
    probe = _CHART_FAMILY_CANCELLATION_BIT_BUDGET if late_cancellation else None
    floor_bits = floor.denominator.bit_length()
    narrow_bits = floor_bits - _CHART_FAMILY_DENOMINATOR_GROWTH_BITS
    if require_cancellation and minimum_absolute is not None:
        # A narrow terminal mass already certifies cancellation. Without
        # it, retain the original bounded early search for a narrowing.
        if terminal is not None and terminal.denominator.bit_length() < narrow_bits:
            if terminal <= minimum_absolute and _chart_family_absolute_grid_fits(floor, changes, mass_bits):
                # Only this endpoint can enter the feasible curve. The
                # common grid already bounds every omitted denominator.
                bits = terminal.denominator.bit_length()
                added = _chart_family_added_mass_bits(terminal, floor, bits, floor_bits)
                return [terminal] if added <= remaining else None
        elif not _chart_family_mass_prefix_cancels(floor, changes, mass_bits):
            return None
    canceled = charged_predecessor = False
    prefixes: Iterator[Fraction] = accumulate((capacity for _, capacity in changes), initial=floor)
    if minimum_absolute is not None:
        leading = _chart_family_absolute_bracket(
            prefixes, minimum_absolute, mass_bits, narrow_bits, probe, _CHART_FAMILY_CLIPPED_SCAN_BIT_BUDGET
        )
        if leading is None:
            return None
        bracket, canceled, probe, charged_predecessor = leading
        prefixes = chain(bracket, prefixes)
    shifted: list[Fraction] = []
    for absolute in prefixes:
        bits = absolute.denominator.bit_length()
        if mass_bits is not None and bits > mass_bits:
            return None
        if charged_predecessor and not shifted:
            # The bracket already paid the cancellation probe for this knot.
            pass
        elif probe is not None and not canceled:
            probe -= bits
            if probe < 0:
                return None
        else:
            remaining -= _chart_family_added_mass_bits(absolute, floor, bits, floor_bits)
            if remaining < 0:
                return None
        canceled = canceled or bits < narrow_bits
        shifted.append(absolute)
    return shifted if canceled or not (require_cancellation or late_cancellation) else None


def _chart_family_mass_curve(
    charts: Sequence[tuple[Fraction, Fraction, Fraction]], check_start: bool, check_growth: bool, zero_grid: int = 1
) -> _ChartMassCurve | None:
    data = _chart_family_mass_curve_data(charts, check_start, check_growth, zero_grid)
    return None if data is None else data.curve


def _chart_family_mass_curve_data(
    charts: Sequence[tuple[Fraction, Fraction, Fraction]],
    check_start: bool,
    check_growth: bool,
    zero_grid: int,
    *,
    minimum_absolute: Fraction | None = None,
) -> _ChartMassCurveData | None:
    wide_floor = any(lo.denominator.bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS for _, lo, _ in charts)
    if wide_floor:
        absolute = _chart_family_fixed_prefix_curve(
            charts, check_start, check_growth, require_cancellation=True, minimum_absolute=minimum_absolute
        )
        if absolute is not None:
            return absolute
    try:
        curve = _chart_family_optional_curve(charts, check_start, check_growth, zero_grid)
    except _ChartFamilyArithmeticLimit:
        if wide_floor and check_growth:
            absolute = _chart_family_fixed_prefix_curve(
                charts, check_start, check_growth, late_cancellation=True, minimum_absolute=minimum_absolute
            )
            if absolute is not None:
                return absolute
        raise
    if curve is not None:
        return _ChartMassCurveData(curve, Fraction(0))
    if not check_growth:
        return None
    absolute = _chart_family_fixed_prefix_curve(charts, check_start, check_growth, minimum_absolute=minimum_absolute)
    if absolute is None and wide_floor:
        return _chart_family_fixed_prefix_curve(
            charts, check_start, check_growth, late_cancellation=True, minimum_absolute=minimum_absolute
        )
    return absolute


def _chart_family_fixed_prefix_curve(
    charts: Sequence[tuple[Fraction, Fraction, Fraction]],
    check_start: bool,
    check_growth: bool,
    *,
    require_cancellation: bool = False,
    late_cancellation: bool = False,
    minimum_absolute: Fraction | None = None,
) -> _ChartMassCurveData | None:
    mass = _chart_family_starting_sum((lo for _, lo, _ in charts if lo), check_start)
    if mass is None:
        return None
    changes = [(scale, capacity) for scale, _, capacity in sorted(charts, reverse=True) if capacity]
    check_prefixes = check_growth and len(changes) > _CHART_FAMILY_UNGUARDED_CHARTS
    mass_bits = None
    if check_prefixes:
        mass_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(
            mass.denominator.bit_length(), max(capacity.denominator.bit_length() for _, capacity in changes)
        )
    terminal = None
    if require_cancellation:
        if minimum_absolute is None:
            if not _chart_family_mass_prefix_cancels(mass, changes, mass_bits):
                return None
        else:
            terminal = _chart_family_starting_sum(
                chain((mass,), (capacity for _, capacity in changes)), True,
                group_budget=_CHART_FAMILY_PREFIX_BIT_BUDGET,
            )
    if late_cancellation and not _chart_family_mass_has_shared_grid(mass.denominator, changes):
        return None
    try:
        masses = _chart_family_absolute_masses(
            changes, mass, mass_bits, late_cancellation=late_cancellation,
            require_cancellation=require_cancellation, minimum_absolute=minimum_absolute, terminal=terminal,
        )
    except _ChartFamilyClippedScanLimit:
        # If trimming is too expensive, the original added-width budget
        # can still admit an untrimmed curve on a grid already in the inputs.
        if require_cancellation and not _chart_family_mass_prefix_cancels(mass, changes, mass_bits):
            return None
        masses = _chart_family_absolute_masses(
            changes, mass, mass_bits, late_cancellation=late_cancellation, require_cancellation=require_cancellation,
        )
    if masses is None:
        return None
    moment = _chart_family_starting_sum((scale * lo for scale, lo, _ in charts if lo), check_start)
    if moment is None:
        return None
    gains = [scale * capacity for scale, capacity in changes]
    if check_prefixes:
        gain_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(gain.denominator.bit_length() for gain in gains)
        moment_bits = max(moment.denominator.bit_length() + _CHART_FAMILY_DENOMINATOR_GROWTH_BITS, gain_bits)
    start = len(changes) + 1 - len(masses)
    moments = [moment] if start == 0 else []
    for index, gain in enumerate(gains, start=1):
        moment += gain
        if check_prefixes:
            if moment.denominator.bit_length() > moment_bits:
                return None
            _check_widened_chart_prefix(moment.denominator, gain_bits, len(changes))
        if index >= start:
            moments.append(moment)
    return _ChartMassCurveData((masses, moments, [scale for scale, _ in changes[start:]]), mass)


def _chart_family_mass_has_shared_grid(denominator: int, changes: Sequence[tuple[Fraction, Fraction]]) -> bool:
    shared = 1
    for _, capacity in changes:
        shared = lcm(shared, gcd(denominator, capacity.denominator))
        if shared.bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
            return True
    return False


def _chart_family_mass_prefix_cancels(
    mass: Fraction, changes: Sequence[tuple[Fraction, Fraction]], mass_bits: int | None
) -> bool:
    denominator = mass.denominator
    if not _chart_family_mass_has_shared_grid(denominator, changes):
        return False
    floor = mass
    floor_bits = denominator.bit_length()
    limit = floor_bits - _CHART_FAMILY_DENOMINATOR_GROWTH_BITS
    remaining = _CHART_FAMILY_PREFIX_BIT_BUDGET - floor_bits + 1
    if remaining < 0:
        return False
    for _, capacity in changes:
        mass += capacity
        bits = mass.denominator.bit_length()
        remaining -= _chart_family_added_mass_bits(mass, floor, bits, floor_bits)
        if remaining < 0:
            return False
        if mass_bits is not None and bits > mass_bits:
            return False
        if bits < limit:
            return True
    return False


def _chart_family_optional_curve(
    charts: Sequence[tuple[Fraction, Fraction, Fraction]], check_start: bool, check_growth: bool, zero_grid: int
) -> _ChartMassCurve | None:
    changes = [(scale, capacity) for scale, _, capacity in sorted(charts, reverse=True) if capacity]
    budget = _chart_family_capacity_budget(changes, zero_grid) if check_growth and len(changes) > _CHART_FAMILY_UNGUARDED_CHARTS else None
    masses = [Fraction(0)]
    mass = masses[0]
    for _, capacity in changes:
        mass += capacity
        if budget is not None:
            _check_widened_chart_prefix(mass.denominator, budget[0], len(changes))
            if not _chart_family_denominator_fits(mass.denominator, *budget):
                return None
        # Keep validating a wide grid without retaining its prefixes until
        # the weighted moments have passed their independent check.
        if masses:
            if budget is not None and len(changes) * mass.denominator.bit_length() > _CHART_FAMILY_PREFIX_BIT_BUDGET:
                masses.clear()
            else:
                masses.append(mass)
    slopes = [scale for scale, _ in changes]
    moment = _chart_family_starting_sum((scale * lo for scale, lo, _ in charts if lo), check_start)
    if moment is not None:
        raw = _chart_family_curve_moments(changes, moment, budget)
        if raw is not None:
            if not masses:
                masses = list(accumulate((capacity for _, capacity in changes), initial=Fraction(0)))
            return masses, raw, slopes
    # A tiny common scale can make ordinary coefficients much larger.
    # Keep the input units whenever the guarded curve already fits.
    unit = _common_chart_family_scale(charts)
    if unit == 1 or not _chart_family_rescaling_fits(charts, unit):
        return None
    if moment is None:
        moment = _chart_family_starting_sum((scale / unit * lo for scale, lo, _ in charts if lo), check_start)
    else:
        moment /= unit
    if moment is None:
        return None
    scaled = [(scale / unit, capacity) for scale, capacity in changes]
    if budget is None:
        moments = _chart_family_curve_moments(scaled, moment, None)
        if moments is not None:
            moments = [unit * value for value in moments]
    else:
        local_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(
            (scale * capacity).denominator.bit_length() for scale, capacity in changes
        )
        moments = _chart_family_curve_moments(scaled, moment, budget, restore=(unit, local_bits))
    if moments is None:
        return None
    if not masses:
        masses = list(accumulate((capacity for _, capacity in changes), initial=Fraction(0)))
    return masses, moments, slopes


def _chart_family_curve_moments(
    changes: Sequence[tuple[Fraction, Fraction]],
    moment: Fraction,
    budget: tuple[int, tuple[int, int]] | None,
    *,
    restore: tuple[Fraction, int] | None = None,
) -> list[Fraction] | None:
    def retained(value: Fraction, *, prefix: bool = True) -> Fraction:
        if restore is None:
            return value
        unit, original_bits = restore
        current = unit * value
        if prefix:
            _check_widened_chart_prefix(current.denominator, original_bits, len(changes))
        return current

    gains = [scale * capacity for scale, capacity in changes]
    fixed_wide = moment.denominator.bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS
    if budget is not None:
        mass_bits, shared_credit = budget
        moment_bits = _CHART_FAMILY_DENOMINATOR_GROWTH_BITS + max(gain.denominator.bit_length() for gain in gains)
        fixed_bits = max(moment.denominator.bit_length() + _CHART_FAMILY_DENOMINATOR_GROWTH_BITS, moment_bits)
        if fixed_wide and _chart_family_can_combine_moments(
            gains, moment.denominator, moment_bits, shared_credit
        ):
            combined = [retained(moment, prefix=False)]
            for gain in gains:
                moment += gain
                if moment.denominator.bit_length() > fixed_bits:
                    return None
                _check_widened_chart_prefix(moment.denominator, moment_bits, len(changes))
                combined.append(retained(moment))
            return combined
    else:
        combined = [moment]
        for gain in gains:
            moment += gain
            combined.append(moment)
        return combined
    combine_now = fixed_wide or restore is not None
    moments = [retained(moment, prefix=False) if combine_now else Fraction(0)]
    added_moment = Fraction(0)
    widened = False
    for gain in gains:
        added_moment += gain
        # Grid factors and the work required to retain a large prefix
        # are checked independently, even after widening.
        _check_widened_chart_prefix(added_moment.denominator, moment_bits, len(changes))
        if not widened and not _chart_family_denominator_fits(added_moment.denominator, moment_bits, shared_credit):
            if not _chart_family_moment_factors_fit(changes, mass_bits, shared_credit):
                return None
            widened = True
        # With a wide baseline, validate and retain each combined prefix
        # as it is formed. The optional sum is needed only for validation.
        current = moment + added_moment if combine_now else added_moment
        if combine_now:
            if current.denominator.bit_length() > fixed_bits:
                return None
            _check_widened_chart_prefix(current.denominator, moment_bits, len(changes))
        moments.append(retained(current))
    if combine_now or not moment:
        return moments
    combined = [moment]
    for value in moments[1:]:
        current = moment + value
        if current.denominator.bit_length() > fixed_bits:
            return None
        _check_widened_chart_prefix(current.denominator, moment_bits, len(changes))
        combined.append(current)
    return combined


def _chart_family_can_combine_moments(
    gains: Sequence[Fraction], baseline: int, bits: int, shared_credit: tuple[int, int]
) -> bool:
    # Every optional prefix denominator divides this grid. Validate
    # it before accumulating combined moments through cancellation.
    grid = 1
    for denominator in {gain.denominator for gain in gains}:
        grid = lcm(grid, denominator)
        if not _chart_family_denominator_fits(grid, bits, shared_credit):
            return False
    return gcd(baseline, grid).bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS


def _chart_family_moment(curve: _ChartMassCurve, mass: Fraction) -> Fraction:
    masses, moments, slopes = curve
    index = bisect_right(masses, mass) - 1
    if index == len(slopes):
        return moments[index]
    return moments[index] + slopes[index] * (mass - masses[index])


_CHART_FAMILY_DENOMINATOR_GROWTH_BITS = 256
_CHART_FAMILY_DENOMINATOR_WORK = 1 << 20
_CHART_FAMILY_UNGUARDED_CHARTS = 32
_CHART_FAMILY_PREFIX_BIT_BUDGET = 1 << 20
_CHART_FAMILY_CANCELLATION_BIT_BUDGET = 8 * _CHART_FAMILY_PREFIX_BIT_BUDGET
_CHART_FAMILY_CLIPPED_SCAN_BIT_BUDGET = 16 * _CHART_FAMILY_PREFIX_BIT_BUDGET
_CHART_FAMILY_FRONTIER_BIT_BUDGET = 8 << 20
_CHART_FAMILY_COMPACT_WORK_LIMIT = 16_384
_CHART_FAMILY_COMPACT_ARITHMETIC_BITS = 8 << 20
_CHART_FAMILY_PRECOMBINATION_BITS = 32 << 20
_CHART_FAMILY_GRID_COMPARISON_WORK = 1 << 30
_CHART_FAMILY_GRID_COMPLEMENT_BITS = 256
_CHART_FAMILY_GRID_REDUCTION_WORK = 1 << 22
_CHART_FAMILY_EXACT_CUT_STORAGE_BITS = 8 << 20


class _ChartFamilyArithmeticLimit(ArithmeticError):
    """A family curve exceeded the optional rational arithmetic budget."""


class _ChartFamilyClippedScanLimit(_ChartFamilyArithmeticLimit):
    pass


class _ChartFamilyExpansionLimit(_ChartFamilyArithmeticLimit):
    """The full frontier would require too many large coefficients."""

    def __init__(self, search: _ChartFamilyCurves | None = None) -> None:
        super().__init__("the expanded chart frontier exceeds the probe budget")
        self.search = search


def _chart_family_mandatory_mass(
    lower: Sequence[Fraction],
    first: Sequence[tuple[Fraction, Fraction, Fraction]],
    second: Sequence[tuple[Fraction, Fraction, Fraction]],
    zero: Sequence[Fraction],
    check: bool,
) -> Fraction | None:
    mass = _chart_family_starting_sum(lower, check)
    if mass is not None:
        return mass
    # The combined denominator can exceed a single budget even
    # when smaller exact sums fit. Preserve the independently
    # bounded sums and try either grouping with zero-risk floors.
    first_mass = _chart_family_starting_sum((lo for _, lo, _ in first), check)
    second_mass = _chart_family_starting_sum((lo for _, lo, _ in second), check)
    zero_mass = _chart_family_starting_sum(zero, check)
    if first_mass is not None and second_mass is not None and zero_mass is not None:
        return first_mass + second_mass + zero_mass
    for family, other_mass in ((first, second_mass), (second, first_mass)):
        if other_mass is not None:
            pooled = _chart_family_starting_sum(chain((lo for _, lo, _ in family), zero), check)
            if pooled is not None:
                return pooled + other_mass
    return None


def _chart_family_reflection_shift(
    curve: _ChartMassCurve,
    other: _ChartMassCurve,
    charts: Sequence[tuple[Fraction, Fraction, Fraction]],
    available: Fraction,
    check_start: bool,
) -> tuple[_ChartMassCurve, Fraction]:
    masses, moments, slopes = curve
    bits = available.denominator.bit_length()
    if masses[0] or len(masses) >= len(other[0]) or bits <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
        return curve, available
    floor = _chart_family_starting_sum((lo for _, lo, _ in charts if lo), check_start)
    if not floor:
        return curve, available
    floor_bits = floor.denominator.bit_length()
    shifted = available + floor
    savings = bits - shifted.denominator.bit_length()
    if savings <= 0 or floor_bits > _CHART_FAMILY_PREFIX_BIT_BUDGET:
        return curve, available

    # Count feasible reflections and keep the neighboring short-curve
    # knots needed to interpolate at the endpoints.
    other_masses = other[0]
    reflected_start = bisect_left(other_masses, available - masses[-1])
    reflected_end = bisect_right(other_masses, available)
    start = max(0, bisect_right(masses, available - other_masses[-1]) - 1)
    end = min(len(masses), bisect_left(masses, available - other_masses[0]) + 1)
    copied = end - start
    reflected = reflected_end - reflected_start
    # Ties may use the direct coordinate, with at most one tie per
    # retained short-curve knot.
    credit = savings * (reflected - min(copied, reflected))
    cost = floor_bits * copied
    if credit <= cost:
        return curve, available
    # With reduced denominators B and D, the reflected difference has
    # denominator at least B*D/gcd(B,D)**2 >= B/D. Its shifted denominator
    # is at most B'*D. Deduct the possible cancellation on the old grid.
    width = sum(other_masses[i].denominator.bit_length() for i in range(reflected_start, reflected_end))
    if credit - 2 * width <= cost:
        return curve, available

    retained = masses[start:end]
    # The denominator after adding the floor must contain at least its
    # denominator divided by the gcd with the input mass denominator.
    if sum(max(1, floor_bits - mass.denominator.bit_length()) for mass in retained) > _CHART_FAMILY_PREFIX_BIT_BUDGET:
        return curve, available
    shifted_masses = _chart_family_shifted_masses(retained, floor)
    if shifted_masses is None:
        return curve, available
    return (shifted_masses, moments[start:end], slopes[start : end - 1]), shifted



def _chart_family_twos(value: int) -> int:
    return (value & -value).bit_length() - 1


def _chart_family_knot_cofactors(
    first: int, second: int, work: int
) -> tuple[tuple[int, int] | None, int]:
    shift = min(_chart_family_twos(first), _chart_family_twos(second)) if not (first & 1 or second & 1) else 0
    left, right = (first >> shift, second >> shift) if shift else (first, second)
    if min(left.bit_length(), right.bit_length()) <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
        return (left, right), work
    common, work = _chart_family_grid_factor(left, right, work)
    if common is None or common == 1:
        return None, work
    return (left // common, right // common), work


def _chart_family_scale_numerator(numerator: int, multiplier: int) -> int:
    if not multiplier & (multiplier - 1):
        return numerator << (multiplier.bit_length() - 1)
    return numerator * multiplier


def _chart_family_scaling_fits(bits: int, multiplier: int) -> bool:
    return (
        not multiplier & (multiplier - 1)
        or bits * multiplier.bit_length() <= _CHART_FAMILY_GRID_REDUCTION_WORK
    )


def _chart_family_native_threshold(
    available: Fraction, native_den: int, divisor: int, numerator_multiplier: int
) -> tuple[int, bool] | None:
    # For a common native denominator D, compare the sum of numerators
    # with available * D. Use the smaller side of the probability interval
    # so a mass just below one does not require a wide quotient.
    numerator = available.numerator
    complement = numerator > available.denominator // 2
    if complement:
        numerator = available.denominator - numerator
    if not _chart_family_scaling_fits(numerator.bit_length(), numerator_multiplier):
        return None
    scaled = _chart_family_scale_numerator(numerator, numerator_multiplier)
    divisor_bits = divisor.bit_length()
    quotient_bits = scaled.bit_length() - divisor_bits + 1
    if quotient_bits > 0 and divisor_bits * quotient_bits > _CHART_FAMILY_GRID_REDUCTION_WORK:
        return None
    steps, remainder = divmod(scaled, divisor)
    if complement:
        steps = native_den - steps - bool(remainder)
    return steps, not remainder


def _chart_family_reflection_cofactors(
    available: int, native: int, work: int
) -> tuple[tuple[int, int] | None, int]:
    # The reduced cofactors give a common grid. Its width exceeds the
    # larger native grid by at most the width of the smaller cofactor.
    if available == native:
        return (1, 1), work
    factors, work = _chart_family_knot_cofactors(available, native, work)
    if factors is not None and min(factors[0].bit_length(), factors[1].bit_length()) <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
        return factors, work
    return None, work


def _chart_family_knots(
    first: Sequence[Fraction], second: Sequence[Fraction], available: Fraction, low: Fraction, high: Fraction
) -> list[_ChartFamilyKnot]:
    knots = [_ChartFamilyKnot(low, False)]
    if low == high:
        return knots

    # Merge the first grid forward and the second backward. Keep one
    # transient reflection for comparisons and native coordinates in knots.
    i, first_end = bisect_right(first, low), bisect_left(first, high)
    j, second_end = bisect_left(second, available - low) - 1, bisect_right(second, available - high)
    available_grid = available.denominator
    reflected_numerator = reflected_denominator = 0
    reflected_available = native_multiplier = 0
    reflected_index = -1
    native_grid = 0
    native_threshold = pending_threshold = None
    grids = 0, 0
    cofactors = None
    reduction_work = _CHART_FAMILY_GRID_REDUCTION_WORK
    while i < first_end and j >= second_end:
        direct, native = first[i], second[j]
        if native.denominator != native_grid:
            native_grid = native.denominator
            reflected_denominator = 0
            native_threshold = pending_threshold = None
            reflection, reduction_work = _chart_family_reflection_cofactors(
                available_grid, native_grid, reduction_work
            )
            if reflection is not None:
                native_multiplier, available_multiplier = reflection
                available_bits = max(available_grid.bit_length(), available.numerator.bit_length())
                if (
                    _chart_family_scaling_fits(native_grid.bit_length(), native_multiplier)
                    and _chart_family_scaling_fits(available_bits, available_multiplier)
                ):
                    reflected_denominator = _chart_family_scale_numerator(available_grid, available_multiplier)
                    reflected_available = _chart_family_scale_numerator(available.numerator, available_multiplier)
                else:
                    pending_threshold = reflection
        if pending_threshold is not None and direct.denominator == native_grid:
            native_threshold = _chart_family_native_threshold(available, native_grid, *pending_threshold)
            pending_threshold = None
        pair = direct.denominator, reflected_denominator
        if reflected_denominator and pair != grids:
            if pair[0] == pair[1]:
                cofactors = (1, 1)
            else:
                cofactors, reduction_work = _chart_family_knot_cofactors(pair[0], pair[1], reduction_work)
            grids = pair
        if native_threshold is not None and direct.denominator == native_grid:
            steps, exact = native_threshold
            total = direct.numerator + native.numerator
            tied = exact and total == steps
            before_or_equal = total <= steps
        else:
            # Skip the reflected numerator when the comparison needs the
            # original sum. This also bounds non-dyadic crossing products.
            if (
                reflected_denominator
                and cofactors is not None
                and _chart_family_scaling_fits(direct.numerator.bit_length(), cofactors[1])
                and _chart_family_scaling_fits(reflected_denominator.bit_length(), cofactors[0])
            ):
                if j != reflected_index:
                    reflected_numerator = reflected_available - _chart_family_scale_numerator(
                        native.numerator, native_multiplier
                    )
                    reflected_index = j
                left = _chart_family_scale_numerator(direct.numerator, cofactors[1])
                right = _chart_family_scale_numerator(reflected_numerator, cofactors[0])
                tied = left == right
                before_or_equal = tied or left < right
            else:
                native_sum = direct + native
                tied = native_sum == available
                before_or_equal = tied or native_sum < available
        if before_or_equal:
            knots.append(_ChartFamilyKnot(direct, False))
            if tied:
                j -= 1
            i += 1
        else:
            knots.append(_ChartFamilyKnot(second[j], True))
            j -= 1
    knots.extend(_ChartFamilyKnot(first[i], False) for i in range(i, first_end))
    knots.extend(_ChartFamilyKnot(second[j], True) for j in range(j, second_end - 1, -1))
    knots.append(_ChartFamilyKnot(high, False))
    return knots


def _chart_family_feasible_knots(
    first: _ChartMassCurve, second: _ChartMassCurve, available: Fraction
) -> list[_ChartFamilyKnot]:
    low = max(first[0][0], available - second[0][-1])
    high = min(first[0][-1], available - second[0][0])
    return _chart_family_knots(first[0], second[0], available, low, high)


def _chart_family_absolute_minimum(
    charts: Sequence[tuple[Fraction, Fraction, Fraction]],
    other: Sequence[tuple[Fraction, Fraction, Fraction]],
    zero: Sequence[Fraction],
) -> Fraction | None:
    if not any(lo.denominator.bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS for _, lo, _ in charts):
        return None
    # This hint is optional. Bound the grouped input and intermediate
    # denominators even when only a few distinct grids are present.
    other_masses = (mass for _, lo, capacity in other for mass in (lo, capacity) if mass)
    unavailable = _chart_family_starting_sum(
        chain(zero, other_masses), True, group_budget=_CHART_FAMILY_PREFIX_BIT_BUDGET
    )
    if unavailable is None:
        return None
    # When both families saturate all their upper bounds, retaining the
    # final mass is enough even if this minimum lies beyond that endpoint.
    minimum = 1 - unavailable
    if minimum.denominator.bit_length() > _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
        return None
    return minimum


def _two_chart_family_frontier(
    rows: Sequence[Sequence[Fraction]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    *,
    check_growth: bool = True,
) -> tuple[tuple[Fraction, ...], ...] | None:
    families: dict[tuple[Fraction, ...], list[tuple[Fraction, Fraction, Fraction]]] = {}
    reference_rows = []
    zero = []
    zero_denominators = []
    scales = [next((cost for cost in row if cost), Fraction(0)) for row in rows]
    charts = [(scale, lo, hi - lo) for scale, lo, hi in zip(scales, lower, upper, strict=True)]
    for row, chart in zip(rows, charts, strict=True):
        scale, _, _ = chart
        if not scale:
            zero.append(chart[1])
            zero_denominators.append(chart[2].denominator)
            continue
        direction = tuple(c / scale for c in row)
        if direction not in families:
            reference_rows.append(tuple(row))
        families.setdefault(direction, []).append(chart)
        if len(families) > 2:
            return None
    if len(families) != 2:
        return None
    ((first, a), (second, b)) = families.items()
    check_start = check_growth and len(rows) > _CHART_FAMILY_UNGUARDED_CHARTS
    mandatory = _chart_family_mandatory_mass(lower, a, b, zero, check_start)
    if mandatory is None:
        raise _ChartFamilyArithmeticLimit("mandatory chart mass exceeds the arithmetic budget")
    zero_grid = _chart_zero_capacity_grid(zero_denominators) if check_growth else 1
    first_minimum = _chart_family_absolute_minimum(a, b, zero) if check_growth else None
    first_data = _chart_family_mass_curve_data(a, check_start, check_growth, zero_grid, minimum_absolute=first_minimum)
    if first_data is None:
        raise _ChartFamilyArithmeticLimit("the first chart family exceeds the arithmetic budget")
    second_minimum = _chart_family_absolute_minimum(b, a, zero) if check_growth else None
    second_data = _chart_family_mass_curve_data(b, check_start, check_growth, zero_grid, minimum_absolute=second_minimum)
    if second_data is None:
        raise _ChartFamilyArithmeticLimit("the chart family exceeds the arithmetic budget")
    curve_a, curve_b = first_data.curve, second_data.curve
    reserved = mandatory - first_data.origin - second_data.origin
    available = min(1 - reserved, curve_a[0][-1] + curve_b[0][-1])
    original = curve_a, curve_b, available
    curve_a, available = _chart_family_reflection_shift(curve_a, curve_b, a, available, check_start)
    # A second-family shift adds the same amount to both available
    # mass and the reflected native knots, leaving each first mass fixed.
    first_shifted = available != original[2]
    curve_b, available = _chart_family_reflection_shift(curve_b, curve_a, b, available, check_start)
    knots = _chart_family_feasible_knots(curve_a, curve_b, available)
    remaining = _CHART_FAMILY_FRONTIER_BIT_BUDGET
    frontier = []
    previous = None
    for knot in knots:
        x, y = knot.coordinates(available)
        first_moment = _chart_family_moment(curve_a, x)
        second_moment = _chart_family_moment(curve_b, y)
        # The two distinct directions are linearly independent, and
        # monotone moments can repeat a pair only at consecutive knots.
        weights = first_moment, second_moment
        if weights == previous:
            continue
        previous = weights
        profile = []
        for ca, cb in zip(first, second, strict=True):
            value = first_moment * ca + second_moment * cb
            remaining -= value.numerator.bit_length() + value.denominator.bit_length()
            if remaining < 0:
                references = reference_rows[0], reference_rows[1]
                unshifted = original if first_shifted else None
                raise _ChartFamilyExpansionLimit(
                    _ChartFamilyCurves((first, second), curve_a, curve_b, available, knots, references, unshifted)
                )
            profile.append(value)
        frontier.append(tuple(profile))
    return tuple(frontier)


def _simplest_chart_family_mass(lower: Fraction, upper: Fraction, limit: int) -> Fraction | None:
    # Each reciprocal step shares one continued-fraction term. The
    # accumulated map sends a reduced p/q back to (ap+bq)/(cp+dq).
    low_num, low_den = lower.as_integer_ratio()
    high_num, high_den = upper.as_integer_ratio()
    a, b, c, d = 1, 0, 0, 1
    while True:
        part, low_remainder = divmod(low_num, low_den)
        high_part, high_remainder = divmod(high_num, high_den)
        integer = part + bool(low_remainder)
        if integer <= high_part:
            denominator = c * integer + d
            if denominator <= limit:
                return Fraction(a * integer + b, denominator)
            return None

        low_num, low_den, high_num, high_den = high_den, high_remainder, low_den, low_remainder
        a, b, c, d = part * a + b, a, part * c + d, c
        # After inversion both the numerator and denominator are at
        # least one. The map preserves reducedness, so cp+dq is exact.
        if c + d > limit:
            return None


class _ChartFamilyCut(NamedTuple):
    profile: tuple[Fraction, ...]
    unit: Fraction


def _small_chart_weight_ratio(first: Fraction, second: Fraction) -> Fraction | None:
    if first == second:
        return Fraction(1)
    if not first or not second:
        return None
    first_bits = max(first.numerator.bit_length(), first.denominator.bit_length())
    second_bits = max(second.numerator.bit_length(), second.denominator.bit_length())
    if first_bits + second_bits > _CHART_FAMILY_COMPACT_ARITHMETIC_BITS:
        return None
    ratio = first / second
    if max(ratio.numerator.bit_length(), ratio.denominator.bit_length()) <= 64:
        return ratio
    return None


def _chart_family_grid_factor(left: int, right: int, work: int) -> tuple[int | None, int]:
    larger, smaller = max(left, right), min(left, right)
    while smaller:
        bits = smaller.bit_length()
        # Bound the division before taking a remainder. Similar widths
        # allow a cheap quotient even when the shared factor is wide.
        work -= bits * (larger.bit_length() - bits + 1)
        if work < 0:
            return None, 0
        larger, smaller = smaller, larger % smaller
    return larger, work


def _chart_family_grid_total(
    knots: Iterable[_ChartFamilyKnot], available: Fraction, grid: int,
    *, available_scaled: tuple[int, int] | None = None,
) -> int | None:
    available_den = available.denominator
    if available_scaled is None:
        available_scaled = divmod(available.numerator * grid, available_den)
    available_steps, available_rem = available_scaled
    remainder_words = (available_rem.bit_length() + 63) // 64
    available_den_words = (available_den.bit_length() + 63) // 64
    comparison_work = unshifted_work_remaining = _CHART_FAMILY_GRID_COMPARISON_WORK
    reduction_work = speculative_work = _CHART_FAMILY_GRID_REDUCTION_WORK
    available_twos = _chart_family_twos(available_den)
    binary_den = required_den = speculative_den = coprime_den = 0
    binary_factors = required_factors = speculative_factors = (0, 0)
    total = 0
    for knot in knots:
        den = knot.mass.denominator
        steps, remainder = divmod(knot.mass.numerator * grid, den)
        if knot.reflected:
            # floor(grid * (available - mass)) subtracts one more step
            # exactly when the difference of the two remainders is negative.
            if den == available_den or not available_rem or not remainder:
                borrow = available_rem < remainder
            else:
                knot_remainder_words = (remainder.bit_length() + 63) // 64
                if den == required_den:
                    left, right = required_factors
                elif den == speculative_den:
                    left, right = speculative_factors
                else:
                    if den != binary_den:
                        # Cheap comparisons may change this grid without
                        # evicting a pair that needed Euclidean reduction.
                        shift = min(available_twos, _chart_family_twos(den)) if available_twos else 0
                        binary_factors = (available_den >> shift, den >> shift) if shift else (available_den, den)
                        binary_den = den
                    left, right = binary_factors
                work = (
                    remainder_words * ((right.bit_length() + 63) // 64)
                    + knot_remainder_words * ((left.bit_length() + 63) // 64)
                )
                unshifted_charge = work
                already_reduced = den == required_den or den == speculative_den
                if not already_reduced:
                    unshifted_charge = (
                        remainder_words * ((den.bit_length() + 63) // 64)
                        + knot_remainder_words * available_den_words
                    )
                # Keep the unshifted scheduling threshold even after
                # earlier binary shifts have saved comparison work.
                if (
                    unshifted_charge > unshifted_work_remaining
                    and not already_reduced
                    and den != coprime_den
                    and min(left, right) > 1
                ):
                    if remainder_words + knot_remainder_words > comparison_work:
                        return None
                    required = work > comparison_work
                    if required:
                        factor, reduction_work = _chart_family_grid_factor(left, right, reduction_work)
                    else:
                        # A fitting shifted comparison can profit from
                        # further reduction without spending the budget
                        # needed by later comparisons that cannot fit.
                        factor, speculative_work = _chart_family_grid_factor(left, right, speculative_work)
                    if factor == 1:
                        coprime_den = den
                    elif factor is not None:
                        left, right = left // factor, right // factor
                        if required:
                            required_den, required_factors = den, (left, right)
                        else:
                            speculative_den, speculative_factors = den, (left, right)
                        work = (
                            remainder_words * ((right.bit_length() + 63) // 64)
                            + knot_remainder_words * ((left.bit_length() + 63) // 64)
                        )
                        unshifted_charge = work
                unshifted_work_remaining -= unshifted_charge
                comparison_work -= work
                if comparison_work < 0:
                    return None
                borrow = available_rem * right < remainder * left
            steps = available_steps - steps - borrow
        total += steps
    return total


def _chart_family_complement_grid_total(
    knots: Iterable[_ChartFamilyKnot], available_den: int, available_steps: int,
    available_remainder: int, available_gap: int, grid: int,
) -> int | None:
    available_words = (available_den.bit_length() + 63) // 64
    remainder_words = (available_remainder.bit_length() + 63) // 64
    gap_words = (available_gap.bit_length() + 63) // 64
    remaining = _CHART_FAMILY_GRID_COMPARISON_WORK
    total = 0
    for knot in knots:
        den = knot.mass.denominator
        steps, remainder = divmod(knot.mass.numerator * grid, den)
        if knot.reflected:
            if den == available_den or not remainder:
                borrow = available_remainder < remainder
            else:
                # The strict order reverses under complementation.
                gap = den - remainder
                gap_bits = gap.bit_length()
                if gap_bits > _CHART_FAMILY_GRID_COMPLEMENT_BITS:
                    return None
                denominator_words = (den.bit_length() + 63) // 64
                raw = remainder_words * denominator_words + ((remainder.bit_length() + 63) // 64) * available_words
                complement = gap_words * denominator_words + ((gap_bits + 63) // 64) * available_words
                if complement >= raw or complement > remaining:
                    return None
                remaining -= complement
                borrow = gap * available_den < available_gap * den
            steps = available_steps - steps - borrow
        total += steps
    return total


def _chart_family_grid_mean_total(
    knots: Sequence[_ChartFamilyKnot], start: int, stop: int, available: Fraction, grid: int
) -> int | None:
    den = available.denominator
    scaled = divmod(available.numerator * grid, den)
    steps, remainder = scaled
    gap = den - remainder
    gap_bits = gap.bit_length()
    remainder_words = (remainder.bit_length() + 63) // 64
    span = range(start, stop)
    if gap_bits <= _CHART_FAMILY_GRID_COMPLEMENT_BITS and 2 * ((gap_bits + 63) // 64) <= remainder_words:
        total = _chart_family_complement_grid_total(
            (knots[i] for i in span), den, steps, remainder, gap, grid
        )
        if total is not None:
            return total
    # A declined fast pass does not spend the original comparison or
    # reduction allowances. Reiterate the retained knots in the same order.
    return _chart_family_grid_total((knots[i] for i in span), available, grid, available_scaled=scaled)


def _chart_family_column_groups(directions: tuple[tuple[Fraction, ...], tuple[Fraction, ...]]) -> list[int]:
    # Sort numerator/denominator pairs directly. Fraction hashes can
    # all coincide on a valid grid, while ordering Fractions would
    # multiply their potentially wide numerators and denominators.
    keys = [
        (a.numerator, a.denominator, b.numerator, b.denominator)
        for a, b in zip(*directions, strict=True)
    ]
    groups = [0] * len(keys)
    previous = None
    group = -1
    for i in sorted(range(len(keys)), key=keys.__getitem__):
        key = keys[i]
        if key != previous:
            previous = key
            group += 1
        groups[i] = group
    return groups


def _chart_family_candidate_cuts(
    search: _ChartFamilyCurves, floors: Sequence[int], maximum_rows: int
) -> Iterator[_ChartFamilyCut]:
    # At the common maximizing floor risk, the first moment fixes the second.
    tried: dict[Fraction, bool] = {}
    yield from _chart_family_grid_candidate_cuts(search, floors, maximum_rows, tried)
    if search.unshifted is not None:
        # A shift preserves the moment pairs but can hide a simple mass.
        first, second, available = search.unshifted
        knots = _chart_family_feasible_knots(first, second, available)
        original = _ChartFamilyCurves(search.directions, first, second, available, knots, search.references)
        yield from _chart_family_grid_candidate_cuts(original, floors, maximum_rows, tried)


def _chart_family_grid_candidate_cuts(
    search: _ChartFamilyCurves, floors: Sequence[int], maximum_rows: int, tried: dict[Fraction, bool]
) -> Iterator[_ChartFamilyCut]:
    first, second = search.directions
    overlap = any(a and b for a, b in zip(first, second, strict=True))
    first_risk, second_risk = _chart_risks(search.directions, floors)

    def score(knot: _ChartFamilyKnot) -> Fraction:
        x, y = knot.coordinates(search.available)
        return first_risk * _chart_family_moment(search.first, x) + second_risk * _chart_family_moment(search.second, y)

    def extreme(*, rightmost: bool) -> int:
        left, right = 0, len(search.knots) - 1
        # The signs of successive differences can only go from
        # positive to zero to negative, even on uneven knots.
        while left < right:
            middle = (left + right) // 2
            first_score, second_score = score(search.knots[middle]), score(search.knots[middle + 1])
            if first_score < second_score or (rightmost and first_score == second_score):
                left = middle + 1
            else:
                right = middle
        return left

    left, right = extreme(rightmost=False), extreme(rightmost=True)
    if left == right:
        return
    low = search.knots[left].first_mass(search.available)
    high = search.knots[right].first_mass(search.available)
    column_groups: list[list[int] | None] = [None, None]

    def expand(
        weight: Fraction, other: Fraction, unit: Fraction, remaining: int, *, original: bool
    ) -> tuple[_ChartFamilyCut | None, Fraction]:
        if unit != 1:
            unit_bits = unit.numerator.bit_length() + unit.denominator.bit_length()
            remaining -= unit_bits
            operand_bits = max(
                weight.numerator.bit_length(), weight.denominator.bit_length(),
                other.numerator.bit_length(), other.denominator.bit_length(),
            )
            if remaining <= 0 or unit_bits + operand_bits > _CHART_FAMILY_COMPACT_ARITHMETIC_BITS:
                return None, Fraction(0)
            weight /= unit
            other /= unit
        arithmetic = _CHART_FAMILY_COMPACT_ARITHMETIC_BITS
        precombination = _CHART_FAMILY_PRECOMBINATION_BITS
        first_bits = max(weight.numerator.bit_length(), weight.denominator.bit_length())
        other_bits = max(other.numerator.bit_length(), other.denominator.bit_length())
        first_nonzero = Fraction(0)
        directions = first, second
        if original:
            references = search.references
            assert references is not None
            first_scale, second_scale = (next(cost for cost in row if cost) for row in references)
            scale_bits = sum(max(scale.numerator.bit_length(), scale.denominator.bit_length())
                             for scale in (first_scale, second_scale))
            if first_bits + other_bits + scale_bits > arithmetic:
                return None, first_nonzero
            weight /= first_scale
            other /= second_scale
            first_bits = max(weight.numerator.bit_length(), weight.denominator.bit_length())
            other_bits = max(other.numerator.bit_length(), other.denominator.bit_length())
            directions = references
        ratio = _small_chart_weight_ratio(weight, other) if overlap else None
        if ratio is not None:
            weight = other / ratio.denominator
            other = Fraction(0)
            first_bits = max(weight.numerator.bit_length(), weight.denominator.bit_length())
        groups = column_groups[original]
        if groups is None:
            groups = _chart_family_column_groups(directions)
            column_groups[original] = groups
        expanded: list[Fraction | None] = [None] * len(groups)
        cut = []
        for group, ca, cb in zip(groups, *directions, strict=True):
            value = expanded[group]
            if value is None:
                if ratio is not None:
                    # The product charge below sees only the reduced sum.
                    # Meter the input widths separately before combining.
                    precombination -= (
                        ratio.numerator.bit_length() + max(ca.numerator.bit_length(), ca.denominator.bit_length())
                        + ratio.denominator.bit_length() + max(cb.numerator.bit_length(), cb.denominator.bit_length())
                    )
                    if precombination < 0:
                        return None, first_nonzero
                    ca, cb = ratio.numerator * ca + ratio.denominator * cb, Fraction(0)
                if ca and weight:
                    arithmetic -= first_bits + max(ca.numerator.bit_length(), ca.denominator.bit_length())
                if cb and other:
                    arithmetic -= other_bits + max(cb.numerator.bit_length(), cb.denominator.bit_length())
                if arithmetic < 0:
                    return None, first_nonzero
                value = weight * ca + other * cb
                expanded[group] = value
                remaining -= value.numerator.bit_length() + value.denominator.bit_length()
            if not first_nonzero:
                first_nonzero = value
            # Each column stores one tuple reference to its group's value.
            remaining -= 64
            if remaining < 0:
                return None, first_nonzero
            cut.append(value)
        return _ChartFamilyCut(tuple(cut), unit), first_nonzero

    def bounded_expand(
        weight: Fraction, other: Fraction, unit: Fraction, remaining: int
    ) -> tuple[_ChartFamilyCut | None, Fraction]:
        cut, first_nonzero = expand(weight, other, unit, remaining, original=False)
        if cut is not None or search.references is None:
            return cut, first_nonzero
        # The original references can expose smaller weights or smaller
        # directional coefficients even when the normalized ratio is small.
        original_cut, original_scale = expand(weight, other, unit, remaining, original=True)
        return original_cut, first_nonzero or original_scale

    def form_cut(weight: Fraction, other: Fraction) -> _ChartFamilyCut | None:
        if weight in tried:
            return None
        budget = 64 * _CHART_FAMILY_COMPACT_WORK_LIMIT
        cut, unit = bounded_expand(weight, other, Fraction(1), budget)
        if cut is None and unit and unit != 1:
            # Store a common risk scale once when the reduced ratios
            # fit the budget. The caller scales the cut target as well.
            cut, _ = bounded_expand(weight, other, unit, budget)
        tried[weight] = cut is not None
        return cut

    def weights_at(mass: Fraction) -> tuple[Fraction, Fraction]:
        return (
            _chart_family_moment(search.first, mass),
            _chart_family_moment(search.second, search.available - mass),
        )

    def compact_cut(mass: Fraction) -> _ChartFamilyCut | None:
        if not low <= mass <= high:
            return None
        return form_cut(*weights_at(mass))

    limit = 65_536
    simple = _simplest_chart_family_mass(low, high, limit)
    midpoint = (low + high) / 2
    if simple is not None:
        cut = compact_cut(midpoint.limit_denominator(limit))
        if cut is not None:
            yield cut

    count = right - left + 1
    midpoint_weights = weights_at(midpoint)
    if count <= 2:
        # Grouped inputs have at most two maximizing knots. Their
        # midpoint gives the exact mean without adding endpoint moments.
        cut = form_cut(*midpoint_weights)
        if cut is not None:
            yield cut

    if simple is not None:
        cut = compact_cut(simple)
        if cut is not None:
            yield cut

    # Use more precision for narrower ties and larger row counts, while
    # allowing a word-squared charge per knot on the fixed grid.
    width = high - low
    budget_bits = 64 * isqrt(_CHART_FAMILY_COMPACT_WORK_LIMIT // count)
    width_bits = width.denominator.bit_length() - width.numerator.bit_length()
    bits = min((budget_bits - 3) // 2, max(64, width_bits + maximum_rows.bit_length() + 1))
    grid_mean = midpoint
    if bits >= 1:
        grid = 1 << (2 * bits + 2)
        rounded_mass = _chart_family_grid_mean_total(search.knots, left, right + 1, search.available, grid)
        if rounded_mass is not None:
            grid_mean = Fraction(rounded_mass, count * grid)
            near_mean = grid_mean.limit_denominator((1 << bits) - 1)
            cut = compact_cut(near_mean)
            if cut is not None:
                yield cut

    # Keep an admissible grid point even when denominator rounding
    # moves it outside the tie.
    for mass in dict.fromkeys((grid_mean, midpoint)):
        cut = compact_cut(mass)
        if cut is not None:
            yield cut

    # One exact midpoint cut can be cheaper than two wide constraints.
    if not tried.get(midpoint_weights[0], False):
        cut, _ = bounded_expand(*midpoint_weights, Fraction(1), _CHART_FAMILY_EXACT_CUT_STORAGE_BITS)
        if cut is not None:
            tried[midpoint_weights[0]] = True
            yield cut


def _try_chart_family_certificate(
    profiles: tuple[tuple[Fraction, ...], ...],
    first_cut: tuple[Fraction, ...],
    floors: Sequence[int],
    target: Fraction,
    allowance: int,
    first_witness: tuple[int, ...] | None = None,
) -> tuple[bool, tuple[int, ...] | None]:
    def risk(row: Sequence[Fraction], counts: Sequence[int]) -> Fraction:
        return sum((c / n for c, n in zip(row, counts, strict=True)), Fraction(0))

    witness = first_witness
    if witness is None:
        witness = _minimum_separated_profile_counts((first_cut,), floors, target, allowance)
    if witness is None or all(risk(row, witness) <= target for row in profiles):
        return True, witness

    scores = [risk(row, floors) for row in profiles]
    worst = max(scores)
    active = [row for row, score in zip(profiles, scores, strict=True) if score == worst]
    mean = tuple(sum(column, Fraction(0)) / len(active) for column in zip(*active, strict=True))
    if mean != first_cut:
        refined = _minimum_separated_profile_counts((mean,), floors, target, allowance)
        if refined is None or all(risk(row, refined) <= target for row in profiles):
            return True, refined
    return False, witness


def _minimum_single_separating_cut(
    profile: Sequence[Fraction], floors: Sequence[int], target: Fraction, allowance: int
) -> tuple[int, ...] | None:
    active = [i for i, cost in enumerate(profile) if cost]
    if sum(profile[i] / (floors[i] + allowance) for i in active) > target:
        return None
    costs = [profile[i] for i in active]
    minima = [floors[i] for i in active]
    cap = sum(minima) + allowance
    budget = _minimum_target_risk_budget(costs, minima, target, total_cap=cap)
    if budget > cap:
        return None
    counts = list(floors)
    for i, count in zip(active, minimum_marginal_allocation(costs, minima, budget), strict=True):
        counts[i] = count
    return tuple(counts)


def _chart_risks(rows: Sequence[Sequence[Fraction]], counts: Sequence[int]) -> list[Fraction]:
    return [
        sum((cost / count for cost, count in zip(row, counts, strict=True)), Fraction(0))
        for row in rows
    ]


def _meets_chart_box(
    rows: Sequence[Sequence[Fraction]],
    counts: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    target: Fraction,
) -> bool:
    risks = _chart_risks(rows, counts)
    weights = _separating_chart_weights(risks, lower, upper)
    return sum(w * risk for w, risk in zip(weights, risks, strict=True)) <= target


def _wide_common_chart_denominator(rows: Sequence[Sequence[Fraction]]) -> int:
    denominator = 0
    work = _CHART_FAMILY_DENOMINATOR_WORK
    for row in rows:
        for cost in row:
            if not cost or cost.denominator == denominator:
                continue
            candidate = cost.denominator
            if candidate.bit_length() <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
                return 1
            if not denominator:
                denominator = candidate
                continue
            larger, smaller = max(denominator, candidate), min(denominator, candidate)
            while smaller:
                bits = smaller.bit_length()
                if bits <= _CHART_FAMILY_DENOMINATOR_GROWTH_BITS:
                    return 1
                # Meter Euclidean steps before dividing unrelated large
                # denominators. A refused probe leaves the original units.
                work -= (1 + (larger.bit_length() - bits) // 64) * ((bits + 63) // 64)
                if work < 0:
                    return 1
                larger, smaller = smaller, larger % smaller
            denominator = larger
    return denominator or 1


def _bounded_rescale_chart_rows(
    rows: Sequence[Sequence[Fraction]], unit: int
) -> list[tuple[Fraction, ...]] | None:
    scaled: dict[int, Fraction] = {}
    remaining = _CHART_FAMILY_FRONTIER_BIT_BUDGET
    removed_bits = unit.bit_length() - 1
    result = []
    for row in rows:
        values = []
        for cost in row:
            remaining -= 64
            if remaining < 0:
                return None
            if not cost:
                values.append(cost)
                continue
            key = id(cost)
            value = scaled.get(key)
            if value is None:
                # Fraction normalization can allocate its own integer
                # payload even when a quotient integer is shared.
                remaining -= cost.numerator.bit_length() + cost.denominator.bit_length() - removed_bits
                if remaining < 0:
                    return None
                value = Fraction(cost.numerator, cost.denominator // unit)
                scaled[key] = value
            values.append(value)
        result.append(tuple(values))
    return result


def _minimum_separated_chart_counts(
    rows: Sequence[Sequence[Fraction]],
    floors: Sequence[int],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    target: Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    counts = tuple(floors)
    profiles: list[tuple[Fraction, ...]] = []
    fixed = lower if sum(lower, Fraction(0)) == 1 else upper if sum(upper, Fraction(0)) == 1 else None
    probe_structure = len(rows) > 2 and fixed is None
    use_dense_reductions = len(rows) * len(floors) <= 65_536
    def sparse_rows() -> Iterator[tuple[tuple[int, Fraction], ...]]:
        return (tuple((i, cost) for i, cost in enumerate(row) if cost) for row in rows)

    while True:
        risks = _chart_risks(rows, counts)
        weights = fixed if fixed is not None else _separating_chart_weights(risks, lower, upper)
        if (
            sum(
                (weight * risk for weight, risk in zip(weights, risks, strict=True)),
                Fraction(0),
            )
            <= target
        ):
            return counts
        if not target or not allowance:
            return None
        if probe_structure and use_dense_reductions:
            unit = _wide_common_chart_denominator(rows)
            if unit > 1:
                rescaled = _bounded_rescale_chart_rows(rows, unit)
                if rescaled is not None:
                    rows = rescaled
                    target *= unit
                    risks = [risk * unit for risk in risks]
        violated = tuple(
            sum(
                (weight * cost for weight, cost in zip(weights, column, strict=True)),
                Fraction(0),
            )
            for column in zip(*rows, strict=True)
        )
        if fixed is not None:
            return _minimum_separated_profile_counts((violated,), floors, target, allowance)
        witness = None
        if probe_structure:
            probe_structure = False
            if not any(lower) and all(cap == 1 for cap in upper):
                # A satisfied chart stays feasible under every later allocation.
                binding_indices = [i for i, risk in enumerate(risks) if risk > target]
                rows = [rows[i] for i in binding_indices]
                lower = [lower[i] for i in binding_indices]
                upper = [upper[i] for i in binding_indices]
                use_dense_reductions = len(rows) * len(floors) <= 65_536
            untrimmed = None
            frontier_upper = upper
            support: Iterable[tuple[tuple[int, Fraction], ...]] = sparse_rows()
            if use_dense_reductions:
                dense_support = list(support)
                support = dense_support
                tightened = _dominance_restricted_chart_upper(dense_support, lower, upper)
                if sum(tightened, Fraction(0)) == 1:
                    # The first separating profile is the fixed worst case.
                    return _minimum_separated_profile_counts((violated,), floors, target, allowance)
                if any(not cap for cap in tightened):
                    untrimmed = dense_support, lower, upper
                    active = [i for i, cap in enumerate(tightened) if cap]
                    rows = [rows[i] for i in active]
                    lower = [lower[i] for i in active]
                    upper = [tightened[i] for i in active]
                    support = [dense_support[i] for i in active]
                frontier_upper = upper if untrimmed is not None else tightened
            families = symmetric_chart_families(
                support, floors, lower, upper, repeat_profiles=None if use_dense_reductions else sparse_rows
            )
            if families is None and untrimmed is not None:
                original_support, original_lower, original_upper = untrimmed
                families = symmetric_chart_families(original_support, floors, original_lower, original_upper)
            if families is not None:
                if not families.common and len(families.costs) == 1 and not any(lower) and all(cap == 1 for cap in upper):
                    return _minimum_separated_profile_counts(rows, floors, target, allowance)
                lower_bound = 0
                if families.mixed_scales:
                    first_cut = _minimum_single_separating_cut(violated, floors, target, allowance)
                    if first_cut is None or _meets_chart_box(rows, first_cut, lower, upper, target):
                        return first_cut
                    # Some permutation of any averaged-feasible allocation meets this cut.
                    lower_bound = sum(first_cut) - sum(floors)
                balanced = minimum_symmetric_chart_family_counts(
                    families, floors, target, allowance,
                    lambda total, minima, costs: minimum_marginal_allocation(costs, minima, total),
                    lower_bound=lower_bound,
                )
                return tuple(balanced) if balanced is not None else None
            if use_dense_reductions:
                orbits = two_disjoint_chart_orbits(support, floors, lower, upper)
                if orbits is None and untrimmed is not None:
                    original_support, original_lower, original_upper = untrimmed
                    orbits = two_disjoint_chart_orbits(original_support, floors, original_lower, original_upper)
                if orbits is not None:
                    if not any(lower):
                        floor_scores = _chart_risks(rows, floors)
                        if all(cap == 1 or score <= target for cap, score in zip(upper, floor_scores, strict=True)):
                            binding = [row for row, cap in zip(rows, upper, strict=True) if cap == 1]
                            return _minimum_separated_profile_counts(binding, floors, target, allowance)
                    first_cut = _minimum_single_separating_cut(violated, floors, target, allowance)
                    if first_cut is None or _meets_chart_box(rows, first_cut, lower, upper, target):
                        return first_cut
                    try:
                        balanced = minimum_two_orbit_chart_counts(
                            orbits, floors, target, allowance,
                            lambda total, minima, costs: minimum_marginal_allocation(costs, minima, total),
                            lower_bound=sum(first_cut) - sum(floors),
                        )
                    except _TwoOrbitResidueWorkLimit:
                        witness = first_cut
                    else:
                        return tuple(balanced) if balanced is not None else None
            if use_dense_reductions and not any(lower) and all(cap == 1 for cap in upper):
                sparse = list(support)
                active_indices, independent = binding_chart_positions(sparse, floors, target)
                if independent:
                    return _minimum_separated_profile_counts([rows[i] for i in active_indices], floors, target, allowance)
                layout = unrestricted_shared_chart_layout(
                    [sparse[i] for i in active_indices], [lower[i] for i in active_indices], [upper[i] for i in active_indices]
                )
                if layout is not None:
                    witness = _minimum_single_separating_cut(violated, floors, target, allowance)
                    if witness is None or _meets_chart_box(rows, witness, lower, upper, target):
                        return witness
                    try:
                        return minimum_unrestricted_shared_chart_counts(layout, floors, target, allowance, work_limit=65_536)
                    except _UnrestrictedChartWorkExhausted:
                        pass
            if use_dense_reductions:
                first_witness = None
                # The traceback owns the partial frontier. Keep only the curves
                # needed for candidate cuts, and release them before separation.
                search = None
                retry = False
                failed = True
                try:
                    frontier = _two_chart_family_frontier(rows, lower, frontier_upper)
                except _ChartFamilyExpansionLimit as error:
                    search = error.search
                    frontier = None
                except _ChartFamilyArithmeticLimit:
                    retry = True
                    frontier = None
                else:
                    failed = False
                if failed:
                    first_witness = _minimum_separated_profile_counts((violated,), floors, target, allowance)
                    if first_witness is None or _meets_chart_box(rows, first_witness, lower, frontier_upper, target):
                        return first_witness
                    if retry:
                        try:
                            frontier = _two_chart_family_frontier(rows, lower, frontier_upper, check_growth=False)
                        except _ChartFamilyExpansionLimit as error:
                            search = error.search
                    if search is not None:
                        for cut, scale in _chart_family_candidate_cuts(search, floors, sum(floors) + allowance):
                            if scale == 1 and cut == violated:
                                continue
                            refined = _minimum_separated_profile_counts((cut,), floors, target / scale, allowance)
                            if refined is None or _meets_chart_box(rows, refined, lower, frontier_upper, target):
                                return refined
                        del search
                    if frontier is None:
                        witness = first_witness
                if frontier is not None:
                    certified, witness = _try_chart_family_certificate(
                        frontier, violated, floors, target, allowance, first_witness
                    )
                    if certified:
                        return witness
        profiles = [
            row
            for row in profiles
            if not all(a <= b for a, b in zip(row, violated, strict=True))
        ]
        profiles.append(violated)
        result = witness if witness is not None else _minimum_separated_profile_counts(profiles, floors, target, allowance)
        if result is None:
            return None
        counts = result


def _dominance_capacity_units(
    capacities: Sequence[Fraction], active: Sequence[int]
) -> tuple[Fraction, Sequence[int | Fraction]]:
    capacity = capacities[active[0]]
    if all(capacities[i] == capacity for i in active):
        return capacity, (1,) * len(capacities)
    denominator = 1
    for i in active:
        divisor = capacities[i].denominator
        # Keep integer prefix arithmetic bounded on incommensurate inputs.
        if divisor.bit_length() > 64:
            return Fraction(1), capacities
        denominator = lcm(denominator, divisor)
        if denominator.bit_length() > 64:
            return Fraction(1), capacities
    increments = [0] * len(capacities)
    for i in active:
        value = capacities[i]
        increments[i] = value.numerator * (denominator // value.denominator)
    return Fraction(1, denominator), increments


def _two_face_dominance_upper(
    profiles: Sequence[Sequence[tuple[int, Fraction]]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    active: Sequence[int],
    work_limit: int,
) -> tuple[Fraction, ...] | None:
    size = len(active)
    if 2 * size > work_limit:
        return None
    support = tuple(face for face, _ in profiles[active[0]])
    if len(support) != 2 or any(tuple(face for face, _ in profiles[i]) != support for i in active):
        return None
    first, second = profiles[active[0]]
    total = first[1] + second[1]
    if all(profiles[i][0][1] + profiles[i][1][1] == total for i in active):
        return tuple(upper)
    scale, increments = _dominance_capacity_units(capacities, active)
    if increments is capacities and 2 * size * (1 + size.bit_length()) > work_limit:
        return None

    order = sorted(active, key=lambda i: (profiles[i][0][1], profiles[i][1][1], -i), reverse=True)
    if all(
        profiles[i][0][1] > profiles[j][0][1] and profiles[i][1][1] < profiles[j][1][1]
        for i, j in pairwise(order)
    ):
        return tuple(upper)
    levels = sorted({profiles[i][1][1] for i in active}, reverse=True)
    positions = {cost: j for j, cost in enumerate(levels, 1)}
    mass: list[int | Fraction] = [0] * (len(levels) + 1)
    capped = list(upper)
    for i in order:
        position = positions[profiles[i][1][1]]
        occupied: int | Fraction = 0
        # Each prefix queries previously seen charts with second cost at least this large.
        j = position
        while j:
            occupied += mass[j]
            j -= j & -j
        capped[i] = min(upper[i], lower[i] + max(Fraction(0), remaining - scale * occupied))
        j = position
        while j < len(mass):
            mass[j] += increments[i]
            j += j & -j
    return tuple(capped)


def _dominance_restricted_chart_upper(
    profiles: Sequence[Sequence[tuple[int, Fraction]]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    *,
    work_limit: int = 65_536,
) -> tuple[Fraction, ...]:
    """Restrict optional chart mass using coefficientwise larger profiles."""
    capacities = [hi - lo for lo, hi in zip(lower, upper, strict=True)]
    remaining = 1 - sum(lower, Fraction(0))
    if not remaining:
        return tuple(upper)
    active = [i for i, capacity in enumerate(capacities) if capacity]
    if len(active) < 2:
        return tuple(upper)
    two_face = _two_face_dominance_upper(profiles, lower, upper, capacities, remaining, active, work_limit)
    if two_face is not None:
        return two_face
    totals = [sum((cost for _, cost in profile), Fraction(0)) for profile in profiles]
    # Distinct nonnegative profiles with the same total cannot dominate each other.
    if len({totals[i] for i in active}) == 1:
        return tuple(upper)
    priority = [(total, -i) for i, total in enumerate(totals)]
    return _indexed_dominance_upper(profiles, lower, upper, capacities, remaining, active, priority, work_limit)


def _indexed_dominance_upper(
    profiles: Sequence[Sequence[tuple[int, Fraction]]],
    lower: Sequence[Fraction],
    upper: Sequence[Fraction],
    capacities: Sequence[Fraction],
    remaining: Fraction,
    active: Sequence[int],
    priority: Sequence[tuple[Fraction, int]],
    work_limit: int,
) -> tuple[Fraction, ...]:
    members: dict[int, list[int]] = defaultdict(list)
    rows = [dict(profile) for profile in profiles]
    for i in active:
        for face in rows[i]:
            members[face].append(i)

    trimmed = list(upper)
    for i in active:
        row = rows[i]
        # A dominating row must contain every face in this row.
        candidates = min((members[face] for face in row), key=len) if row else active
        occupied = Fraction(0)
        for j in candidates:
            precedes = priority[j] > priority[i]
            work_limit -= 1 + (len(row) if precedes else 0)
            if work_limit < 0:
                return tuple(trimmed)
            if precedes and all(rows[j].get(face, 0) >= cost for face, cost in row.items()):
                occupied += capacities[j]
            if occupied >= remaining:
                break
        trimmed[i] = min(upper[i], lower[i] + max(Fraction(0), remaining - occupied))
    return tuple(trimmed)


def minimum_chart_box_profile_counts(
    coefficients: Sequence[Sequence[int | Fraction]],
    floors: Sequence[int],
    lower: Sequence[int | Fraction],
    upper: Sequence[int | Fraction],
    target: int | Fraction,
    allowance: int,
) -> tuple[int, ...] | None:
    """Minimize the row budget of possibly overlapping chart profiles by exact separation."""
    if not (len(coefficients) == len(lower) == len(upper)):
        raise ValueError("Provide one pair of probability bounds per evaluation chart.")
    if type(allowance) is not int or allowance < 0:
        raise ValueError("The allowance must be a nonnegative integer.")
    rows = [tuple(cost if type(cost) is Fraction else _rational(cost) for cost in row) for row in coefficients]
    goal = _rational(target)
    if goal < 0:
        raise ValueError("The target must be nonnegative.")
    _validate_profiles(rows, floors, (goal or Fraction(1),) * len(rows))
    lo, hi = tuple(map(_rational, lower)), tuple(map(_rational, upper))
    if any(not 0 <= a <= b <= 1 for a, b in zip(lo, hi, strict=True)) or not sum(
        lo
    ) <= 1 <= sum(hi):
        raise ValueError("The chart intervals must admit a probability vector.")
    aggregated: dict[tuple[Fraction, ...], tuple[Fraction, Fraction]] = {}
    for row, a, b in zip(rows, lo, hi, strict=True):
        if b:
            previous_lo, previous_hi = aggregated.get(row, (Fraction(0), Fraction(0)))
            aggregated[row] = previous_lo + a, min(Fraction(1), previous_hi + b)
    rows = list(aggregated)
    lo, hi = map(tuple, zip(*aggregated.values(), strict=True))
    if not allowance:
        return tuple(floors) if _meets_chart_box(rows, floors, lo, hi, goal) else None
    if (
        goal
        and lo.count(lo[0]) == hi.count(hi[0]) == len(rows)
        and len(rows) * lo[0] < 1 < len(rows) * hi[0]
    ):
        sparse = [
            tuple((i, cost) for i, cost in enumerate(row) if cost) for row in rows
        ]
        support = _symmetric_shared_chart_support(sparse, floors)
        if support is not None:
            counts = _minimum_symmetric_shared_chart_counts(
                support, floors, lo[0], hi[0], goal, allowance
            )
            return tuple(counts) if counts is not None else None
    return _minimum_separated_chart_counts(rows, floors, lo, hi, goal, allowance)
