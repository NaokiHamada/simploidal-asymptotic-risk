"""Certify the interval partition for a rational per-group penalty."""

from collections import Counter, deque
from collections.abc import Sequence
from dataclasses import dataclass, field
from fractions import Fraction
from functools import cached_property

from .comparison import (
    _limited_radical_difference_classes,
    _radical_difference_classes,
    _rational_root,
    _root_bounds,
    radical_sums_equal,
)

TraceClass = tuple[int, Fraction]
Interval = tuple[int, int]


def _compare_enclosures(
    new: tuple[int, int], old: tuple[int, int], penalty: Fraction, bits: int
) -> int | None:
    floor, remainder = divmod(penalty.numerator << bits, penalty.denominator)
    low = new[0] - old[1] + floor
    high = new[1] - old[0] + floor + bool(remainder)
    return _enclosure_sign(low, high)


def _enclosure_sign(low: int, high: int) -> int | None:
    if low == high == 0:
        return 0
    # Every nonzero-width ingredient has strict outward endpoints.
    if high <= 0:
        return -1
    if low >= 0:
        return 1
    return None


def _sum_bounds(terms: Sequence[Fraction], bits: int) -> tuple[int, int]:
    low = high = 0
    for value in terms:
        lower, upper = _root_bounds(value, bits)
        low += lower
        high += upper
    return low, high


def _two_term_sign(rational: Fraction, coefficient: Fraction, radicand: Fraction) -> int:
    """Compare a rational plus one radical to zero exactly."""
    a_sign = int(rational > 0) - int(rational < 0)
    b_sign = int(coefficient > 0) - int(coefficient < 0)
    if not a_sign:
        return b_sign
    if not b_sign or a_sign == b_sign:
        return a_sign
    squared_difference = rational**2 - coefficient**2 * radicand
    return a_sign * (int(squared_difference > 0) - int(squared_difference < 0))


class _PenalizedCosts:
    """Compare finalized prefix paths with outward integer enclosures."""

    def __init__(self, traces: Sequence[TraceClass], penalty: Fraction, max_bits: int) -> None:
        self.counts = [0]
        self.traces = [Fraction(0)]
        for count, trace in traces:
            self.counts.append(self.counts[-1] + count)
            self.traces.append(self.traces[-1] + count * trace)
        self.penalty = penalty
        self.max_bits = max_bits
        smallest_trace = traces[0][1]
        scale_bits = max(0, (smallest_trace.denominator.bit_length() - smallest_trace.numerator.bit_length() + 1) // 2)
        self.initial_bits = min(max_bits, 32 + scale_bits)
        self.predecessor = [0] * len(self.counts)
        self.groups = [0] * len(self.counts)
        self.bounds: dict[int, dict[int, tuple[int, int]]] = {}
        # Each suffix stores its start, rational total, radical representative, and coefficient.
        self.tails = [(0, Fraction(0), Fraction(1), Fraction(0))] * len(self.counts)

    def radicand(self, left: int, right: int) -> Fraction:
        return (self.counts[right] - self.counts[left]) * (self.traces[right] - self.traces[left])

    def finalize(self, column: int, row: int) -> None:
        self.predecessor[column] = row
        self.groups[column] = self.groups[row] + 1
        start, rational, reference, coefficient = self.tails[row]
        value = self.radicand(row, column)
        root = _rational_root(value)
        if root is not None:
            self.tails[column] = (start, rational + root, reference, coefficient)
        elif not coefficient:
            self.tails[column] = (start, rational, value, Fraction(1))
        else:
            ratio = _rational_root(value / reference)
            if ratio is None:
                self.tails[column] = (row, Fraction(0), value, Fraction(1))
            else:
                self.tails[column] = (start, rational, reference, coefficient + ratio)

    def exact_suffix_sign(
        self, new: int, old: int, column: int, penalty: Fraction, extra: Sequence[tuple[Fraction, Fraction]] = ()
    ) -> int | None:
        """Compare cached suffixes sharing a prefix and at most one irrational class."""
        new_start, new_rational, new_reference, new_coefficient = self.tails[new]
        old_start, old_rational, old_reference, old_coefficient = self.tails[old]
        if new_start != old_start:
            return None
        rational = new_rational - old_rational + penalty
        reference, coefficient = Fraction(1), Fraction(0)
        terms = (
            (new_coefficient, new_reference),
            (-old_coefficient, old_reference),
            (Fraction(1), self.radicand(new, column)),
            (Fraction(-1), self.radicand(old, column)),
            *extra,
        )
        for multiplier, value in terms:
            if not multiplier:
                continue
            root = _rational_root(value)
            if root is not None:
                rational += multiplier * root
            elif not coefficient:
                reference, coefficient = value, multiplier
            else:
                ratio = _rational_root(value / reference)
                if ratio is None:
                    return None
                coefficient += multiplier * ratio
        return _two_term_sign(rational, coefficient, reference)

    def difference_terms(
        self, new: int, old: int, column: int, *, limit: int | None = None
    ) -> tuple[list[Fraction], list[Fraction]] | None:
        """Collect roots until the two finalized predecessor paths meet."""
        new_terms = [self.radicand(new, column)]
        old_terms = [self.radicand(old, column)]
        while new != old:
            if limit is not None and len(new_terms) + len(old_terms) == limit:
                return None
            if self.groups[new] >= self.groups[old]:
                start = self.predecessor[new]
                new_terms.append(self.radicand(start, new))
                new = start
            else:
                start = self.predecessor[old]
                old_terms.append(self.radicand(start, old))
                old = start
        return new_terms, old_terms

    def candidate_bounds(self, row: int, column: int, bits: int) -> tuple[int, int]:
        records = self.bounds.setdefault(bits, {0: (0, 0)})
        missing = []
        end = row
        while end not in records:
            missing.append(end)
            end = self.predecessor[end]
        for end in reversed(missing):
            start = self.predecessor[end]
            low, high = records[start]
            extra_low, extra_high = _root_bounds(self.radicand(start, end), bits)
            records[end] = (low + extra_low, high + extra_high)
        low, high = records[row]
        extra_low, extra_high = _root_bounds(self.radicand(row, column), bits)
        return low + extra_low, high + extra_high

    def wins(self, new: int, old: int, column: int, prefer_more: bool) -> bool:
        group_difference = self.groups[new] - self.groups[old]
        exact_difference = group_difference * self.penalty
        tie_wins = group_difference > 0 if prefer_more else group_difference < 0

        def prefix_decision(bits: int) -> int | None:
            return _compare_enclosures(
                self.candidate_bounds(new, column, bits),
                self.candidate_bounds(old, column, bits),
                exact_difference,
                bits,
            )

        bits = self.initial_bits
        decision = prefix_decision(bits)
        if decision is not None:
            return decision < 0 or (decision == 0 and tie_wins)

        sign = self.exact_suffix_sign(new, old, column, exact_difference)
        if sign is not None:
            return sign < 0 or (sign == 0 and tie_wins)

        # Cancel short differences before refining the whole prefix, especially on ties.
        terms = self.difference_terms(new, old, column, limit=16)
        if terms is None:
            while bits < self.max_bits:
                bits = min(2 * bits, self.max_bits)
                decision = prefix_decision(bits)
                if decision is not None:
                    return decision < 0 or (decision == 0 and tie_wins)
            terms = self.difference_terms(new, old, column)
            assert terms is not None

        # Refine only the suffixes that survive cancellation of common costs.
        new_terms, old_terms = terms
        checked_tie = False
        while True:
            decision = _compare_enclosures(
                _sum_bounds(new_terms, bits), _sum_bounds(old_terms, bits), exact_difference, bits
            )
            if decision is not None:
                return decision < 0 or (decision == 0 and tie_wins)
            if not checked_tie and (len(new_terms) + len(old_terms) <= 16 or bits == self.max_bits):
                checked_tie = True
                penalty_term = [exact_difference**2]
                left = new_terms + penalty_term if exact_difference >= 0 else new_terms
                right = old_terms + penalty_term if exact_difference < 0 else old_terms
                if radical_sums_equal(left, right):
                    return tie_wins
            if bits == self.max_bits:
                raise ArithmeticError(f"penalized interval costs overlap at {self.max_bits} bits")
            bits = min(2 * bits, self.max_bits)


def _insert_row(envelope: deque[tuple[int, int]], row: int, end: int, costs: _PenalizedCosts, prefer_more: bool) -> None:
    """Insert a row into the lower envelope over the remaining columns."""
    while envelope:
        old, start = envelope[-1]
        low = max(row + 1, start)
        if costs.wins(row, old, low, prefer_more):
            envelope.pop()
            continue
        if costs.wins(row, old, end, prefer_more):
            high = end
            while high - low > 1:
                middle = (low + high) // 2
                if costs.wins(row, old, middle, prefer_more):
                    high = middle
                else:
                    low = middle
            envelope.append((row, high))
        return
    envelope.append((row, row + 1))


def _validate_traces(traces: Sequence[TraceClass], max_bits: int) -> None:
    if not traces or any(type(n) is not int or n <= 0 or not isinstance(t, Fraction) or t <= 0 for n, t in traces):
        raise ValueError("trace classes must have positive integer counts and positive Fraction traces")
    if any(traces[i][1] >= traces[i + 1][1] for i in range(len(traces) - 1)):
        raise ValueError("trace classes must be strictly increasing")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")


def _penalized_partition(costs: _PenalizedCosts, size: int, prefer_more: bool = False) -> tuple[Interval, ...]:
    envelope = deque([(0, 1)])
    for column in range(1, size + 1):
        row, _ = envelope[0]
        costs.finalize(column, row)
        if column < size:
            while len(envelope) > 1 and envelope[1][1] <= column + 1:
                envelope.popleft()
            _insert_row(envelope, column, size, costs, prefer_more)

    intervals = []
    end = size
    while end:
        start = costs.predecessor[end]
        intervals.append((start, end))
        end = start
    return tuple(reversed(intervals))


def penalized_trace_partition(
    traces: Sequence[TraceClass], penalty: Fraction, *, prefer_more: bool = False, max_bits: int = 4096
) -> tuple[Interval, ...]:
    """Minimize total interval root cost plus a rational penalty per group.

    Input classes are pairs of positive counts and strictly increasing positive
    rational traces. Return half-open intervals in class index order. Among
    equal optima, prefer fewer groups unless ``prefer_more`` is set. If the
    precision limit cannot certify a strict comparison, raise ArithmeticError.
    """
    _validate_traces(traces, max_bits)
    if not isinstance(penalty, Fraction) or penalty < 0:
        raise ValueError("penalty must be a nonnegative Fraction")
    if not penalty:
        return tuple((i, i + 1) for i in range(len(traces)))
    return _penalized_partition(_PenalizedCosts(traces, penalty, max_bits), len(traces), prefer_more)


def _radical_order(left: Sequence[Fraction], right: Sequence[Fraction], max_bits: int | None) -> int:
    """Compare two sums of nonnegative radicals by cancelling identical terms."""
    if len(left) == len(right) == 1:
        return (left[0] > right[0]) - (left[0] < right[0])
    difference = Counter(left)
    difference.subtract(right)
    positive = [term * count**2 for term, count in difference.items() if count > 0]
    negative = [term * count**2 for term, count in difference.items() if count < 0]
    if not positive or not negative:
        return int(bool(positive)) - int(bool(negative))
    bits = 32 if max_bits is None else min(32, max_bits)
    checked_tie = False
    while True:
        decision = _compare_enclosures(_sum_bounds(positive, bits), _sum_bounds(negative, bits), Fraction(0), bits)
        if decision is not None:
            return decision
        if not checked_tie and (max_bits is None or len(positive) + len(negative) <= 16 or bits == max_bits):
            checked_tie = True
            if radical_sums_equal(positive, negative):
                return 0
        if max_bits is not None and bits == max_bits:
            scale = max(max(positive), max(negative))
            if scale < 1:
                scaled_left = _sum_bounds([term / scale for term in positive], bits)
                scaled_right = _sum_bounds([term / scale for term in negative], bits)
                decision = _compare_enclosures(scaled_left, scaled_right, Fraction(0), bits)
                if decision is not None:
                    return decision
            raise ArithmeticError(f"interval cost or tolerance bounds overlap at {max_bits} bits")
        bits = 2 * bits if max_bits is None else min(2 * bits, max_bits)


@dataclass(frozen=True)
class _SecantPenalty:
    left_cost: Sequence[Fraction]
    right_cost: Sequence[Fraction]
    width: int
    root_bounds: dict[int, tuple[int, int]] = field(default_factory=dict, init=False, repr=False)

    def rational_value(self) -> Fraction | None:
        total = Fraction(0)
        for sign, terms in ((1, self.left_cost), (-1, self.right_cost)):
            for term in terms:
                root = _rational_root(term)
                if root is None:
                    return None
                total += sign * root
        return total / self.width

    def difference_bounds(self, bits: int, count_difference: int) -> tuple[int, int]:
        """Bound the scaled penalty contribution using cached endpoint costs."""
        if not count_difference:
            return 0, 0
        if bits not in self.root_bounds:
            left_low, left_high = _sum_bounds(self.left_cost, bits)
            right_low, right_high = _sum_bounds(self.right_cost, bits)
            self.root_bounds[bits] = (left_low - right_high, left_high - right_low)
        low, high = self.root_bounds[bits]
        if count_difference < 0:
            low, high = high, low
        return low * count_difference // self.width, -((-high * count_difference) // self.width)

    @cached_property
    def small_exact_terms(self) -> tuple[tuple[Fraction, Fraction], ...] | None:
        """Recognize a few square classes without a full symbolic comparison."""
        totals = _limited_radical_difference_classes(self.left_cost, self.right_cost, limit=8)
        if totals is None:
            return None
        return tuple((coefficient / self.width, term) for term, coefficient in totals.items())

    @cached_property
    def exact_terms(self) -> tuple[tuple[Fraction, Fraction], ...]:
        """Cancel square classes once across repeated ambiguous comparisons."""
        if self.small_exact_terms is not None:
            return self.small_exact_terms
        totals = _radical_difference_classes(self.left_cost, self.right_cost)
        return tuple((coefficient / self.width, term) for term, coefficient in totals.items())

    def add_difference(self, left: list[Fraction], right: list[Fraction], count_difference: int) -> None:
        """Add the penalized group-count difference to the comparison."""
        if not count_difference:
            return
        for coefficient, term in self.exact_terms:
            scaled = coefficient * count_difference
            (left if scaled > 0 else right).append(term * scaled**2)

    def interpolated_cost(self, offset: int) -> list[Fraction]:
        """Represent the chord at an interior group count."""
        right_weight = Fraction(offset, self.width)
        left_scale, right_scale = (1 - right_weight) ** 2, right_weight**2
        return [*(term * left_scale for term in self.left_cost), *(term * right_scale for term in self.right_cost)]


class _SecantCosts(_PenalizedCosts):
    def __init__(self, traces: Sequence[TraceClass], penalty: _SecantPenalty, max_bits: int) -> None:
        super().__init__(traces, Fraction(0), max_bits)
        self.secant = penalty

    def wins(self, new: int, old: int, column: int, prefer_more: bool) -> bool:
        count_difference = self.groups[new] - self.groups[old]
        if not count_difference:
            return super().wins(new, old, column, prefer_more)
        preferred = count_difference > 0 if prefer_more else count_difference < 0
        bits = self.initial_bits
        tried_exact = False
        while True:
            new_low, new_high = self.candidate_bounds(new, column, bits)
            old_low, old_high = self.candidate_bounds(old, column, bits)
            low, high = self.secant.difference_bounds(bits, count_difference)
            decision = _enclosure_sign(new_low - old_high + low, new_high - old_low + high)
            if decision is not None:
                return decision < 0 or (decision == 0 and preferred)
            if not tried_exact and (bits >= 2 * self.initial_bits or bits == self.max_bits):
                tried_exact = True
                exact_terms = self.secant.small_exact_terms
                if exact_terms is not None and len(exact_terms) == 1:
                    coefficient, term = exact_terms[0]
                    decision = self.exact_suffix_sign(new, old, column, Fraction(0), ((coefficient * count_difference, term),))
                    if decision is not None:
                        return decision < 0 or (decision == 0 and preferred)
                if exact_terms is not None:
                    short = self.difference_terms(new, old, column, limit=16)
                    if short is not None:
                        short_left, short_right = short
                        self.secant.add_difference(short_left, short_right, count_difference)
                        if radical_sums_equal(short_left, short_right):
                            return preferred
            if bits == self.max_bits:
                break
            bits = min(2 * bits, self.max_bits)

        terms = self.difference_terms(new, old, column)
        assert terms is not None
        left, right = terms
        self.secant.add_difference(left, right, count_difference)
        decision = _radical_order(left, right, self.max_bits)
        return decision < 0 or (decision == 0 and preferred)


def _interpolate_partition(
    lower: tuple[Interval, ...], upper: tuple[Interval, ...], groups: int
) -> tuple[Interval, ...]:
    """Exchange nested intervals between penalized optima to obtain a tied count."""
    if groups == len(upper):
        return upper
    offset = len(upper) - groups
    crossing = next(i for i, part in enumerate(lower) if part[1] >= upper[i + offset][1])
    bridge = (lower[crossing][0], upper[crossing + offset][1])
    return (*lower[:crossing], bridge, *upper[crossing + offset + 1 :])


def _interpolate_budget(
    penalty: _SecantPenalty, target: Sequence[Fraction], lower_count: int, max_bits: int
) -> int:
    """Choose the first feasible count on a linear segment of the root cost."""
    low, high = 0, penalty.width
    while high - low > 1:
        middle = (low + high) // 2
        if _radical_order(penalty.interpolated_cost(middle), target, max_bits) <= 0:
            high = middle
        else:
            low = middle
    return lower_count + high


def minimum_trace_partition(
    traces: Sequence[TraceClass], tolerance: Fraction, *, max_bits: int = 4096
) -> tuple[Interval, ...]:
    """Return an optimal partition using the fewest groups within a relative risk tolerance.

    Counts and traces have the same format as in ``penalized_trace_partition``.
    The tolerance is measured above the unrestricted shape optimum. Comparisons
    use exact radical coefficients and raise ArithmeticError if the requested
    precision cannot prove a strict order.
    """
    _validate_traces(traces, max_bits)
    if not isinstance(tolerance, Fraction) or tolerance < 0:
        raise ValueError("tolerance must be a nonnegative Fraction")

    size = len(traces)
    upper = tuple((i, i + 1) for i in range(size))
    if size == 1 or not tolerance:
        return upper
    costs = _PenalizedCosts(traces, Fraction(0), max_bits)
    lower: tuple[Interval, ...] = ((0, size),)
    lower_cost = [costs.radicand(0, size)]
    upper_cost = [costs.radicand(left, right) for left, right in upper]
    target = [value * (1 + tolerance) for value in upper_cost]
    if _radical_order(lower_cost, target, max_bits) <= 0:
        return lower
    while len(upper) - len(lower) > 1:
        penalty = _SecantPenalty(lower_cost, upper_cost, len(upper) - len(lower))
        rational_penalty = penalty.rational_value()
        candidate_costs = (
            _SecantCosts(traces, penalty, max_bits)
            if rational_penalty is None
            else _PenalizedCosts(traces, rational_penalty, max_bits)
        )
        candidate = _penalized_partition(candidate_costs, size)
        candidate_cost = [costs.radicand(left, right) for left, right in candidate]
        offset = len(candidate) - len(lower)
        # By convexity a penalized winner outside the bracket can only tie its endpoints.
        if (not 0 < offset < penalty.width) or _radical_order(candidate_cost, penalty.interpolated_cost(offset), max_bits) == 0:
            group_count = _interpolate_budget(penalty, target, len(lower), max_bits)
            return _interpolate_partition(lower, upper, group_count)
        if _radical_order(candidate_cost, target, max_bits) <= 0:
            upper, upper_cost = candidate, candidate_cost
        else:
            lower, lower_cost = candidate, candidate_cost
    return upper
