"""Certify the interval partition for a rational per-group penalty."""

from collections import deque
from collections.abc import Sequence
from fractions import Fraction

from .comparison import _rational_root, _root_bounds, radical_sums_equal

TraceClass = tuple[int, Fraction]
Interval = tuple[int, int]


def _compare_enclosures(
    new: tuple[int, int], old: tuple[int, int], penalty: Fraction, bits: int, tie_wins: bool
) -> bool | None:
    floor, remainder = divmod(penalty.numerator << bits, penalty.denominator)
    low = new[0] - old[1] + floor
    high = new[1] - old[0] + floor + bool(remainder)
    if low == high == 0:
        return tie_wins
    # Every nonzero-width ingredient has strict outward endpoints.
    if high <= 0:
        return True
    if low >= 0:
        return False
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

    def exact_suffix_sign(self, new: int, old: int, column: int, penalty: Fraction) -> int | None:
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

        def prefix_decision(bits: int) -> bool | None:
            return _compare_enclosures(
                self.candidate_bounds(new, column, bits),
                self.candidate_bounds(old, column, bits),
                exact_difference,
                bits,
                tie_wins,
            )

        bits = self.initial_bits
        decision = prefix_decision(bits)
        if decision is not None:
            return decision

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
                    return decision
            terms = self.difference_terms(new, old, column)
            assert terms is not None

        # Refine only the suffixes that survive cancellation of common costs.
        new_terms, old_terms = terms
        checked_tie = False
        while True:
            decision = _compare_enclosures(
                _sum_bounds(new_terms, bits), _sum_bounds(old_terms, bits), exact_difference, bits, tie_wins
            )
            if decision is not None:
                return decision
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


def penalized_trace_partition(
    traces: Sequence[TraceClass], penalty: Fraction, *, prefer_more: bool = False, max_bits: int = 4096
) -> tuple[Interval, ...]:
    """Minimize total interval root cost plus a rational penalty per group.

    Input classes are pairs of positive counts and strictly increasing positive
    rational traces. Return half-open intervals in class index order. Among
    equal optima, prefer fewer groups unless ``prefer_more`` is set. If the
    precision limit cannot certify a strict comparison, raise ArithmeticError.
    """
    if not traces or any(type(n) is not int or n <= 0 or not isinstance(t, Fraction) or t <= 0 for n, t in traces):
        raise ValueError("trace classes must have positive integer counts and positive Fraction traces")
    if any(traces[i][1] >= traces[i + 1][1] for i in range(len(traces) - 1)):
        raise ValueError("trace classes must be strictly increasing")
    if not isinstance(penalty, Fraction) or penalty < 0:
        raise ValueError("penalty must be a nonnegative Fraction")
    if type(max_bits) is not int or max_bits < 1:
        raise ValueError("max_bits must be a positive integer")

    costs = _PenalizedCosts(traces, penalty, max_bits)
    envelope = deque([(0, 1)])
    for column in range(1, len(traces) + 1):
        row, _ = envelope[0]
        costs.finalize(column, row)
        if column < len(traces):
            while len(envelope) > 1 and envelope[1][1] <= column + 1:
                envelope.popleft()
            _insert_row(envelope, column, len(traces), costs, prefer_more)

    intervals = []
    end = len(traces)
    while end:
        start = costs.predecessor[end]
        intervals.append((start, end))
        end = start
    return tuple(reversed(intervals))
