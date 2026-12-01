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
        self.bounds = {0: (0, 0)}
        self.reference = smallest_trace if _rational_root(smallest_trace) is None else Fraction(1)
        self.tail_base = [0] * len(self.counts)
        self.rational_tail = [Fraction(0)] * len(self.counts)
        self.reference_tail = [Fraction(0)] * len(self.counts)

    def radicand(self, left: int, right: int) -> Fraction:
        return (self.counts[right] - self.counts[left]) * (self.traces[right] - self.traces[left])

    def root_components(self, value: Fraction) -> tuple[Fraction, Fraction] | None:
        rational = _rational_root(value)
        if rational is not None:
            return rational, Fraction(0)
        if self.reference != 1:
            coefficient = _rational_root(value / self.reference)
            if coefficient is not None:
                return Fraction(0), coefficient
        return None

    def finalize(self, column: int, row: int) -> None:
        self.predecessor[column] = row
        self.groups[column] = self.groups[row] + 1
        root = self.root_components(self.radicand(row, column))
        if root is None:
            self.tail_base[column] = column
        else:
            self.tail_base[column] = self.tail_base[row]
            self.rational_tail[column] = self.rational_tail[row] + root[0]
            self.reference_tail[column] = self.reference_tail[row] + root[1]

    def difference_terms(self, new: int, old: int, column: int) -> tuple[list[Fraction], list[Fraction]]:
        """Collect roots until the two finalized predecessor paths meet."""
        new_terms = [self.radicand(new, column)]
        old_terms = [self.radicand(old, column)]
        while new != old:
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
        records = self.bounds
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
        bits = self.initial_bits
        decision = _compare_enclosures(
            self.candidate_bounds(new, column, bits),
            self.candidate_bounds(old, column, bits),
            exact_difference,
            bits,
            tie_wins,
        )
        if decision is not None:
            return decision

        if self.tail_base[new] == self.tail_base[old]:
            new_root = self.root_components(self.radicand(new, column))
            old_root = self.root_components(self.radicand(old, column))
            if new_root is not None and old_root is not None:
                rational = self.rational_tail[new] + new_root[0] - self.rational_tail[old] - old_root[0] + exact_difference
                coefficient = self.reference_tail[new] + new_root[1] - self.reference_tail[old] - old_root[1]
                sign = _two_term_sign(rational, coefficient, self.reference)
                return sign < 0 or (sign == 0 and tie_wins)

        # Refine only the suffixes that survive cancellation of common costs.
        new_terms, old_terms = self.difference_terms(new, old, column)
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
        while len(envelope) > 1 and envelope[1][1] <= column:
            envelope.popleft()
        row, _ = envelope[0]
        costs.finalize(column, row)
        if column < len(traces):
            _insert_row(envelope, column, len(traces), costs, prefer_more)

    intervals = []
    end = len(traces)
    while end:
        start = costs.predecessor[end]
        intervals.append((start, end))
        end = start
    return tuple(reversed(intervals))
