from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
from runpy import run_path


oracle_path = (
    Path(__file__).resolve().parents[2]
    / 'risk-weighted-clique-port-penalties'
    / '.research'
    / 'check-weighted-clique-ports.py'
)
oracle = run_path(str(oracle_path))


def main():
    rng = Random(261)
    left, right = (0, 1), (2, 3)
    for trial in range(360):
        pivot_count = trial % 3
        pivots = tuple(range(4, 4 + pivot_count))
        boundary_size = 4 + pivot_count
        weights = tuple(
            Fraction(rng.randrange(13), rng.randrange(1, 8))
            for _ in range(boundary_size)
        )
        crossing_or_pivot = [
            (u, v)
            for u, v in combinations(range(boundary_size), 2)
            if (u in left and v in right) or u in pivots or v in pivots
        ]
        hard = [pair for pair in crossing_or_pivot if rng.randrange(4) == 0]
        first, second = rng.choice(crossing_or_pivot)
        third = rng.choice(sorted(set(range(boundary_size)) - {first, second}))
        low = Fraction(1, 5)
        portless = Fraction(2, 5)
        clique = [
            (Fraction(3, 5), first),
            (Fraction(rng.choice((3, 4)), 5), second),
            (low, third),
            (portless, None),
            (Fraction(0), third),
        ]
        private = [clique, [(Fraction(rng.choice((0, 2, 6)), 5), None)]]
        expected = oracle['original'](weights, hard, private)
        actual = oracle['layered_cut'](weights, hard, private, left, right, pivots)
        assert expected == actual, (trial, expected, actual)

    print('360 exact weighted covers with three distinct raw ports and rank-two surviving layers')


if __name__ == '__main__':
    main()
