from functools import cache
from itertools import combinations
from random import Random


def main():
    rng = Random(804123)
    graphs = feasible = informative = 0
    for n in (4, 6, 8, 10):
        for _ in range(200):
            weights = [[None] * n for _ in range(n)]
            for a, b in combinations(range(n), 2):
                if rng.randrange(5):
                    weights[a][b] = weights[b][a] = rng.randrange(-8, 9)

            @cache
            def minimum(mask):
                if mask == 0:
                    return 0
                bit = mask & -mask
                u = bit.bit_length() - 1
                rest = mask ^ bit
                options = []
                for v in range(u + 1, n):
                    other = 1 << v
                    if rest & other and weights[u][v] is not None:
                        suffix = minimum(rest ^ other)
                        if suffix is not None:
                            options.append(weights[u][v] + suffix)
                return min(options, default=None)

            mask = (1 << n) - 1
            full, zero = minimum(mask), minimum(mask ^ 15)
            graphs += 1
            if full is None or zero is None:
                continue
            feasible += 1
            optima = []
            for b in range(1, 4):
                k = 1 | (1 << b)
                left, right = minimum(mask ^ k), minimum(mask ^ (15 ^ k))
                if left is not None and right is not None:
                    optima.append(left + right)
            assert optima and min(optima) <= full + zero
            informative += min(optima) == full + zero
    print(f"{graphs} weighted graphs, {feasible} feasible endpoint pairs, {informative} equality cases")


if __name__ == "__main__":
    main()

