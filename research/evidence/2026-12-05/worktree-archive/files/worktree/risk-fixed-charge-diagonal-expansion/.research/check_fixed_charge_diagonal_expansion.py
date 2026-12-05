from functools import lru_cache
from itertools import product
from math import inf
from random import Random


def saturated_cost(r, edges, c, b, prices):
    n = len(r)

    @lru_cache(None)
    def visit(row, remaining):
        if row == n:
            return 0 if not any(remaining) else inf
        limits = [
            min(r[row], remaining[j]) if (row, j) in edges else
            min(remaining[j], c[row]+b[row]) if row == j else 0
            for j in range(n)
        ]
        return min(
            (prices[row]*max(0, amounts[row]-c[row])
             + visit(row+1, tuple(v-w for v, w in zip(remaining, amounts)))
             for amounts in product(*(range(limit+1) for limit in limits))
             if sum(amounts) == r[row]),
            default=inf,
        )

    return visit(0, tuple(r))


def evaluate_star(weights, center, prices):
    n = len(weights)
    edges = {(i, n) for i in range(n)} | {(n, i) for i in range(n)}
    r = [*weights, center]
    c = [0]*(n+1)
    target = sum(weights)-center
    exact_cost = equality = inf
    for flags in product((0, 1), repeat=n):
        b = [a*f for a, f in zip(weights, flags)]
        feasible = saturated_cost(r, edges, c, [*b, 0], c) != inf
        assert feasible == (sum(b) >= target)
        cost = sum(p*f for p, f in zip(prices, flags))
        if feasible:
            exact_cost = min(exact_cost, cost)
        if sum(b) == target:
            equality = min(equality, cost)

    dp = [0]+[inf]*target
    for a, p in zip(weights, prices):
        nxt = dp.copy()
        for s, value in enumerate(dp):
            t = min(target, s+a)
            nxt[t] = min(nxt[t], value+p)
        dp = nxt
    assert dp[-1] == exact_cost
    if prices == weights:
        assert (exact_cost <= target) == (equality == target)
    return exact_cost


def test_binary_paid(r, edges, c, offers, costs):
    fixed = inf
    for mask in product((0, 1), repeat=len(r)):
        if any(x > cap for x, cap in zip(mask, offers)):
            continue
        if saturated_cost(r, edges, c, mask, [0]*len(r)) != inf:
            fixed = min(fixed, sum(f*p for f, p in zip(mask, costs)))
    assert fixed == saturated_cost(r, edges, c, offers, costs)


def run():
    assert evaluate_star([2, 3], 4, [2, 3]) == 2
    assert evaluate_star([2, 3], 1, [2, 3]) == 5
    for prices in ([0, 4, 3], [1, 2, 3], [3, 3, 0]):
        for weights in product(range(1, 4), repeat=3):
            for center in range(1, sum(weights)):
                evaluate_star(list(weights), center, prices)
    rng = Random(213)
    for _ in range(90):
        weights = [rng.randint(1, 4) for _ in range(rng.randint(2, 4))]
        evaluate_star(weights, rng.randrange(1, sum(weights)), weights)
    for _ in range(512):
        n = rng.randint(1, 4)
        r = [rng.randint(0, 3) for _ in range(n)]
        c = [rng.randint(0, m) for m in r]
        offers = [rng.randint(0, min(1, m-f)) for f, m in zip(c, r)]
        edges = {(i, j) for i in range(n) for j in range(n) if i != j and rng.randrange(2)}
        test_binary_paid(r, edges, c, offers, [rng.randint(0, 5) for _ in range(n)])
    print("497 star instances and 512 unit-capacity cores passed exact transportation checks")


if __name__ == "__main__":
    run()
