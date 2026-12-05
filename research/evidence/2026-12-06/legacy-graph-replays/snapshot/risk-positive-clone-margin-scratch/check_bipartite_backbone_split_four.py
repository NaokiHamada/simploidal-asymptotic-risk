from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from check_bipartite_backbone_private_openings import convolve, reciprocal, verify
from check_bipartite_backbone_two_unit_attachments import tail_signature
from directed_oracle import direct, sets


def attachment(privates, edges, tariffs, *, exhaust=True):
    sites = sorted(tariffs)
    maxima = tuple(max(tariffs[i]) for i in sites)
    assert all(maximum <= 2 for maximum in maxima) and sum(maxima) <= 4
    unit_sites = [i for i, m in zip(sites, maxima)
                  for _ in range(min(privates[i-1][0] - privates[i-1][2], m))]
    d = len(unit_sites)
    cap = sum(c for edge, c in edges.items() if 0 in edge)
    arcs = reciprocal(edges)
    bands = {}
    n = len(privates) + 1
    lower = [0, *(max(0, r - f) for r, _, f, _ in privates)]
    upper = [cap, *(r for r, _, _, _ in privates)]
    cuts = [{}, {}, {}]
    for i, j in product(range(1 << n), repeat=2):
        polarity = (i & 1) - (j & 1)
        if polarity == 0 and (i & 1):
            continue  # keep only root-free cuts for the feasibility surrogate below
        size = sum(upper[v] for v in range(1, n) if j >> v & 1)
        size -= sum(lower[v] for v in range(1, n) if i >> v & 1)
        size += sum(c for (u, v), c in arcs.items() if i >> u & 1 and not j >> v & 1)
        if polarity == -1:
            # For the separate-shore feasibility test the root column upper is cap.
            old = cuts[0].get(i, size + cap)
            cuts[0][i] = min(old, size + cap)
        row = cuts[polarity]
        row[i] = min(row.get(i, size), size)
    raw = [[], [], []]
    for mask in range(1 << d):
        for side in (0, 1, -1):
            raw[side].append(min(value + sum((mask >> k & 1) and (i >> v & 1)
                                         for k, v in enumerate(unit_sites))
                                 for i, value in cuts[side].items()))
    for levels in product(*(tariffs[i] for i in sites)):
        selected = dict(zip(sites, levels))
        keyed = [(r, s, f + selected.get(i, 0), 0)
                 for i, (r, s, f, d) in enumerate(privates, 1)]
        loads = [t for t in range(cap+1) if direct([(t, t, 0, 0), *keyed], arcs, ())]
        used = Counter()
        mask = 0
        for k, i in enumerate(unit_sites):
            used[i] += 1
            if used[i] <= selected[i]:
                mask |= 1 << k
        assert (raw[0][mask] == 0) == bool(loads)
        if loads:
            lo, hi = loads[0], loads[-1]
            assert loads == list(range(lo, hi+1))
            assert (lo, hi) == (-raw[-1][mask], raw[1][mask])
            bands[levels] = lo, hi, sum(tariffs[i][k] for i, k in zip(sites, levels)), mask
    if not bands:
        return {}, ()
    for (a, b, _, _), (c, e, _, _) in combinations(bands.values(), 2):
        assert max(a, c) <= min(b, e)
    a, b, baseline, base = min(bands.values(), key=lambda m: (m[2], m[3].bit_count()))
    low, high, _, _ = bands[maxima]
    exact = {t: min(p for x, y, p, _ in bands.values() if x <= t <= y)
             for t in range(low, high + 1)}
    observed = []
    if (0,) * len(sites) not in bands:
        for _, _, _, enabled in bands.values():
            if enabled.bit_count() == 1:
                assert raw[1][enabled] == raw[1][0] + 1
                assert raw[-1][enabled] == raw[-1][0] + 1

    def signature(tail, side):
        reverse = side < 0
        w = len(tail) - 1
        assert all(p <= q for p, q in zip(tail, tail[1:]))
        rank = [v - raw[side][0] for v in raw[side]]
        for x, y in product(range(1 << d), repeat=2):
            assert rank[x]+rank[y] >= rank[x|y]+rank[x&y]
        if w <= 2:
            return tail_signature(tail, reverse)
        if base == 0:
            exclusion = (1 << d)-1
            if w == 3 and d == 4:
                circuits = {m for m, rank_m in enumerate(rank) if rank_m < m.bit_count() and
                            all(rank[m ^ (1 << k)] == m.bit_count()-1 for k in range(d) if m >> k & 1)}
                assert len(circuits) == 1
                exclusion = circuits.pop()
                for k, h in combinations(range(d), 2):
                    if unit_sites[k] == unit_sites[h]:
                        assert (exclusion >> k & 1) == (exclusion >> h & 1)
                observed.append(('circuit', exclusion.bit_count()))
                allowable = lambda m: (m & exclusion) != exclusion
            else:
                assert w == d
                observed.append(('free', d))
                allowable = lambda m: True
            by_load = {}
            for mask in range(1 << d):
                if not allowable(mask):
                    continue
                count = mask.bit_count()
                assert rank[mask] == count
                price = sum(min(p for k, p in tariffs[i].items()
                                if k >= sum(unit_sites[j] == i for j in range(d) if mask >> j & 1))
                            for i in sites)
                count = w - count if reverse else count
                by_load[count] = min(by_load.get(count, price), price)
            assert by_load == dict(enumerate(tail[::-1] if reverse else tail))
            return by_load
        assert w == 3 and d == 4 and base.bit_count() == 1
        assert rank[-1] == 4 and rank[base] == 1
        observed.append(('infeas-free', 0))
        _, one, two, three = tail
        assert three >= one + two
        if two >= 2*one:
            unit, pair = (0, one), (0, two-one, three-one)
        else:
            unit, pair = (0, three-two), (0, one, two)
        result = convolve(tail_signature(unit, reverse), tail_signature(pair, reverse), 3)
        assert result == dict(enumerate(tail[::-1] if reverse else tail))
        return result

    left = signature(tuple(exact[t]-baseline for t in range(a, low-1, -1)), -1)
    right = signature(tuple(exact[t]-baseline for t in range(b, high+1)), 1)
    got = {}
    for l, t, r in product(left, range(b-a+1), right):
        q, p = low + l + t + r, baseline + left[l] + right[r]
        got[q] = min(got.get(q,p), p)
    assert got == exact
    return exact, tuple(observed)


def sample(rng, case):
    sizes = ((2,2),(2,1,1),(1,1,1,1))[case % 3]
    n = len(sizes)+1+rng.randrange(2)
    edges = {e:rng.randint(1,2) for e in combinations(range(n),2) if rng.randrange(3)}
    degree = [0]*n
    for (u,v), cap in edges.items():
        x = rng.randint(0,cap)
        degree[u] += x
        degree[v] += x
    private, fees = [], {}
    closed = (case % 4) == 0
    for i in range(1,n):
        delta = sizes[i-1] if i<=len(sizes) else 0
        free = rng.randrange(2)
        margin = degree[i] + rng.randrange(free+(0 if closed else delta)+1)
        private.append((margin,margin,free,delta))
        if delta:
            fee = Q(rng.randrange(6),rng.randint(1,4))
            fees[i] = {0:0, delta:fee}
            if delta == 2 and (case%5):
                fees[i][1] = fee*Q(rng.randrange(5),4)
    return private, edges, fees


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('count',type=int,nargs='?',default=400)
    args=parser.parse_args()
    # Four interchangeable singleton leaves compete for three root units.
    star = {**{(i,5):1 for i in range(1,5)}, (0,5):3}
    fee = {i:{0:0,1:Q(i,7)} for i in range(1,5)}
    costs, event = attachment([(1,1,0,1)]*4+[(4,4,0,0)], star, fee)
    assert event == (('circuit',4),)
    assert costs == {0:0,1:Q(1,7),2:Q(3,7),3:Q(6,7)}

    # Three units share a two-unit outlet; a fourth has a disjoint route.
    edges = {**{(i,4):1 for i in range(1,4)}, (0,4):2,
             (0,5):2,(0,6):2,(5,6):2}
    data = [(1,1,0,1)]*3 + [(3,3,0,0),(4,4,0,1),(2,2,0,0)]
    fee = {i:{0:0,1:Q(i,7)} for i in (1,2,3,5)}
    costs, event = attachment(data, edges, fee)
    assert event == (('circuit',3),)
    assert costs == {1:Q(5,7),2:0,3:Q(1,7),4:Q(3,7),5:Q(8,7)}

    # The cheapest feasible mode is the first tier of the second site.
    data = [(4,4,0,2),(2,2,0,2),(2,2,1,0)]
    edges = {(0,1):2,(0,2):1,(0,3):1,(1,3):2}
    fees = {1:{0:0,1:1,2:1},2:{0:0,1:Q(1,4),2:1}}
    costs, event = attachment(data, edges, fees)
    assert event == (('infeas-free',0),)
    assert costs == {0:2,1:Q(5,4),2:1,3:Q(1,4),4:Q(5,4)}

    rng = Random(291)
    hit, examples = Counter(), {}
    for index in range(args.count):
        case = sample(rng,index)
        ans, seen = attachment(*case)
        for event in seen:
            if event not in examples:
                examples[event] = case
                print(event, index, case, ans, flush=True)
        hit.update(seen)
    print(args.count, 'full exact clone load comparisons against split-four pair gadgets', sorted(hit.items()))


    binary_rng = Random(421)
    modes = 0
    for index in range(96):
        root_cases = [sample(binary_rng, 2*index+root) for root in range(2)]
        edge = binary_rng.randint(1,3)
        base_load = binary_rng.randint(0,edge)
        r = [base_load+binary_rng.randint(0,sum(c for e,c in edges.items() if 0 in e))
             for _,edges,_ in root_cases]
        backbone = [(value,value,0,2) for value in r]
        graph = {(0,1):edge}
        pieces = [(root,data,edges,{i:prices[max(prices)] for i,prices in tariffs.items()})
                  for root,(data,edges,tariffs) in enumerate(root_cases)]

        def binary_costs(data, edges, fees):
            levels = {i:{0:0,data[i-1][3]:price} for i,price in fees.items()}
            return attachment(data,edges,levels)[0]

        modes += verify(backbone,graph,{0:Q(1,5),1:Q(1,7)},pieces,binary_costs)
    print(96,'whole-backbone cases;',modes,'exact fixed modes')
