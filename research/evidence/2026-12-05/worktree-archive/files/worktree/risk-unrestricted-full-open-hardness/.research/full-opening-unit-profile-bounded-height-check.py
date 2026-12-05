from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path
from random import Random
from runpy import run_path

oracle = run_path(str(Path(__file__).with_name('full-opening-set-cover-check.py')))
Model, clones, lower, upper = (oracle[k] for k in ('Model', 'clones', 'lower', 'upper'))
subsets = oracle['subsets']

def primes_after(lower_bound, n):
    answer = []
    p = lower_bound + 1
    while len(answer) < n:
        if all(p % d for d in range(2, isqrt(p) + 1)):
            answer.append(p)
        p += 1
    return answer

def replay(m, triples, call_clone=True):
    assert m > 0 and triples
    primes = primes_after(max(len(triples),3), m)
    weights = tuple(sum(Q(1, primes[e]) for e in tri) for tri in triples)
    weights += tuple(1-Q(1,p) for p in primes)
    margin = tuple(z for w in weights for z in (w, 1-w))
    model = Model(((Q(1),)*len(margin),), (Q(len(triples)),), margin,
                  (Q(0),)*len(margin), tuple(z for w in weights for z in (w, Q(0))))
    assert all(0 < z < 1 for z in margin) and sum(margin) == len(weights)
    assert upper(model)
    all_leaves = frozenset(range(len(margin)))
    cover_modes = saturation_modes = 0
    best = None
    for modes in subsets(len(weights)):
        indices = frozenset(2*i for i in modes)
        weight = sum(weights[i] for i in modes)
        is_exact_cover = ((modes & set(range(len(triples),len(weights))))
                          == set(range(len(triples),len(weights)))
                          and all(sum(i in modes and e in tri
                                      for i,tri in enumerate(triples)) == 1
                                  for e in range(m)))
        assert (weight == m) == is_exact_cover
        cover_modes += is_exact_cover
        if call_clone:
            possible = clones(model,indices)
            assert possible == (weight >= m)
            assert lower(model,all_leaves-indices) == max(0, m-weight)
        else:
            possible = weight >= m
        saturation_modes += possible
        if possible and (best is None or weight < best):
            best = weight
    return best, cover_modes, saturation_modes, 2**len(weights)

if __name__=='__main__':
    yes = replay(6,[(0,1,2),(3,4,5),(0,3,4)])
    no = replay(6,[(0,1,2),(0,3,4),(0,1,5)])
    impossible = replay(6,[(0,1,2)])
    assert yes[0] == 6 and yes[1] == 1
    assert no[0] > 6 and no[1] == 0
    assert impossible[0] is None and impossible[1] == 0
    print('hand triples exact, feasible noncover, and missing element', yes, no, impossible)
    rng=Random(257391)
    stats=[0,0,0,0,0]
    for m,n in [(3,1)] + [(6,2+i%3) for i in range(22)] + [(9,2+i%2) for i in range(8)]:
        triples=rng.sample(list(combinations(range(m),3)),n)
        optimum, witnesses, feasible, tested=replay(m,triples)
        assert (optimum == m) == bool(witnesses)
        stats[0]+=1
        stats[1]+=optimum is not None
        stats[2]+=witnesses
        stats[3]+=feasible
        stats[4]+=tested
    print('seeded cases, feasible cases, exact covers, feasible modes, total modes', stats)


