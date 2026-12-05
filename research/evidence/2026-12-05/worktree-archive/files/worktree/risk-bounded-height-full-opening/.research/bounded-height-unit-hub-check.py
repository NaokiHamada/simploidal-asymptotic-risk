from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from random import Random
from runpy import run_path

oracle = run_path(str(Path(__file__).with_name('full-opening-unit-profile-bounded-height-check.py')))
Model = oracle['Model']
clones = oracle['clones']
lower = oracle['lower']
upper = oracle['upper']
subsets = oracle['subsets']
primes_after = oracle['primes_after']

def check(n_elem, triples, exhaustive_all):
    count = len(triples)
    ps = primes_after(max(count, 3), n_elem)
    base = tuple(sum(Q(1, ps[e]) for e in triple) for triple in triples)
    base += tuple(1-Q(1,p) for p in ps)
    budget = Q(n_elem,count)
    high_fee = Q(n_elem+1,count)
    margins = tuple(z for w in base for z in (w/count, (1-w)/count))
    fees = tuple(z for w in base for z in (w/count, high_fee))
    assert all(0 < z <= 1 for z in margins)
    model = Model(((Q(1),)*len(margins),), (Q(1),), margins, (Q(0),)*len(margins), fees)
    leaves = frozenset(range(len(margins)))
    assert upper(model)
    prime_bound = max(ps)
    for x in (*margins,*fees,budget):
        assert x.denominator <= count*prime_bound**3
        assert x.numerator <= max(n_elem+1, count*prime_bound**3)
    for i,p in enumerate(ps):
        assert fees[2*(count+i)].denominator % p == 0
    normal = {frozenset(2*i for i in s) for s in subsets(len(base))}
    if exhaustive_all:
        candidates = subsets(len(margins))
    else:
        # Exhaust primary-only subsets; sample every high-fee leaf with and without the other sites.
        candidates = normal | {frozenset({i}) for i in range(1,len(leaves),2)} | {
            leaves-{i} for i in range(1,len(leaves),2)} | {leaves}
    best = None
    valid_low_cost = 0
    for opened in candidates:
        fee = sum(fees[i] for i in opened)
        closed = leaves-opened
        margin = sum(margins[i] for i in closed)
        allowed = clones(model,opened)
        assert lower(model,closed) == max(0, margin-1)
        assert allowed == (margin <= 1)
        if allowed:
            best = fee if best is None else min(best,fee)
        if allowed and fee <= budget:
            assert all(i%2==0 for i in opened)
            chosen = {i//2 for i in opened}
            assert fee == budget
            assert all(count+i in chosen for i in range(n_elem))
            assert all(sum(i in chosen and e in tri for i,tri in enumerate(triples))==1
                       for e in range(n_elem))
            valid_low_cost += 1
    assert normal <= set(candidates)
    return best, valid_low_cost, len(candidates)

if __name__ == '__main__':
    yes = check(6,[(0,1,2),(3,4,5),(0,3,4)],False)
    no = check(6,[(0,1,2),(0,3,4),(0,1,5)],False)
    small = check(3,[(0,1,2)],True)
    assert yes[:2] == (2,1)
    assert no[:2] == (Q(112,55),0)
    assert small[:2] == (3,1)
    print('hand normalized exact cases',yes,no,small)
    rand = Random(480253)
    trials = modes = yes_cases = 0
    all_triples = list(combinations(range(6),3))
    for _ in range(12):
        triples = rand.sample(all_triples,rand.randrange(1,5))
        opt, valid, checked = check(6,triples,False)
        expected = sum(set(a).isdisjoint(b) for a,b in combinations(triples,2))
        assert valid == expected
        if expected:
            assert opt == Q(6,len(triples))
        trials += 1
        modes += checked
        yes_cases += bool(expected)
    print('seeded normalized cases, modes, yes cases',trials,modes,yes_cases)

