from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

oracle = run_path(str(Path(__file__).with_name('full-opening-set-cover-check.py')))
Model = oracle['Model']
clones = oracle['clones']
lower = oracle['lower']
upper = oracle['upper']
subsets = oracle['subsets']
Z = Q(0)

def audit(cap, hub, leaf, pairs, prices, eligible):
    count = len(leaf)
    whole = frozenset(range(count))
    treatments = tuple(a for a in subsets(count) if a <= eligible)
    b = {a: tuple(op if i in a else cl for i,(cl,op) in enumerate(pairs)) for a in treatments}
    modes = {a: Model(cap,hub,leaf,tuple(r-d for r,d in zip(leaf,b[a])),prices) for a in treatments}
    deficits = {a: lower(modes[a],whole) for a in treatments}
    valid = {a for a in treatments if clones(modes[a],frozenset())}
    fixed_upper = upper(modes[frozenset()])
    assert valid == {a for a in treatments if fixed_upper and deficits[a] == 0}
    for a in treatments:
        for c in treatments:
            assert deficits[a] + deficits[c] <= deficits[a|c] + deficits[a&c]
        for i in eligible-a:
            delta = deficits[a] - deficits[a|{i}]
            assert 0 <= delta <= pairs[i][0]-pairs[i][1]
    if not valid:
        return False,False,None
    compulsory = frozenset(i for i in eligible if not any(i not in a for a in valid))
    # The production preprocessing may only force a subset of obligatory choices.
    forced = frozenset(i for i in eligible if pairs[i][0] > min(leaf[i],sum(row[i] for row in cap)))
    assert forced <= compulsory
    current = forced | frozenset(i for i in eligible if prices[i]==0)
    cost = lambda a: sum((prices[i] for i in a),Z)
    opt_open = min((a for a in valid if current <= a),key=cost)
    opt_left = opt_open-current
    k = max((pairs[i][0]-pairs[i][1] for i in eligible-current),default=1)
    ratio = Z
    delt = lambda a,j: deficits[a]-deficits[a|{j}]
    shares = {j:Z for j in opt_left}
    previous_gains = {j:delt(current,j) for j in opt_left}
    incumbent = cost(current)
    count_steps=0
    while deficits[current]:
        pick = min((i for i in eligible-current if delt(current,i)), key=lambda i:(prices[i]/delt(current,i),i))
        next_set = current|{pick}
        next_ratio = prices[pick]/delt(current,pick)
        assert next_ratio >= ratio
        assert deficits[current] <= sum(previous_gains.values())
        for j, d in previous_gains.items():
            next_gain = delt(next_set,j)
            assert next_gain <= d <= k
            assert next_ratio*d <= prices[j]
            shares[j] += next_ratio*(d-next_gain)
        previous_gains = {j:delt(next_set,j) for j in opt_left}
        ratio = next_ratio
        current = next_set
        count_steps+=1
    assert current in valid and not any(previous_gains.values())
    greedy = cost(current)
    assert greedy-incumbent <= sum(shares.values())
    harmonic = sum((Q(1,r) for r in range(1,k+1)),Z)
    for j, share in shares.items():
        assert share <= prices[j]*harmonic
    if count_steps:
        assert greedy <= cost(opt_open)*harmonic
    return True,greedy>cost(opt_open),(greedy,cost(opt_open),k)

def stress_partial():
    bounds=((0,0),(1,0),(1,1),(2,0),(2,1),(2,2))
    stats=[0,0,0]
    for entries in product((0,1),repeat=4):
        for hub in product(range(3),repeat=2):
            for b in product(bounds,repeat=2):
                answer=audit((entries[:2],entries[2:]), hub,(2,2),b,(Q(1,2),Q(3,2)),frozenset({0,1}))
                stats[0]+=1
                stats[1]+=answer[0]
                stats[2]+=answer[1]
    print('exhaustive 2×2 partial',stats)
    random=Random(2923627)
    stats=[0,0,0]
    for _ in range(210):
        n=random.randrange(2,6)
        h=random.randrange(1,4)
        leaf=tuple(random.randrange(1,9) for _ in range(n))
        pairs=tuple((cl,max(0,cl-random.randrange(5))) for cl in (random.randrange(1,r+1) for r in leaf))
        cap=tuple(tuple(random.randrange(0,7) for _ in leaf) for _ in range(h))
        hub=tuple(random.randrange(1,10) for _ in range(h))
        prices=tuple(Q(random.randrange(8),random.randrange(1,6)) for _ in leaf)
        eligible=frozenset(i for i in range(n) if random.randrange(5))
        answer=audit(cap,hub,leaf,pairs,prices,eligible)
        stats[0]+=1
        stats[1]+=answer[0]
        stats[2]+=answer[1]
    print('seeded partial with large bounds, rational/free/fixed fees',stats)

def stress_tight():
    for k in range(2,8):
        margin=(k,)+(1,)*k
        prices=(Q(1),)+tuple(Q(999,r*1000) for r in range(1,k+1))
        mode=audit(((k,)*(k+1),),(k,),margin,tuple((r,0) for r in margin),prices,frozenset(range(k+1)))
        harmonic = sum(Q(1,r) for r in range(1,k+1))
        assert mode==(True,True,(Q(999,1000)*harmonic,Q(1),k))
        print('tight scaled harmonic',k,mode[2][0])

def stress_hardness():
    universe=tuple(product((0,1),repeat=3))
    count=mode_count=0
    for selected in subsets(len(universe)):
        triples=tuple(universe[i] for i in sorted(selected))
        if not triples:
            continue
        hubs=tuple(set((j,x) for t in triples for j,x in enumerate(t)))
        if max(sum(t[j]==x for t in triples) for j,x in hubs)>3:
            continue
        n=len(triples)
        mode=Model(tuple(tuple(int(t[j]==x) for t in triples) for j,x in hubs),
                   (1,)*len(hubs),(3,)*n,(0,)*n,(1,)*n)
        states=subsets(n)
        matching=lambda m: all(len({triples[i][j] for i in m})==len(m) for j in range(3))
        all_triples=frozenset(range(n))
        nu=max(len(a) for a in states if matching(a))
        assert n <= 7*nu
        best=n
        for a in states:
            valid=clones(mode,a)
            closed=all_triples-a
            assert valid==matching(closed)
            if valid:
                best=min(best,len(a))
                assert len(a)-(n-nu)==nu-len(closed)
        assert best==n-nu and best<=6*nu
        count+=1
        mode_count+=len(states)
    print('3DM-3 exhaustive nonempty subinstances, modes',count,mode_count)

if __name__=='__main__':
    stress_tight()
    stress_partial()
    stress_hardness()

