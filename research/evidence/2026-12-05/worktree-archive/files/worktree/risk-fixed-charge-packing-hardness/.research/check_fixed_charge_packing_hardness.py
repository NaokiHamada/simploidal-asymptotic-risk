from collections import deque
from fractions import Fraction
from itertools import combinations, product
from random import Random


def can_saturate(family, universe, opened, scale):
    m, n = len(family), len(family)+len(universe)
    elements = {v: m+i for i,v in enumerate(sorted(universe))}
    s,t = 2*n,2*n+1
    residual = [dict() for _ in range(2*n+2)]

    def arc(i, j, capacity):
        residual[i][j], residual[j][i] = capacity, 0

    remaining = scale*(3*m+len(universe))
    for i in range(n):
        margin = 3*scale if i < m else scale
        arc(s,i,margin)
        arc(n+i,t,margin)
        if i in opened:
            arc(i,n+i,margin)
    for i,group in enumerate(family):
        for value in group:
            j = elements[value]
            arc(i,n+j,remaining)
            arc(j,n+i,remaining)
    while remaining:
        parent = {s:s}
        queue = deque([s])
        while queue and t not in parent:
            i = queue.popleft()
            for j,cap in residual[i].items():
                if cap and j not in parent:
                    parent[j] = i
                    queue.append(j)
        if t not in parent:
            return False
        route, j = [], t
        while j != s:
            route.append((parent[j],j))
            j = parent[j]
        amount = min(residual[i][j] for i,j in route)
        for i,j in route:
            residual[i][j] -= amount
            residual[j][i] += amount
        remaining -= amount
    return True


def pack(family, indices):
    members = [family[i] for i in indices]
    return len(set().union(*members)) == 3*len(indices)


def verify(family, universe, scale):
    m = len(family)
    covered = set().union(*family) == universe
    feasible = []
    for mask in range(1 << m):
        closed = [i for i in range(m) if mask & (1 << i)]
        opened = set(range(m)) - set(closed)
        possible = can_saturate(family,universe,opened,scale)
        assert possible == (covered and pack(family,closed))
        if possible:
            feasible.append(len(opened))
    if not covered:
        assert not feasible
        return None
    optimum = min(feasible)
    largest = max(k for k in range(m+1)
                  if any(pack(family,indices) for indices in combinations(range(m),k)))
    assert optimum == m-largest
    return optimum


def tripartite(triples, q):
    return [{(j, t) for j,t in enumerate(triple)} for triple in triples], set(product(range(3),range(q)))


def run():
    no = [(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
    for scale in (Fraction(1),Fraction(2,3)):
        assert verify(*tripartite(no,2),scale) == 3
        assert verify(*tripartite(no+[(1,1,1)],2),scale) == 3
        assert verify(*tripartite([(0,0,0)],2),scale) is None

    rng = Random(217)
    cases, queries = 0, 0
    all_binary = list(product(range(2),repeat=3))
    for mask in range(1 << len(all_binary)):
        triples = [t for i,t in enumerate(all_binary) if mask & (1 << i)]
        verify(*tripartite(triples,2), Fraction(1,2))
        cases += 1
        queries += 1 << len(triples)
    for _ in range(100):
        n = rng.randint(3,8)
        possible = list(combinations(range(n),3))
        groups = [set(s) for s in rng.sample(possible,rng.randint(0,min(7,len(possible))))]
        verify(groups,set(range(n)),Fraction(rng.randint(1,3),5))
        cases += 1
        queries += 1 << len(groups)
    print(f"{cases} exact rational families and {queries} subsets passed, plus matched/no-match/missing-label examples")


if __name__ == "__main__":
    run()
