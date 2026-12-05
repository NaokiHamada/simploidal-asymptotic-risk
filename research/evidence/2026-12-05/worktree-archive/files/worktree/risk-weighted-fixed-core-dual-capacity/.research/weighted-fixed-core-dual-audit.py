from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import ceil, floor, gcd, lcm
from random import Random

ZERO = F(0)
ONE = F(1)
HALF = F(1, 2)
PRICES = (HALF, F(2, 3), ONE, F(3, 2), F(2), F(3))


def solve(rows):
    n = len(rows)
    tableau = [list(row) + [rhs] for row, rhs in rows]
    for k in range(n):
        pivot = next((i for i in range(k, n) if tableau[i][k]), None)
        if pivot is None:
            return None
        tableau[pivot], tableau[k] = tableau[k], tableau[pivot]
        unit = tableau[k][k]
        tableau[k] = [v / unit for v in tableau[k]]
        for i in range(n):
            if i != k and tableau[i][k]:
                scale = tableau[i][k]
                tableau[i] = [a - scale * b for a, b in zip(tableau[i], tableau[k])]
    return tuple(row[-1] for row in tableau)


def dual(weights, edges, raised, caps):
    n, m = len(weights), len(edges)
    incidence = tuple(tuple(F(i in (a, b)) for a, b, _ in edges) for i in range(n))
    inequalities = [(row, w) for row, w in zip(incidence, weights)]
    for row, w, cap in zip(incidence, weights, caps):
        if cap is not None:
            inequalities.append((tuple(-a for a in row), cap - w))
    inequalities.extend((tuple(-F(i == j) for i in range(m)), ZERO) for j in range(m))
    const = sum(w * k for w, k in zip(weights, raised))
    edge_values = tuple(d - raised[i] - raised[j] for i, j, d in edges)
    best = None
    for basis in combinations(inequalities, m):
        y = solve(basis)
        if y is None or any(sum(a * b for a, b in zip(row, y)) > rhs for row, rhs in inequalities):
            continue
        value = const + sum(g * v for g, v in zip(edge_values, y))
        if best is None or value > best:
            best = value
    return best


def attachment(rng):
    hi, lo = sorted(rng.choices(PRICES, k=2), reverse=True)
    a, b, p = (rng.randint(0, 4) for _ in range(3))
    f_hi, f_lo = (rng.randint(0, 2) for _ in range(2))
    if rng.randrange(2):
        return lambda r: hi * max(f_hi, a - r)
    # In a private pair, raising the expensive vertex beyond its
    # conditional floor saves at most one cheap unit per unit raised.
    def evaluate(r):
        x = max(f_hi, a - r)
        y = max(f_lo, b - r, p - x)
        return hi * x + lo * y
    return evaluate


def is_bipartite(n, edges):
    return any(all(sides[i] != sides[j] for i, j, _ in edges) for sides in product((0, 1), repeat=n))


def trial(weights, edges, floors, attachments, counts):
    n = len(weights)
    upper = max(4, *floors, *(d for _, _, d in edges))
    possible = [tuple(F(k, 2) for k in range(2*p, 2*upper+1)) for p in floors]
    vals = [dict((v, sum((g(v) for g in gs), ZERO)) for v in grid) for grid, gs in zip(possible, attachments)]
    internal = [tab[F(upper)] for tab in vals]
    private = sum(internal)
    f = tuple(min(v for v in grid if tab[v] == value) for grid, tab, value in zip(possible, vals, internal))
    m = tuple(F(ceil(t)) for t in f)
    cap_real = tuple(None if t == p else 2*(tab[t-HALF]-tab[t]) for t,p,tab in zip(f,floors,vals))
    cap_int = tuple(None if t == p else tab[t-ONE]-tab[t] for t,p,tab in zip(m,floors,vals))
    for grid, gs, tab in zip(possible, attachments, vals):
        for a, b in zip(grid, grid[1:]):
            assert 2 * sum(g((a+b)/2) for g in gs) == tab[a]+tab[b]
    interpolated = [dict((v, tab[v] if v.denominator == 1 else (tab[F(floor(v))]+tab[F(ceil(v))])/2) for v in grid)
                    for grid, tab in zip(possible, vals)]

    full_real = full_interpol = full_int = red_real = red_interpol = red_int = None
    z_star = y_star = None
    for k in product(*possible):
        if any(k[i]+k[j] < d for i,j,d in edges):
            continue
        linear = sum(w*v for w,v in zip(weights,k))
        real = linear + sum(g[v] for v,g in zip(k,vals))
        interp = linear + sum(g[v] for v,g in zip(k,interpolated))
        full_real = real if full_real is None else min(full_real,real)
        full_interpol = interp if full_interpol is None else min(full_interpol,interp)
        if all(v >= t for v,t in zip(k,f)):
            red_real = real if red_real is None else min(red_real,real)
        if all(v >= t for v,t in zip(k,m)) and (red_interpol is None or interp < red_interpol):
            red_interpol = interp
            z_star = k
        if all(v.denominator == 1 for v in k):
            if full_int is None or real < full_int:
                full_int = real
                y_star = k
            if all(v >= t for v,t in zip(k,m)):
                red_int = real if red_int is None else min(red_int,real)
    d_real = dual(weights,edges,f,cap_real)
    d_int = dual(weights,edges,m,cap_int)
    assert dual(weights,edges,f,(None,)*n)+private == red_real
    assert dual(weights,edges,m,(None,)*n)+private == red_interpol
    real_cert = d_real is not None and d_real+private == red_real
    int_cert = d_int is not None and d_int+private == red_interpol
    assert real_cert == (full_real == red_real)
    assert int_cert == (full_interpol == red_interpol)
    if int_cert:
        assert full_int == red_int
        clamped = tuple(min(ceil(z),max(floor(z),y)) for y,z in zip(y_star,z_star))
        assert all(v >= t for v,t in zip(clamped,m))
        assert all(clamped[i]+clamped[j]>=d for i,j,d in edges)
        optimal = sum(w*v+g[v] for w,v,g in zip(weights,clamped,vals))
        assert optimal == full_int
        counts["nontrivial_clamps"] += (clamped != y_star)
    counts["real_cert"] += real_cert
    counts["integer_cap_cert"] += int_cert
    counts["raised"] += f != floors
    if is_bipartite(n,edges):
        assert full_interpol == full_int and red_interpol == red_int
        assert int_cert == (full_int == red_int)
        counts["bipartite"] += 1
    else:
        counts["nonbipartite"] += 1
        counts["nonbipartite_sufficiency"] += int_cert
        counts["nonbipartite_necessity_failures"] += full_int == red_int and not int_cert
    return full_real,red_real,full_int,red_int,d_real,d_int


rng = Random(181_077)
counts = Counter()
for trial_number in range(1200):
    n = rng.choice((1,2,3,3))
    edges = [(i,j,F(rng.randint(1,4))) for i,j in combinations(range(n),2) if rng.random()<.65]
    floors = tuple(rng.randint(0,1) for _ in range(n))
    weights = tuple(rng.choices(PRICES,k=n))
    groups = [[attachment(rng) for _ in range(rng.randrange(3))] for _ in range(n)]
    trial(weights,edges,floors,groups,counts)
edge = [(0,1,ONE)]
upper_leaf = lambda k: max(ZERO, ONE-k)
records = Counter()
assert trial((F(2),F(3,2)),edge,(0,0),[[upper_leaf],[]],records)[:4] == (2,2,2,2)
assert trial((F(2),HALF),edge,(0,0),[[upper_leaf],[]],records)[:4] == (F(3,2),2,F(3,2),2)
triangle = [(0,1,ONE),(0,2,ONE),(1,2,ONE)]
assert trial((ONE,ONE,ONE),triangle,(0,0,0),[[lambda k: HALF*upper_leaf(k)],[],[]],records) == (F(7,4),2,2,2,F(7,4),F(7,4))
print("1200 exact rational fixed-core cases:", dict(counts))
print("Three named examples passed")


def vertices_of(rows, dimension):
    points = set()
    for basis in combinations(rows, dimension):
        x = solve(basis)
        if x is not None and all(sum(a*b for a,b in zip(row,x)) >= rhs for row,rhs in rows):
            points.add(x)
    return points


def coordinate(i, n):
    return tuple(F(j == i) for j in range(n))


def edge_row(i, j, n):
    return tuple(F(k in (i,j)) for k in range(n))


rng = Random(181173)
for _ in range(60):
    floors = [rng.randrange(2) for i in range(3)]
    root_floor = rng.randrange(2)
    demands = [rng.randrange(1,5) for i in range(3)]
    a, b = rng.randrange(1,5), rng.randrange(1,5)
    prices = rng.choices(PRICES, k=3)
    private = [(coordinate(i,3),F(floors[i])) for i in range(3)]
    private.extend(((edge_row(0,1,3),F(a)),(edge_row(1,2,3),F(b))))

    def value(x):
        return sum(w*y for w,y in zip(prices,x))

    internal = min(map(value,vertices_of(private,3)))
    whole = [((ZERO,*row),rhs) for row,rhs in private]
    whole.append((coordinate(0,4),F(root_floor)))
    whole.extend((edge_row(0,i+1,4),F(d)) for i,d in enumerate(demands))
    vertices = vertices_of(whole,4)
    assert all(2*v == int(2*v) for x in vertices for v in x)
    plateau = min(x[0] for x in vertices if value(x[1:]) == internal)
    table = {}
    for q in range(4*root_floor,17):
        k = F(q,4)
        conditional = private + [(coordinate(i,3),F(d)-k) for i,d in enumerate(demands)]
        table[k] = min(map(value,vertices_of(conditional,3)))
        if k.denominator == 1:
            integer_vectors = product(*(range(f,5) for f in floors))
            exact = min(
                value(x) for x in integer_vectors
                if x[0]+x[1] >= a and x[1]+x[2] >= b and all(v+k >= d for v,d in zip(x,demands))
            )
            assert table[k] == exact
    assert plateau == min(k for k,g in table.items() if g == internal)
    scale = lcm(*(w.denominator for w in prices))
    delta = F(reduce(gcd,(int(w*scale) for w in prices)), scale)
    for q in range(2*root_floor,8):
        k = F(q,2)
        end = k+HALF
        assert 2*table[k+F(1,4)] == table[k]+table[end]
        assert (2*(table[k]-table[end])/delta).denominator == 1
print("60 weighted three-private-vertex path cases passed exact basic-solution and integer enumeration checks")
