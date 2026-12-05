from itertools import combinations, product
from random import Random


def covers(edges, selected):
    return all(i in selected or j in selected for i, j in edges)


def optimum(width, edges, required=()):
    required = set(required)
    rest = set(range(width)) - required
    for k in range(len(rest)+1):
        for chosen in combinations(rest, k):
            witness = required | set(chosen)
            if covers(edges, witness):
                return len(witness)
    raise AssertionError('the full set is feasible')


def implication_conflict(k, edges, force_a, force_b):
    outgoing = [set() for _ in range(k)]
    for i, j in edges:
        # Partner j on B has index j-k. x_j <= x_i.
        outgoing[j-k].add(i)
    reachable = set(force_a)
    pending = list(force_a)
    while pending:
        for j in outgoing[pending.pop()] - reachable:
            reachable.add(j)
            pending.append(j)
    return bool(reachable & {j-k for j in force_b})


rng = Random(197617)
cases = 0
for width in range(1,6):
    for _ in range(60):
        edges = {(i,i+width) for i in range(width)}
        edges.update((i,j+width) for i in range(width) for j in range(width) if rng.randrange(3) == 0)
        force_a = tuple(i for i in range(width) if rng.randrange(2))
        force_b = tuple(i+width for i in range(width) if rng.randrange(2))
        actual = tuple(optimum(2*width,edges,(force_a if not p else ())+(force_b if not q else ())) for p,q in product(range(2),repeat=2))
        conflict = implication_conflict(width,edges,force_a,force_b)
        assert actual[1:] == (width,)*3
        assert (actual[0] > width) == conflict
        if conflict:
            assert actual[0] <= width+min(len(force_a),len(force_b))
            if min(len(force_a),len(force_b)) == 1:
                assert actual[0] == width+1
        cases += 1

# Connected bipartite matching support alone does not force a conflict.
assert not implication_conflict(2,{(0,2),(1,3),(0,3)},[0],[3])
assert optimum(4,{(0,2),(1,3),(0,3)},[0,3]) == 2
# The increase can exceed one when both attachment sets have size > 1.
square = set(product((0,1),(2,3)))
assert optimum(4,square,range(4)) == 4

guard_square = set(product((4,5),(6,7)))
interior = square|guard_square|{(4,0),(4,2)}
attach = {(8,0),(9,2)}
assert covers(interior,{0,1,4,5})
assert {(0,2),(4,0),(4,2)} <= interior  # An actual private triangle.

def lifted_private(p,q):
    guard={4,5}
    first={0,1}
    second={2,3}
    return guard | (first|{2} if not p and not q else first if q else second)

for _ in range(100):
    labels=list(range(10))
    rng.shuffle(labels)
    private = {labels[v] for v in range(8)}
    edges = {(labels[i],labels[j]) for i,j in interior|attach}
    for p,q in product(range(2),repeat=2):
        outer = ({labels[8]} if p else set()) | ({labels[9]} if q else set())
        costs = [k for k in range(9) if any(covers(edges,outer|set(c)) for c in combinations(private,k))]
        witness = {labels[v] for v in lifted_private(p,q)}
        assert min(costs) == len(witness) == 4 + (not p and not q)
        assert covers(edges,outer|witness)

# Exhaust all simple external graphs on two ports and two isolated outside
# vertices, against exhaustive whole-graph covers rather than a table sum.
port_core = (8,9,10,11)
arc_options = list(combinations(port_core,2))
for mask in range(1<<len(arc_options)):
    hard = {edge for i,edge in enumerate(arc_options) if mask & (1<<i)}
    actual = optimum(12,interior|attach|hard)
    reduced = {(port_core.index(i),port_core.index(j)) for i,j in hard|{(8,9)}}
    assert actual == 4+optimum(4,reduced)

print(f'{cases} balanced matching supports, 1200 port states')
print('100 relabelings, 400 exact private tables/witnesses, 64 exhaustive external graphs')
print('connected nonconflict and penalty-two counterexamples checked')