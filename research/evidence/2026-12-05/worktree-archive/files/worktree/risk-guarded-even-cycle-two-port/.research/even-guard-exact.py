from itertools import combinations, product
from random import Random


def cycle(start, size):
    return [(start+i,start+(i+1)%size) for i in range(size)]


def edge_covers(edges, selected):
    return all(i in selected or j in selected for i,j in edges)


def minimum(private, edges, port_state):
    for n in range(len(private)+1):
        for chosen in combinations(private,n):
            if edge_covers(edges,set(chosen)|port_state):
                return n
    raise AssertionError('the full private set covers all gadget edges')


def gadget(main, guard, attachments=(0,1)):
    h=2*main
    p=h+2*guard
    q=p+1
    a,b=attachments
    return cycle(0,h)+cycle(h,2*guard)+[(a,h),(b,h),(p,a),(q,b)]


def construct(main,guard,p,q):
    a=set(range(0,2*main,2))
    b=set(range(1,2*main,2))
    protected=set(range(2*main,2*(main+guard),2))
    if q:
        return protected|a
    if p:
        return protected|b
    return protected|a|{1}


for half in range(2,8):
    edges=cycle(0,2*half)
    shores={frozenset(range(0,2*half,2)),frozenset(range(1,2*half,2))}
    covers={frozenset(c) for c in combinations(range(2*half),half) if edge_covers(edges,set(c))}
    assert covers==shores

for main,guard in product(range(2,5),repeat=2):
    private=tuple(range(2*(main+guard)))
    edges=gadget(main,guard)
    for p,q in product(range(2),repeat=2):
        selected={len(private)+i for i,bit in enumerate((p,q)) if bit}
        answer=minimum(private,edges,selected)
        witness=construct(main,guard,p,q)
        assert answer==len(witness)==main+guard+(not p and not q)
        assert edge_covers(edges,witness|selected)

# Same-shore attachment gives a constant instead of an uncovered-port penalty.
edges=gadget(3,2,(0,2))
assert minimum(tuple(range(10)),edges,set())==5

rng=Random(72519)
for main,guard in ((3,2),(2,3)):
    private=tuple(range(10))
    edges=gadget(main,guard)
    for _ in range(100):
        labels=list(range(12))
        rng.shuffle(labels)
        renamed=[(labels[a],labels[b]) for a,b in edges]
        for p,q in product(range(2),repeat=2):
            selected={labels[10+i] for i,bit in enumerate((p,q)) if bit}
            witness={labels[v] for v in construct(main,guard,p,q)}
            assert minimum(tuple(labels[:10]),renamed,selected)==len(witness)==5+(not p and not q)
            assert edge_covers(renamed,witness|selected)
print('six cycle lengths have exactly the two minimum shores')
print('nine coupled-cycle size pairs: 36 exact states and witnesses')
print('C6+C4 and C4+C6: 200 relabelings x four exact states and witnesses')
print('same-shore attachment counterexample: constant cost five')

attachment_cases = 0
for main, guard in product(range(2, 4), repeat=2):
    private = tuple(range(2 * (main + guard)))
    for a, b in combinations(range(2 * main), 2):
        edges = gadget(main, guard, (a, b))
        for p, q in product(range(2), repeat=2):
            ports = {len(private) + j for j, bit in enumerate((p, q)) if bit}
            expected = main + guard + (not p and not q and (a - b) % 2)
            assert minimum(private, edges, ports) == expected
            attachment_cases += 1
print(f"{attachment_cases} exact states across all distinct attachment pairs")
