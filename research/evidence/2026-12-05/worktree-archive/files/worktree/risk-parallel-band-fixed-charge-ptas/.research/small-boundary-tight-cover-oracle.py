from fractions import Fraction
from itertools import combinations

def powerset(vertices):
    for k in range(len(vertices) + 1):
        yield from combinations(vertices, k)

def ports(s, j, k):
    offset=j%3
    return frozenset((offset if offset<2 else r%2, (j+r)%s) for r in range(k))

for s in (10,11):
    a=frozenset((0,i) for i in range(s))
    b=frozenset((1,i) for i in range(s))
    all_ports=[ports(s,j,k) for j in range(s) for k in (3,4)]
    def objective(chosen):
        return len(chosen)+5*s+sum(not chosen&part for part in all_ports)
    # Independent direct clique counting, independent of the production
    # table and reconstruction code.
    value=min(objective(fixed|set(m)) for fixed,opt in ((a,b),(b,a)) for m in powerset(sorted(opt)))
    assert value==6*s+3
    assert objective(a|{(1,1),(1,4),(1,7)})==value
    print(s, 'exact distinct masks', 2**(s+1)-1, 'cover',value,'increment',9*s+value,'total',72*s+9*s+value)
for left,right in combinations(range(4),2):
    reciprocal_faces=[Fraction(1,2)]*(left+right)+[Fraction(1)]*(16-left-right)
    assert sum(reciprocal_faces)/16==1-Fraction(left+right,32)

