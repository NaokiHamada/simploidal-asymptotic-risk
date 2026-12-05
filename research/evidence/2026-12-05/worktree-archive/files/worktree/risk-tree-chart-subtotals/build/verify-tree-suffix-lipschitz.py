from fractions import Fraction as F
from itertools import product
from math import ceil
from random import Random


def minimum_tree_budget(children, floors, vertex_coefficients, edge_coefficients, target, cap):
    counts = len(floors)
    largest = [floor + cap-sum(floors) for floor in floors]
    messages = [None] * counts

    for node in range(counts-1, -1, -1):
        minimum = [cap+1] * (largest[node]-floors[node]+2)
        least_local = max(floors[node], ceil(vertex_coefficients[node]/target))
        for own in range(largest[node], least_local-1, -1):
            cost = own
            for child in children[node]:
                first = floors[child]
                for a, b in edge_coefficients[child]:
                    residual = target - a/own
                    if residual <= 0:
                        first = largest[child]+1
                        break
                    first = max(first, ceil(b/residual))
                if first > largest[child]:
                    cost = cap+1
                    break
                cost += messages[child][first-floors[child]]
            offset = own-floors[node]
            minimum[offset] = min(cost, minimum[offset+1])
        if least_local <= largest[node]:
            for own in range(floors[node], least_local):
                minimum[own-floors[node]]=minimum[least_local-floors[node]]
        messages[node] = minimum
    return messages[0][0] if messages[0][0] <= cap else None


def enumerate_minimum(parent, floors, vertices, edge_coefficients, target, cap):
    smallest = cap+1
    extra=cap-sum(floors)
    for offsets in product(range(extra+1), repeat=len(floors)):
        total=sum(floors)+sum(offsets)
        if total >= smallest:
            continue
        rows=[x+z for x,z in zip(floors,offsets,strict=True)]
        if any(coef/row > target for coef,row in zip(vertices,rows,strict=True)):
            continue
        if any(a/rows[parent[i]]+b/rows[i]>target
               for i in range(1,len(floors)) for a,b in edge_coefficients[i]):
            continue
        smallest=total
    return smallest if smallest <= cap else None


def compressed(values, left, right, a, b, query):
    if b == a:
        return [(left,right,0,a)]
    if b-a == right-left:
        return [(left,right,1,a)]
    middle=(left+right)//2
    value=query(middle)
    return compressed(values,left,middle,a,value,query)+compressed(values,middle,right,value,b,query)


rng=Random(65169)
checks=finite_intervals=queried=available=0
for _ in range(190):
    n=rng.randrange(2,6)
    floors=[rng.randrange(1,3) for _ in range(n)]
    parent=[-1]+[rng.randrange(i) for i in range(1,n)]
    children=[[] for _ in floors]
    for i in range(1,n):
        children[parent[i]].append(i)
    unary=[F(rng.randrange(4),4) for _ in floors]
    edges=[[]]+[[(F(rng.randrange(1,8),4),F(rng.randrange(1,8),4))] for _ in floors[1:]]
    cap=sum(floors)+rng.randrange(4,10)
    target=F(rng.randrange(3,11),8)
    extra=cap-sum(floors)
    results=[minimum_tree_budget(children,[t,*floors[1:]],unary,edges,target,cap)
             for t in range(floors[0],floors[0]+extra+1)]
    finite=[result for result in results if result is not None]
    if not finite:
        continue
    assert finite == results[:len(finite)]
    assert all(b-a in (0,1) for a,b in zip(finite,finite[1:]))
    used=set()

    def q(i):
        used.add(i)
        return finite[i]

    r=compressed(finite,0,len(finite)-1,q(0),q(len(finite)-1),q)
    for l,h,slope,a in r:
        assert all(finite[i]==a+slope*(i-l) for i in range(l,h+1))
    finite_intervals+=1
    checks+=len(finite)
    queried+=len(used)
    available+=len(finite)
print(f"{finite_intervals} finite message ranges and {checks} thresholds checked. Exact compression read {queried}/{available} entries.")

N=10**100
cutoff=2*N//3
touched=set()
def leaf(t):
    touched.add(t)
    return max(t,cutoff)
r=compressed(None,1,N,leaf(1),leaf(N),leaf)
assert all(a==leaf(l) and a+(h-l)*slope==leaf(h) for l,h,slope,a in r)
print(f"An exact 101-digit leaf range uses {len(touched)} evaluations and {len(r)} verified intervals.")
