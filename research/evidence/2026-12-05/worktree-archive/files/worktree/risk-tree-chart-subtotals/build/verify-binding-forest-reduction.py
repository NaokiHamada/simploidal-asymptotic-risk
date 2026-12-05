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


def forest_minimum(floors, vertex_costs, pair_costs, target, cap):
    adjacent = [dict() for _ in floors]
    for (i,j), costs in pair_costs.items():
        binding = [(a,b) for a,b in costs if a/floors[i] + b/floors[j] > target]
        if not binding:
            continue
        adjacent[i][j] = binding
        adjacent[j][i] = [(b,a) for a,b in binding]
    pending=set(range(len(floors)))
    total=0
    while pending:
        root=min(pending)
        pending.remove(root)
        order=[root]
        parents={root:None}
        for i in order:
            for j in adjacent[i]:
                if j==parents[i]:
                    continue
                assert j in pending, "binding graph is not a forest"
                pending.remove(j)
                order.append(j)
                parents[j]=i
        index={i:p for p,i in enumerate(order)}
        children=[[] for _ in order]
        edges=[[] for _ in order]
        for j in order[1:]:
            i=parents[j]
            children[index[i]].append(index[j])
            edges[index[j]]=adjacent[i][j]
        local_floor=[floors[i] for i in order]
        local_cap=cap-sum(floors)+sum(local_floor)
        local=minimum_tree_budget(children,local_floor,[vertex_costs[i] for i in order],
                                  edges,target,local_cap)
        if local is None:
            return None
        total+=local
    return total if total<=cap else None


def exhaustive(floors, vertices, pairs, target, cap):
    minimum=cap+1
    extra=cap-sum(floors)
    for offsets in product(range(extra+1),repeat=len(floors)):
        if sum(floors)+sum(offsets)>=minimum:
            continue
        ns=[a+b for a,b in zip(floors,offsets,strict=True)]
        if all(a/n<=target for a,n in zip(vertices,ns,strict=True)) and all(
            a/ns[i]+b/ns[j] <= target for (i,j), costs in pairs.items() for a,b in costs
        ):
            minimum=sum(ns)
    return minimum if minimum<=cap else None


rng=Random(15027)
feasible=0
for _ in range(380):
    n=rng.randrange(3,7)
    floors=[rng.randrange(1,3) for _ in range(n)]
    target=F(rng.randrange(2,12),rng.randrange(1,8))
    vertex=[F(rng.randrange(6),rng.randrange(1,8)) for _ in range(n)]
    cap=sum(floors)+rng.randrange(7)
    pairs={(rng.randrange(j),j):[(F(rng.randrange(1,8),rng.randrange(1,8)),
                                F(rng.randrange(1,8),rng.randrange(1,8)))]
           for j in range(1,n)}
    missing=[(i,j) for j in range(n) for i in range(j) if (i,j) not in pairs]
    rng.shuffle(missing)
    for edge in missing[:rng.randrange(1,len(missing)+1)]:
        pairs[edge]=[(target/8,target/8)]
    predicted=forest_minimum(floors,vertex,pairs,target,cap)
    assert predicted==exhaustive(floors,vertex,pairs,target,cap)
    feasible+=predicted is not None
print(f"380 cyclic input layouts reduced to forests and matched exact enumeration; {feasible} feasible")
