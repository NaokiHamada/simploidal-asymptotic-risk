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


from scipy.optimize import linprog

def relaxed_tree(parent, floors, vertices, edges, target, cap):
    n = len(floors)
    upper = [f+cap-sum(floors) for f in floors]
    A, b = [[1]*n+[0]*n], [float(cap)]
    for i, (l,h) in enumerate(zip(floors,upper,strict=True)):
        for k in range(l,h):
            slope=F(1,k+1)-F(1,k)
            row=[0]*(2*n)
            row[i],row[n+i]=float(slope),-1
            A.append(row)
            b.append(float(k*slope-F(1,k)))
        row=[0]*(2*n)
        row[n+i]=float(vertices[i])
        A.append(row)
        b.append(float(target))
        if i:
            for a, coeff in edges[i]:
                row=[0]*(2*n)
                row[n+parent[i]],row[n+i]=float(a),float(coeff)
                A.append(row)
                b.append(float(target))
    best = None
    bounds = [*zip(floors,upper,strict=True),*[(1/h,1/l) for l,h in zip(floors,upper,strict=True)]]
    for root in range(floors[0],upper[0]+1):
        bounds[0]=(root,root)
        res=linprog([1]*n+[0]*n,A_ub=A,b_ub=b,bounds=bounds,method="highs")
        if res.success:
            best=res.fun if best is None else min(res.fun,best)
        else:
            assert res.status==2, res.message
    return best

rng=Random(13508)
checked=feasible=relaxation_gaps=0
for _ in range(215):
    n=rng.randrange(2,7)
    floors=[rng.randrange(1,3) for _ in range(n)]
    parent=[-1]+[rng.randrange(i) for i in range(1,n)]
    children=[[] for _ in parent]
    for i in range(1,n):
        children[parent[i]].append(i)
    vertices=[F(rng.randrange(5),rng.randrange(1,5)) for _ in floors]
    edges=[[]]+[[(F(rng.randrange(1,8),rng.randrange(1,7)),
                   F(rng.randrange(1,8),rng.randrange(1,7))) for _ in range(rng.randrange(1,4))]
                 for i in range(1,n)]
    target=F(rng.randrange(3,14),rng.randrange(2,7))
    cap=sum(floors)+rng.randrange(7)
    actual=minimum_tree_budget(children,floors,vertices,edges,target,cap)
    expected=enumerate_minimum(parent,floors,vertices,edges,target,cap)
    assert actual==expected
    relaxed=relaxed_tree(parent,floors,vertices,edges,target,cap)
    if relaxed is None:
        assert actual is None
    else:
        clipped=ceil(relaxed-1e-7)
        if actual is not None:
            assert clipped <= actual
            relaxation_gaps += actual > clipped
        rounded_limit=clipped+n-2
        if rounded_limit<=cap:
            assert actual is not None and actual <= rounded_limit
    checked+=1
    feasible+=actual is not None
print(f"{checked} tree relaxations checked; {feasible} feasible integer budgets and {relaxation_gaps} strict rounding gaps")
