from itertools import combinations, product
from directed_oracle import direct


def reduction(q, triples):
    resources=2*q
    n=len(triples)
    margin=2*n+3
    free=[(margin,margin,margin,0)]*(3*resources)
    sites=[(2,2,0,2)]*n
    arcs={}
    for u in range(resources):
        a,b,c=3*u,3*u+1,3*u+2
        arcs[a,b]=arcs[b,c]=1
    for j,(x,y,z) in enumerate(triples):
        v=3*resources+j
        y+=q
        arcs[3*x+2,v]=arcs[3*y+2,v]=arcs[v,3*z]=arcs[v,3*y]=1
    paid=tuple(range(3*resources,3*resources+n))
    shore={3*u+1 for u in range(resources)}|set(paid)
    assert all((u in shore)!=(v in shore) for u,v in arcs)
    assert all(x==1 for x in arcs.values())
    assert all(sum(c for e,c in arcs.items() if i in e)<=2*margin for i in range(len(free)))
    assert all(sum(c for (a,b),c in arcs.items() if i==a)==sum(c for (a,b),c in arcs.items() if i==b)==2
               for i in paid)
    return free+sites,arcs,paid


def verify(q, triples):
    mode, arcs, paid = reduction(q, triples)
    assert direct(mode,arcs,paid)
    observed=0
    for closed in combinations(range(len(paid)),q):
        selected=[triples[i] for i in closed]
        expected=all(len({s[j] for s in selected})==q for j in range(3))
        result=direct(mode,arcs,tuple(p for i,p in enumerate(paid) if i not in closed))
        assert result==expected
        observed+=1
    if len(paid)>q:
        assert not direct(mode,arcs,paid[q+1:])
    return observed


if __name__ == "__main__":
    inputs=tuple(product(range(2),repeat=3))
    instances=modes=0
    for size in range(2,len(inputs)+1):
        for triples in combinations(inputs,size):
            modes+=verify(2,triples)
            instances+=1
    print(instances,"exact q=2 reduction instances,",modes,"threshold modes, all-open and free-buffer capacity controls")
