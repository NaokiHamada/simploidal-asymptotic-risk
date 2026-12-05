from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from directed_oracle import direct
from check_vertex_disjoint_odd_cycle_support import adjacency, odd_cycles


def pairs(cycle):
    return [tuple(sorted((u,v))) for u,v in zip(cycle, cycle[1:]+cycle[:1])]


def rotate(cycle, v):
    i=cycle.index(v)
    return cycle[i:]+cycle[:i]


def adjust(cap, selected):
    values={e:Q(2*m-1,2) for e,m in cap.items()}
    margins={v:sum(x for e,x in values.items() if v in e) for e in cap for v in e}
    assert all(x.denominator==1 for x in margins.values())
    assert all(x-Q(1,2)==cap[e]-1 for e,x in values.items())
    def flip(trail):
        for i,e in enumerate(trail):
            values[e]+=Q(1,2) if i%2==0 else -Q(1,2)
            assert 0<=values[e]<=cap[e]
    live=[c for c in selected if len(c)%2]
    for c in selected:
        if len(c)%2==0:
            flip(pairs(c))
    while True:
        overlap=next(((i,j,min(set(a)&set(b))) for (i,a),(j,b) in combinations(enumerate(live),2)
                      if set(a)&set(b)),None)
        if overlap is None:
            break
        i,j,v=overlap
        trail=pairs(rotate(live[i],v))+pairs(rotate(live[j],v))
        assert len(trail)==len(set(trail))
        flip(trail)
        del live[j]
        del live[i]
    edges={e for e,x in values.items() if x.denominator!=1}
    assert edges=={e for c in live for e in pairs(c)}
    assert sum(map(len,live))==len({v for c in live for v in c})
    assert all(sum(x for e,x in values.items() if v in e)==d for v,d in margins.items())
    return live


def gadget(fee):
    expensive=fee/2
    edges=[(1,2,Q(0)),(0,1,expensive),(0,2,expensive),(1,3,expensive),(2,3,expensive)]
    prices={}
    for flags in product((0,1),repeat=len(edges)):
        degree=[0]*4
        price=0
        for selected,(u,v,charge) in zip(flags,edges):
            degree[u]+=selected
            degree[v]+=selected
            price+=selected*charge
        if degree[1]==degree[2]==1 and degree[3]<=1:
            d=degree[0]
            prices[d]=min(prices.get(d,price),price)
    return prices


if __name__=="__main__":
    bowtie=[(0,1,2),(0,3,4),(5,6,7)]
    # Overlap at all five vertices, with no common edge.
    multishare=[(0,1,2,3,4),(0,2,4,1,3)]
    assert adjust({e:3 for c in bowtie for e in pairs(c)},bowtie)==[(5,6,7)]
    assert adjust({e:3 for c in multishare for e in pairs(c)},multishare)==[]
    rng=Random(272)
    for j in range(200):
        chosen=[]
        capacities={}
        for k in range(15):
            c=tuple(rng.sample(range(11),rng.randrange(3,7)))
            if any(e in capacities for e in pairs(c)):
                continue
            capacities.update({e:rng.randrange(1,5) for e in pairs(c)})
            chosen.append(c)
        adjust(capacities,chosen)
        p=Q(j%12,1+j//12)
        assert gadget(p)=={0:0,1:p,2:p}

    undirected=list(combinations(range(5),2))
    for mask in range(1<<len(undirected)):
        graph=adjacency(5,[e for i,e in enumerate(undirected) if mask>>i&1])
        assert odd_cycles(graph,True)==odd_cycles(graph,False)

    tri={(u,v):3 if (v-u)%3==1 else 1 for u in range(3) for v in range(3) if u!=v}
    assert direct([(3,3,0,0)]*3,tri,())
    trimmed={e:min(c,tri[e[::-1]]) for e,c in tri.items()}
    assert not direct([(3,3,0,0)]*3,trimmed,())
    print("200 exact half-cap/gadget controls, bowtie and all-vertex overlaps, 1024 odd-cycle listings, unequal-opposite-cap control")
