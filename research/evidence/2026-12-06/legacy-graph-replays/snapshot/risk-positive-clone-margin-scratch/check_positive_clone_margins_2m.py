from fractions import Fraction as Q
from itertools import product

from directed_oracle import direct,exact,reduction,sets


def positive_simulation(data,arcs,groups,fees,eps):
    values=list(data)
    prices=list(fees)
    components=[list(block) for block in groups]
    owner={v:i for i,block in enumerate(groups) for v in block}
    capacities={}
    for (u,v),cap in arcs.items():
        if arcs.get((v,u))==cap:
            capacities[u,v]=cap
            continue
        P,Qv=len(values),len(values)+1
        values.extend([(eps,cap+eps,eps,0),(cap+eps,eps,eps,0)])
        prices.extend([None,None])
        components[owner[u if u else v]].extend([P,Qv])
        for a,b in ((u,P),(P,Qv),(Qv,v)):
            capacities[a,b]=capacities[b,a]=cap
    return values,capacities,components,prices


def single_chain(w,eps):
    # Integer-scaled exact enumeration of all six directed loads.
    observed=set()
    cases=0
    for up,pu,pq,qp,qv,vq in product(range(w+1),range(eps+1),range(eps+1),
                                      range(w+1),range(w+1),range(eps+1)):
        dp=eps-pu-pq
        dq=eps-vq-pq
        if not (0<=dp<=eps and 0<=dq<=eps and
                up+qp+dp==w+eps and qp+qv+dq==w+eps):
            continue
        x=up-pu
        assert x==qv-vq and pq-qp==x-w
        assert 0<=x<=w and 0<=pu<=min(eps,w-x) and 0<=vq<=min(eps,w-x)
        observed.add((x,pu,vq))
        cases+=1
    expected={(x,a,b) for x in range(w+1) for a in range(min(eps,w-x)+1)
              for b in range(min(eps,w-x)+1)}
    assert observed==expected
    return cases


def symmetric_connected(data,arcs,groups):
    assert all(c==arcs[v,u] for (u,v),c in arcs.items())
    for G in groups:
        assert sum(data[v][0]-data[v][1] for v in G)==0
        reached={G[0]}
        work=list(reached)
        while work:
            x=work.pop()
            for y in G:
                if y not in reached and (x,y) in arcs:
                    reached.add(y)
                    work.append(y)
        assert reached==set(G)


def test():
    chains=sum(single_chain(w,eps) for w in range(3,9) for eps in (1,2))
    local=0
    for w in (1,2,3):
        eps=Q(1,5)
        for j in range(20*w+6):
            t=Q(j,20)
            orig=reduction([w],t)
            data,arcs,groups,fees=positive_simulation(*orig,eps)
            a_open=direct(data,arcs,(1,))
            b_open=direct(data,arcs,(4,))
            assert a_open == (0<=t<=2*eps),(w,t,a_open)
            assert b_open == (w-2*eps<=t<=w+eps),(w,t,b_open)
            assert not direct(data,arcs,())
            local+=1

    # For m=w=1 the larger perturbation can overlap the two port bands.
    # This artificial rational target does not belong to the source problem.
    overlap=positive_simulation(*reduction([1],Q(1,2)),Q(1,3))
    assert direct(overlap[0],overlap[1],(1,))
    assert direct(overlap[0],overlap[1],(4,))
    src=0
    for m in range(1,4):
        for weights in product((1,2,3),repeat=m):
            sums={sum(weights[i] for i in S) for S in sets(range(m))}
            delta=2*m+1
            for B in range(1,sum(weights)):
                orig=reduction(weights,B)
                data,arcs,groups,fees=positive_simulation(*orig,Q(1,delta))
                assert all(a>0 and b>0 for a,b,c,d in data)
                symmetric_connected(data,arcs,groups)
                optimum=exact(data,arcs,fees)
                assert optimum==m+(B not in sums),(weights,B,optimum)
                scaled=[tuple(int(delta*x) for x in row) for row in data]
                edges={e:int(delta*cap) for e,cap in arcs.items()}
                assert exact(scaled,edges,fees)==optimum
                src+=1

    weights=(2**180+1,2**177+1)
    for B,wanted in ((weights[0],2),(weights[0]+1,3)):
        orig=reduction(weights,B)
        data,arcs,groups,fees=positive_simulation(*orig,Q(1,5))
        symmetric_connected(data,arcs,groups)
        assert exact(data,arcs,fees)==wanted

    print(f"{chains} exact admissible chain assignments, {local} local port tests and "
          f"{src} positive-margin subset-sum targets (rational and integral) passed, plus 2 wide targets")


if __name__=="__main__":
    test()
