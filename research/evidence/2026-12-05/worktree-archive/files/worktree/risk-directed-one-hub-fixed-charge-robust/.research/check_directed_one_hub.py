from collections import deque
from fractions import Fraction as Q
from itertools import combinations,product
from random import Random


def sets(items,limit=None):
    items=list(items)
    for k in range(1+(len(items) if limit is None else min(limit,len(items)))):
        yield from combinations(items,k)


def direct(data,arcs,S):
    # Data: (left margin, right margin, free diagonal, offered diagonal).
    n=len(data)
    s,t=2*n,2*n+1
    total=sum(a for a,_,_,_ in data)
    if total != sum(b for _,b,_,_ in data):
        return False
    adj=[dict() for _ in range(2*n+2)]

    def add(u,v,c):
        adj[u][v],adj[v][u]=c,0

    for v,(a,b,c,d) in enumerate(data):
        add(s,v,a)
        add(n+v,t,b)
        add(v,n+v,c+(d if v in S else 0))
    for (u,v),c in arcs.items():
        add(u,n+v,c)
    while total:
        pred={s:s}
        queue=deque([s])
        while queue and t not in pred:
            u=queue.popleft()
            for v,w in adj[u].items():
                if w and v not in pred:
                    pred[v]=u
                    queue.append(v)
        if t not in pred:
            return False
        path,v=[],t
        while v!=s:
            u=pred[v]
            path.append((u,v))
            v=u
        amount=min(adj[u][v] for u,v in path)
        for u,v in path:
            adj[u][v]-=amount
            adj[v][u]+=amount
        total-=amount
    return True


def exact(data,arcs,fees,limit=None):
    return min((sum(fees[u] for u in S) for S in sets(
                (u for u,p in enumerate(fees) if p is not None),limit)
                if direct(data,arcs,S)),default=None)


def reduction(weights,target,reverse=None):
    data=[(target,target,0,0)]
    fees=[None]
    groups=[]
    arcs={}
    for i,w in enumerate(weights):
        a,k,d,j=range(4*i+1,4*i+5)
        groups.append([a,k,d,j])
        data.extend([(w,w,0,w),(w,w,w,0),(w,w,w,0),(w,w,0,w)])
        fees.extend([1,None,None,1])
        cycle=[(0,a),(a,k),(k,d),(d,0)]
        arcs.update({e:w for e in cycle+[(j,k),(k,j)]})
        if reverse is not None:
            arcs.update({(v,u):reverse for u,v in cycle})
    return data,arcs,groups,fees


def dp(data,arcs,groups,fees):
    upper_out,upper_in,free,paid=data[0]
    if sum(a for a,_,_,_ in data)!=sum(b for _,b,_,_ in data):
        return None
    state={0:0}
    total_shift=0
    for G in groups:
        # x from hub to group, y from group to hub.
        shift=sum(data[v][1]-data[v][0] for v in G)
        total_shift+=shift
        rename={v:i for i,v in enumerate([0,*G])}
        local_arcs={(rename[u],rename[v]):c for (u,v),c in arcs.items() if u in rename and v in rename}
        local={}
        for x in range(upper_out+1):
            y=x-shift
            if y<0 or y>upper_in:
                continue
            D=[(x,y,0,0)]+[data[v] for v in G]
            value=exact(D,local_arcs,[None]+[fees[v] for v in G])
            if value is not None:
                local[x]=value
        nxt={}
        for a,c in state.items():
            for b,d in local.items():
                if a+b<=upper_out:
                    nxt[a+b]=min(nxt.get(a+b,c+d),c+d)
        state=nxt
    choices=[]
    for x,c in state.items():
        y=x-total_shift
        if not 0<=y<=upper_in:
            continue
        remainder=upper_out-x
        assert remainder==upper_in-y
        if remainder<=free:
            choices.append(c)
        elif remainder<=free+paid and fees[0] is not None:
            choices.append(c+fees[0])
    return min(choices,default=None)


def symmetric_unequal(data,arcs,groups,fees):
    values=list(data)
    prices=list(fees)
    components=[list(block) for block in groups]
    owner={v:i for i,block in enumerate(groups) for v in block}
    edges={}
    for (u,v),cap in arcs.items():
        if arcs.get((v,u))==cap:
            edges[u,v]=cap
            continue
        sink,source=len(values),len(values)+1
        values.extend([(0,cap,0,0),(cap,0,0,0)])
        prices.extend([None,None])
        components[owner[u if u else v]].extend([sink,source])
        for a,b in ((u,sink),(sink,source),(source,v)):
            edges[a,b]=edges[b,a]=cap
    return values,edges,components,prices

def test():
    targets=0
    for m in range(1,4):
        for weights in product((1,2,3),repeat=m):
            sums={sum(weights[i] for i in S) for S in sets(range(m))}
            for B in range(sum(weights)+1):
                data,arcs,G,fees=reduction(weights,B)
                result=exact(data,arcs,fees)
                assert result==dp(data,arcs,G,fees)
                assert result is not None and result<=2*m
                assert (result<=m)==(B in sums)
                targets+=1

    # Positive but asymmetric reverse capacities give a genuine gap.
    for q in (Q(i,20) for i in range(21)):
        data,arcs,G,fees=reduction([1],q,Q(1,10))
        if Q(1,5)<q<Q(9,10):
            assert exact(data,arcs,fees,1) is None
        if q in (0,1):
            assert exact(data,arcs,fees,1)==1

    additional=0
    for weights in ((2,2),(1,2,3),(2,3,5),(2**201+1,2**198+1)):
        total=sum(weights)
        subset_sums={sum(weights[i] for i in S) for S in sets(range(len(weights)))}
        estimates=range(total+1) if total<50 else [weights[0],weights[0]+1]
        for B in estimates:
            # Scaling gives positive integer asymmetric reverse caps.
            scale=4*len(weights)+1
            D,E,_,fees0=reduction([w*scale for w in weights],B*scale,1)
            result=exact(D,E,fees0)
            assert result is not None and result<=2*len(weights)
            assert (result<=len(weights))==(B in subset_sums)
            original=reduction(weights,B)
            D,E,parts,ff=symmetric_unequal(*original)
            assert all(E[v,u]==c for (u,v),c in E.items())
            assert all(sum(D[i][0]-D[i][1] for i in C)==0 for C in parts)
            result=exact(D,E,ff)
            assert result is not None and result<=2*len(weights)
            assert (result<=len(weights))==(B in subset_sums)
            additional+=1
    # Balanced root globally, but individual private imbalances cancel.
    D=[(1,1,0,0),(0,1,0,0),(1,0,0,0)]
    E={(0,1):1,(1,0):1,(0,2):1,(2,0):1}
    assert exact(D,E,[None]*3)==0
    assert dp(D,E,[[1],[2]],[None]*3)==0
    assert not direct([(1,1,0,0),(0,1,0,0)],{(0,1):1,(1,0):1},())

    rng=Random(235)
    passed=0
    for i in range(80):
        G=[[1,2],[3,4]]
        E={(u,v):rng.randrange(3) for C in G for u in [0,*C] for v in [0,*C] if u!=v}
        D=[]
        fees=[]
        known={e:rng.randrange(cap+1) for e,cap in E.items()}
        for v in range(5):
            # Some instances come from known asymmetric directed witnesses.
            if i%2==0:
                diag=rng.randrange(3)
                L=diag+sum(load for (u,w),load in known.items() if u==v)
                R=diag+sum(load for (u,w),load in known.items() if w==v)
            else:
                L,R=rng.randrange(5),rng.randrange(5)
            c=rng.randrange(min(L,R)+1)
            b=rng.randrange(min(L,R)-c+1)
            D.append((L,R,c,b))
            fees.append(None if rng.randrange(4)==0 else Q(rng.randrange(7),rng.randrange(1,8)))
        truth=exact(D,E,fees)
        assert dp(D,E,G,fees)==truth
        if truth is not None:
            passed+=1
    print(f"{targets} exact directed subset-sum targets, {additional} robust/symmetric-unequal targets, "
          f"imbalance cancellation, and 80 directed oracle comparisons ({passed} feasible) passed")


if __name__=="__main__":
    test()
