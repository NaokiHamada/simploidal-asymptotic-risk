from itertools import combinations,product
from random import Random

from bridge_oracle import direct,edge


def charges(data,fees,vertices,degrees):
    q=0
    chosen=set()
    for v,load in zip(vertices,degrees):
        r,c,b=data[v]
        deficit=r-load
        if deficit<0 or deficit>c+b or deficit>c and fees[v] is None:
            return None
        if deficit>c:
            chosen.add(v)
            q+=fees[v]
    return q,chosen


def dp(data,caps,paths,fees):
    stages=[{(0,0):(0,set(),{})}]
    for path in paths:
        edges=[edge(i,j) for i,j in zip(path,path[1:])]
        bounds=[min(caps[e],data[e[0]][0],data[e[1]][0]) for e in edges]
        table={}
        for x,p,q,y in product(*(range(U+1) for U in bounds)):
            result=charges(data,fees,path[1:-1],[x+p,p+q,q+y])
            if result is None:
                continue
            cost,chosen=result
            if (x,y) not in table or cost<table[x,y][0]:
                table[x,y]=(cost,chosen,dict(zip(edges,(x,p,q,y))))
        after={}
        for (a,b),(v,S,G) in stages[-1].items():
            for (x,y),(w,T,E) in table.items():
                left,right=a+x,b+y
                if left>data[0][0] or right>data[1][0]:
                    continue
                if (left,right) not in after or v+w<after[left,right][0]:
                    after[left,right]=(v+w,S|T,G|E)
        stages.append(after)
    out=None
    for (a,b),(v,S,G) in stages[-1].items():
        result=charges(data,fees,[0,1],[a,b])
        if result is None:
            continue
        cost,opened=result
        if out is None or v+cost<out[0]:
            out=(v+cost,S|opened,G)
    if out is not None:
        cost,chosen,witness=out
        assert sum(fees[i] for i in chosen)==cost
        assert set(witness)==set(caps)
        assert all(0<=x<=caps[e] for e,x in witness.items())
        for u,(r,c,b) in enumerate(data):
            degree=sum(t for e,t in witness.items() if u in e)
            assert 0<=r-degree<=c+(b if u in chosen else 0)
    return out


def exact(data,caps,fees):
    eligible=[i for i,f in enumerate(fees) if f is not None]
    return min((sum(fees[v] for v in S)
                for j in range(len(eligible)+1) for S in combinations(eligible,j)
                if direct(data,caps,S,0)),default=None)


def graph(m):
    return [(0,2+3*i,3+3*i,4+3*i,1) for i in range(m)]


def reduction(weights,target):
    paths=graph(len(weights))
    data=[(target,0,0),(sum(weights)-target,0,0)]
    fees=[None,None]
    caps={}
    for path,w in zip(paths,weights):
        data.extend([(2*w,0,2*w),(w,0,0),(2*w,0,2*w)])
        fees.extend([1,None,1])
        caps.update({edge(i,j):w for i,j in zip(path,path[1:])})
    return data,caps,paths,fees


def run():
    exact_reductions=0
    for m in range(1,5):
        for weights in product(range(1,4),repeat=m):
            sums={sum(w for bit,w in enumerate(weights) if mode & (1<<bit)) for mode in range(1<<m)}
            for B in range(sum(weights)+1):
                data,caps,paths,fees=reduction(weights,B)
                result=dp(data,caps,paths,fees)
                assert result is not None and result[0]<=2*m
                assert (result is not None and result[0]<=m)==(B in sums)
                if result is not None and result[0]==m:
                    _,opened,witness=result
                    assert all(
                        (witness[edge(0,path[1])],witness[edge(path[-2],1)]) in ((0,w),(w,0))
                        for path,w in zip(paths,weights))
                if m<=2:
                    assert (result and result[0])==exact(data,caps,fees)
                exact_reductions+=1

    # Exact doubled max flow with binary-wide positive item weights.
    weights=[2**151+1,2**150+1]
    for B,yes in [(weights[0],True),(weights[0]+1,False)]:
        data,caps,_,fees=reduction(weights,B)
        truth=exact(data,caps,fees)
        assert truth is not None and truth<=4
        assert (truth<=2)==yes

    rng=Random(228)
    for _ in range(64):
        m=rng.randint(1,3)
        paths=graph(m)
        caps={edge(i,j):rng.randrange(5) for path in paths for i,j in zip(path,path[1:])}
        data=[]
        fees=[]
        for _ in range(2+3*m):
            r=rng.randrange(5)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((r,c,b))
            fees.append(None if rng.randrange(4)==0 else rng.randrange(8))
        solution=dp(data,caps,paths,fees)
        assert (solution and solution[0])==exact(data,caps,fees)
    print(f"{exact_reductions} SUBSET SUM target checks and 64 arbitrary band optimum checks passed, plus wide exact cases")


if __name__=="__main__":
    run()
