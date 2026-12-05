from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

api=run_path(str(Path(__file__).with_name('bounded-scc-repairs-check.py')))
components,dag_tokens,brute,audit=(api[k] for k in ('components','tokens','brute','audit'))

def choose_feedback(n,arcs,vertices=None):
    vertices=tuple(range(n)) if vertices is None else tuple(vertices)
    for count in range(len(vertices)+1):
        for group in combinations(vertices,count):
            removed=set(group)
            groups,_=components(n,{e:c for e,c in arcs.items() if not removed.intersection(e)})
            if all(len(s)==1 for s in groups):
                return removed
    raise AssertionError('deleting every vertex must work')

def check_flow(flow,arcs,balance):
    out=[0]*len(balance)
    cost=0
    for (a,b),x in flow.items():
        assert 0<=x<len(arcs[a,b])
        out[a]+=x
        out[b]-=x
        cost+=arcs[a,b][x]
    assert tuple(out)==tuple(balance)
    return cost

def feedback(n,arcs,balance,removed,trace=None):
    k=sum(max(0,x) for x in balance)
    if not k:
        return 0,{}
    assert sum(balance)==0
    s,t=n,n+1
    graph={e:p[:k+1] for e,p in arcs.items()}
    for v,x in enumerate(balance):
        if x>0: graph[s,v]=(0,)*(x+1)
        if x<0: graph[v,t]=(0,)*(1-x)
    incident=tuple((e,c) for e,c in graph.items() if removed.intersection(e))
    dag={e:c for e,c in graph.items() if not removed.intersection(e)}
    assert all(len(g)==1 for g in components(n+2,dag)[0])
    I=[0]*(n+2); O=I.copy()
    fixed={}
    winner=None

    def enumerate_incident(j,fee):
        nonlocal winner
        if j<len(incident):
            (u,v),prices=incident[j]
            for x,p in enumerate(prices):
                if u in removed and O[u]+x>k: break
                if v in removed and I[v]+x>k: break
                O[u]+=x; I[v]+=x
                if x: fixed[u,v]=x
                enumerate_incident(j+1,fee+p)
                if x: del fixed[u,v]
                O[u]-=x; I[v]-=x
            return
        if any(I[v]!=O[v] for v in removed): return
        ensure=[I[v]-O[v] for v in range(n+2)]
        ensure[s]+=k; ensure[t]-=k
        assert not any(ensure[v] for v in removed)
        h=sum(max(0,z) for z in ensure)
        assert h<=k*(1+len(removed))
        if trace is not None: trace.add(h)
        rs,rt=n+2,n+3
        edges=dag.copy()
        for v,z in enumerate(ensure):
            if z>0: edges[rs,v]=(0,)*(z+1)
            if z<0: edges[v,rt]=(0,)*(1-z)
        result=dag_tokens(n+4,edges,rs,rt,h)
        if result is None: return
        total=fee+result[0]
        if winner is None or total<winner[0]:
            loads={e:x for e,x in (fixed|result[1]).items() if e in arcs}
            assert check_flow(loads,arcs,balance)==total
            winner=total,loads

    enumerate_incident(0,0)
    return winner

def in_parts(n,arcs,s,t,k,labels=None):
    if k==0: return 0,{}
    sk,tk=n,n+1
    graph=arcs|{(sk,s):(0,)*(k+1),(t,tk):(0,)*(k+1)}
    groups,idx=components(n+2,graph)
    local=[]; external=[]
    for i,vs in enumerate(groups):
        inner={e:c for e,c in graph.items() if idx[e[0]]==idx[e[1]]==i}
        tag={v for v in vs if v in labels} if labels is not None else choose_feedback(n+2,inner,vs)
        assert all(len(b)==1 for b in components(n+2,{e:c for e,c in inner.items() if not tag.intersection(e)})[0])
        local.append((tag,inner))
        external.append(tuple((e,c) for e,c in graph.items() if idx[e[0]]==i and idx[e[1]]!=i))
    @lru_cache(None)
    def solve(state):
        if all(v==tk for v in state): return 0,{}
        first=min(idx[v] for v in state if v!=tk)
        now=[v for v in state if idx[v]==first]
        waiting=[v for v in state if idx[v]!=first]
        winner=None
        for choices in product(range(len(external[first])),repeat=len(now)):
            seen={i:choices.count(i) for i in set(choices)}
            if any(x>=len(external[first][i][1]) for i,x in seen.items()): continue
            bal=[now.count(v) for v in range(n+2)]
            cost=0; outgoing={}; moved=waiting.copy()
            for j,x in seen.items():
                (u,v),prices=external[first][j]
                bal[u]-=x
                cost+=prices[x]
                outgoing[u,v]=x
                moved.extend([v]*x)
            tag,orig=local[first]
            inside=feedback(n+2,orig,bal,tag)
            if inside is None: continue
            after=solve(tuple(sorted(moved)))
            if after is None: continue
            total=cost+inside[0]+after[0]
            if winner is None or total<winner[0]:
                assert not (outgoing.keys() & inside[1].keys()) and not ((outgoing.keys()|inside[1].keys())&after[1].keys())
                winner=total,outgoing|inside[1]|after[1]
        return winner
    found=solve((sk,)*k)
    if found is None: return None
    values={e:x for e,x in found[1].items() if e in arcs}
    balance=tuple(k if v==s else -k if v==t else 0 for v in range(n))
    assert check_flow(values,arcs,balance)==found[0]
    return found[0],values

def controls():
    k=3; just=(0,Q(1,6),Q(4,9),Q(2,3))
    chain={}
    for a in (0,4,8):
        for b in range(a+1,a+4):
            chain[a,b]=chain[b,a]=just
    chain[2,5]=chain[6,9]=(0,)*(k+1)
    # Three reciprocal star components, each size four and feedback set one.
    qset={0,4,8}
    assert sorted(map(len,components(12,chain)[0]))==[4,4,4]
    assert in_parts(12,chain,1,10,k,qset)[0]==6*just[k]
    path={(i,i+1):just for i in range(5)}
    values=set()
    assert feedback(6,path,(3,0,0,0,0,-3),{1,4},values)[0]==5*just[k]
    assert 9 in values
    H=2**160
    modes={(0,0):((0,0),(3,10)),(0,1):((0,0),(3,1)),(1,0):((H+3,0),),(1,1):((H+3,0),)}
    F={(0,0):3,(0,1):0,(1,0):0,(1,1):H}
    audit.__globals__['tokens']=in_parts
    cost,S,q,p,flow=audit((3,H),(3,H),modes,F)
    assert (cost,S,q,p)==(1,3,2,(-3,)) and flow[3,1]==3
    print('three large relative SCCs, exact adjusted-supply bound, and 160-bit clone repair passed')

if __name__=='__main__':
    controls()
    rng=Random(418296)
    stats=[0,0,0,0]
    for rep in range(186):
        n=rng.randrange(2,6); k=rng.randrange(1,5)
        all_edges=[(a,b) for a,b in product(range(n),repeat=2) if a!=b]
        rng.shuffle(all_edges); arcs={}
        for e in all_edges[:rng.randrange(min(7,len(all_edges))+1)]:
            cost=[Q(0)]
            for _ in range(rng.randrange(1,min(k,3)+1)):
                cost.append(cost[-1]+Q(rng.randrange(7),rng.randrange(1,5)))
            arcs[e]=tuple(cost)
        balance=tuple(k if i==0 else -k if i==n-1 else 0 for i in range(n))
        Qset=choose_feedback(n,arcs)
        one=feedback(n,arcs,balance,Qset); many=in_parts(n,arcs,0,n-1,k)
        expected=brute(n,arcs,0,n-1,k)
        assert (None if one is None else one[0])==expected==(None if many is None else many[0])
        stats[0]+=1; stats[1]+=expected is not None; stats[2]+=bool(Qset); stats[3]=max(stats[3],len(Qset))
    print('nonlinear networks / feasible / nonempty feedback set / max set',stats)
    stats=[0,0,0,0]
    for rep in range(74):
        n=rng.randrange(1,4); row=[0]*n; col=[0]*n; modes={}
        for a,b in product(range(n),repeat=2):
            if rng.randrange(5)==0: continue
            m=rng.randrange(3)
            options=tuple(sorted({(m+rng.randrange(3),Q(rng.randrange(8),rng.randrange(1,7)))
                                  for _ in range(rng.randrange(1,4))}))
            modes[a,b]=options
            x=rng.randrange(max(c for c,p in options)+1); row[a]+=x; col[b]+=x
        if rep%19==0: row[0]+=1
        opt,S,q,pins,flows=audit(row,col,modes)
        stats[0]+=1; stats[1]+=S is None or S<=4
        stats[2]+=S is not None and S>=3; stats[3]+=bool(pins)
    print('priced clones / checked / radius at least 3 / changed baseline',stats)

