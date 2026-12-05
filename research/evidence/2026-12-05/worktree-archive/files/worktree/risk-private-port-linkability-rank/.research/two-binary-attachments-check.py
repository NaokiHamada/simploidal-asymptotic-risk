from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

def witness(edges,margin,cap):
    n=len(margin); src,snk=2*n,2*n+1
    adj=[dict() for _ in range(2*n+2)]
    original={}
    def put(a,b,c):
        adj[a][b]=c
        adj[b][a]=0
    for v,x in enumerate(margin):
        put(src,v,x)
        put(n+v,snk,x)
        put(v,n+v,cap[v])
        original[v,v]=cap[v]
    for (a,b),x in edges.items():
        for u,v in ((a,b),(b,a)):
            put(u,n+v,x)
            original[u,v]=x
    left=sum(margin)
    while left:
        prev={src:None}; queue=deque([src])
        while queue and snk not in prev:
            a=queue.popleft()
            for b,x in adj[a].items():
                if x>0 and b not in prev:
                    prev[b]=a; queue.append(b)
        if snk not in prev: return None
        v=snk; path=[]
        while v!=src:
            a=prev[v]; path.append((a,v)); v=a
        step=min(adj[a][b] for a,b in path)
        for a,b in path: adj[a][b]-=step; adj[b][a]+=step
        left-=step
    return {(a,b):c-adj[a][n+b] for (a,b),c in original.items()}

def setlist(n):
    return tuple(frozenset(i for i,b in enumerate(bits) if b) for bits in product((0,1),repeat=n))

def cut_constants(edges,private,closed,sites):
    margin=(0,*private)
    n=len(margin)
    I_and_Z=setlist(n)
    R={Z:sum(margin[z] for z in Z) for Z in I_and_Z}
    low={I:sum(max(0,margin[i]-closed[i]) for i in I) for I in I_and_Z}
    caps={f:c for e,c in edges.items() for f in (e,e[::-1])}
    keys=(set(),set())
    upper={}
    lower={}
    for I,Z in product(I_and_Z,repeat=2):
        if (0 in I)==(0 in Z): continue
        constant=R[Z]-low[I]+sum(c for (i,j),c in caps.items() if i in I and j not in Z)
        chosen=frozenset(i for i in sites if i in I)
        table=upper if 0 in I else lower
        table[chosen]=min(table.get(chosen,constant),constant)
    return upper,lower

def intervals(edges,private,closed,sites,paid):
    L=sum(c for (a,b),c in edges.items() if 0 in (a,b))
    upper,lower=cut_constants(edges,private,closed,sites)
    ans={}
    for bits in setlist(len(sites)):
        A=frozenset(sites[i] for i in bits)
        cap=tuple(c+(paid[v] if v in A else 0) for v,c in enumerate(closed))
        possible=tuple(t for t in range(L+1) if witness(edges,(t,*private),cap) is not None)
        ans[A]=None if not possible else (possible[0],possible[-1])
        if possible:
            assert possible==tuple(range(possible[0],possible[-1]+1))
            d={i:min(private[i-1],cap[i])-min(private[i-1],closed[i]) for i in sites}
            tlo=-min(c+sum(d[i] for i in A&Y) for Y,c in lower.items())
            thi=min(c+sum(d[i] for i in A&Y) for Y,c in upper.items())
            assert ans[A]==(tlo,thi)
    if ans[frozenset()] is not None:
        assert all(p is not None for p in ans.values())
        for A,B in product(ans,repeat=2):
            assert ans[A][1]+ans[B][1]>=ans[A|B][1]+ans[A&B][1]
            assert ans[A][0]+ans[B][0]<=ans[A|B][0]+ans[A&B][0]
    return ans

def modes_price(A,prices):
    return sum(prices[i] for i in A)

def exact_fees(ans,prices):
    out={}
    for A,band in ans.items():
        if band is None: continue
        p=modes_price(A,prices)
        for t in range(band[0],band[1]+1):
            out[t]=min(p,out.get(t,p))
    return out

def exact_gadget(ans,prices):
    fs=frozenset()
    both=frozenset(prices)
    full=ans[both]
    if full is None:
        assert all(x is None for x in ans.values())
        return {},False
    A,base=min(((A,band) for A,band in ans.items() if band is not None),key=lambda x:(modes_price(x[0],prices),len(x[0])))
    a,b=base
    a0,b0=full
    dminus=a-a0
    dplus=b0-b
    minimum=modes_price(A,prices)
    exact=exact_fees(ans,prices)
    assert all(exact[t]==minimum for t in range(a,b+1))
    strict=False

    def positive_tail(dir,cap):
        nonlocal strict
        if A:
            assert cap<=2
            # Existing exact at-most-two local costs.
            return {d:exact[a-d if dir==-1 else b+d]-minimum for d in range(cap+1)}
        ranges=[]
        for site,price in prices.items():
            L,U=ans[frozenset({site})]
            width=(a-L if dir==-1 else U-b)
            assert width<=2 and width<=cap
            ranges.append(tuple((d,price if d else 0) for d in range(width+1)))
        strict|=sum(group[-1][0] for group in ranges)>cap
        root={}
        for state in product(*ranges):
            y=sum(d for d,cost in state)
            if y>cap: continue
            # z degree=cap, z-w complement cap-y, and w degree=cap gives root y.
            intermediate=cap-y
            out=cap-intermediate if dir==1 else intermediate
            displacement=out if dir==1 else cap-out
            p=sum(c for d,c in state)
            root[displacement]=min(p,root.get(displacement,p))
        return root

    lower=positive_tail(-1,dminus)
    upper=positive_tail(1,dplus)
    composed={}
    for (neg,x),(pos,y),mid in product(lower.items(),upper.items(),range(b-a+1)):
        t=a0+dminus-neg+mid+pos
        c=minimum+x+y
        composed[t]=min(c,composed.get(t,c))
    assert composed==exact,(ans,prices,composed,exact)
    return composed,strict

def test_attachment(edges,private,closed,sites,paid,prices):
    ans=intervals(edges,private,closed,sites,paid)
    g,strict=exact_gadget(ans,prices)
    return ans,g,strict

def controls():
    site=(2,3)
    price={2:Q(1,2),3:Q(7,5)}
    edges={(0,1):3,(1,2):2,(1,3):2}
    closed=(0,0,0,0); extra=(0,0,2,2)
    ans,g,strict=test_attachment(edges,(4,2,2),closed,site,extra,price)
    assert ans=={frozenset():(0,0),frozenset({2}):(0,2),frozenset({3}):(0,2),frozenset(site):(0,3)}
    assert strict and g=={0:0,1:Q(1,2),2:Q(1,2),3:Q(19,10)}
    down={(0,4):3,(1,4):3,(1,2):2,(1,3):2}
    ans2,_,strict2=test_attachment(down,(4,2,2,3),closed+(0,),site,extra+(0,),price)
    assert strict2 and ans2=={A:(3-U,3-L) for A,(L,U) in ans.items()}
    no,_,_=test_attachment(edges,(3,2,2),closed,site,extra,price)
    assert no=={frozenset():None,frozenset({2}):(0,1),frozenset({3}):(0,1),frozenset(site):(0,3)}
    # A small bipartite backbone with two private copies of the upper truncation.
    core={(0,1):1,(0,2):1}
    backbone=(1,3,3)
    private=(4,2,2)
    attach={(1,3):3,(3,4):2,(3,5):2,(2,6):3,(6,7):2,(6,8):2}
    prices={4:Q(1,2),5:Q(2),7:Q(3,2),8:Q(1)}
    perms=tuple(setlist(4))
    index=tuple(prices)
    all_ed=core|attach
    m=(*backbone,*private,*private)
    mode_best=None
    for x in perms:
        A={index[i] for i in x}
        if witness(all_ed,m,tuple(2 if v in A else 0 for v in range(len(m)))) is not None:
            p=modes_price(A,prices)
            mode_best=p if mode_best is None else min(mode_best,p)
    first=exact_fees(ans,{2:prices[4],3:prices[5]})
    second=exact_fees(ans,{2:prices[7],3:prices[8]})
    value,x,y=min((first[3-x]+second[3-y],x,y) for x,y in ((1,0),(0,1)))
    assert value==mode_best==Q(3)
    original={(0,1):x,(1,0):x,(0,2):y,(2,0):y}
    for root,rel,bport,costs in ((1,(1,3,4,5),3-x,{2:prices[4],3:prices[5]}),(2,(2,6,7,8),3-y,{2:prices[7],3:prices[8]})):
        A=min((A for A,span in ans.items() if span[0]<=bport<=span[1]),key=lambda A:modes_price(A,costs))
        got=witness(edges,(bport,*private),tuple(2 if v in A else 0 for v in range(4)))
        assert got is not None
        assert 0 not in A
        for (u,v),z in got.items(): original[rel[u],rel[v]]=z
    for v,r in enumerate(m):
        assert sum(z for (u,w),z in original.items() if u==v)==r
        assert sum(z for (u,w),z in original.items() if w==v)==r
    print('strict truncation in both directions, infeasible base, and directed backbone recovery passed')

if __name__=='__main__':
    controls()
    rng=Random(417794)
    count=[0,0,0,0,0]
    pairs=tuple(combinations(range(4),2))
    for bits in product((0,1),repeat=len(pairs)):
        edge={e:1 for e,b in zip(pairs,bits) if b}
        for margin in product((1,2),repeat=3):
            for closed in ((0,0,0,0),(0,1,0,1)):
                ans,_,strict=test_attachment(edge,margin,closed,(1,2),(0,2,2,0),{1:Q(3,2),2:Q(2,3)})
                count[0]+=1
                count[1]+=ans[frozenset()] is not None
                count[2]+=ans[frozenset({1,2})] is not None
                count[3]+=strict
    for rep in range(174):
        n=rng.choice((3,4,5))
        edge={(a,b):rng.randrange(1,5) for a,b in combinations(range(n),2) if rng.randrange(4)}
        margin=tuple(rng.randrange(1,7) for i in range(n-1))
        closed=(0,*tuple(rng.randrange(r+1) for r in margin))
        A,B=tuple(rng.sample(range(1,n),2))
        paid=tuple(2 if i in (A,B) else 0 for i in range(n))
        ans,_,strict=test_attachment(edge,margin,closed,(A,B),paid,{A:Q(rng.randrange(5),3),B:Q(rng.randrange(5),4)})
        count[0]+=1
        count[1]+=ans[frozenset()] is not None
        count[2]+=ans[frozenset({A,B})] is not None
        count[3]+=strict
        if n>=4 and rep%3==0:
            sites=tuple(rng.sample(range(1,n),3))
            caps=tuple(rng.randrange(1,4) if v in sites else 0 for v in range(n))
            intervals(edge,margin,closed,sites,caps)
            count[4]+=1
    print('two-site cases / closed-feasible / open-feasible / strict truncation / general three-site checks',count)

