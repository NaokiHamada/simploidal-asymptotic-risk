from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
from random import Random

from bridge_oracle import Cactus, PathForest, direct, edge, hull, interval


def has(window, x):
    return window is not None and window[0] <= x <= window[1]


class Relation:
    def __init__(self, bands, caps, H):
        self.H, self.caps = H,caps
        self.points={0,caps[0]}
        self.rows=[]
        edges={edge(i,i+1):caps[i+1] for i in range(len(bands)-1)}
        for i,table in enumerate(bands):
            cap=caps[i+1]
            sign=-1 if i%2==0 else 1
            row={}
            cache={}
            for b,degree in enumerate(table):
                if degree is None:
                    continue
                L,U=degree
                prefix_band=(max(0,L-cap),U)
                if prefix_band not in cache:
                    prefix=dict(enumerate(bands[:i+1]))
                    prefix[i]=[prefix_band]*(H+1)
                    cache[prefix_band]=PathForest(list(range(i+1)),prefix,edges,H,caps[0]).root_table
                A,B=(-U,-L) if sign<0 else (L,U)
                for a,domain in enumerate(cache[prefix_band][:H-b+1]):
                    if domain is not None:
                        row.setdefault(a+b,[]).append((a,A,B,domain))
                        self.points.update(domain)
            self.rows.append(((-cap,0) if sign<0 else (0,cap),row))
        self.points=sorted(self.points)

    def evaluate(self,x):
        before=[(x,x)]*(self.H+1)
        raw=[]
        for limits,row in self.rows:
            state=[]
            stage=[]
            for k in range(self.H+1):
                entries=[(before[a][0]+A,before[a][1]+B)
                         for a,A,B,domain in row.get(k,[]) if has(domain,x)]
                uncut=hull(entries)
                state.append(uncut)
                stage.append(None if uncut is None else
                             (max(limits[0],uncut[0]),min(limits[1],uncut[1])))
                assert stage[-1] is None or stage[-1][0]<=stage[-1][1]
            raw.append(state)
            before=stage
        return before,raw

    def refined(self):
        cuts=set(self.points)
        for left,right in zip(self.points,self.points[1:]):
            lo,hi=left//1+1,-((-right)//1)-1
            if lo>hi:
                continue
            _,values=self.evaluate(Q(lo))
            for i,row in enumerate(values):
                for k,pair in enumerate(row):
                    if pair is None:
                        continue
                    for j,cap in enumerate(self.rows[i][0]):
                        a,b=lo,hi+1
                        while a<b:
                            x=(a+b)//2
                            if self.evaluate(Q(x))[1][i][k][j]>=cap:
                                b=x
                            else:
                                a=x+1
                        if a<=hi:
                            cuts.add(a)
        return sorted(cuts)

    def expressions(self,x):
        # Each entry holds ((constant, slope-one offset), (constant, slope-one offset)).
        before=[((None,0),(None,0))]*(self.H+1)
        raw=self.evaluate(x)[1]
        for i,(limits,row) in enumerate(self.rows):
            after=[]
            for k,uncut in enumerate(raw[i]):
                if uncut is None:
                    after.append(None)
                    continue
                # Lower pre-cap >= cap uses uncapped; upper pre-cap >= cap uses cap.
                active=[uncut[0]<limits[0],uncut[1]>=limits[1]]
                rep=[]
                for j in (0,1):
                    if active[j]:
                        rep.append((limits[j],None))
                        continue
                    entries=[]
                    for a,A,B,domain in row.get(k,[]):
                        if has(domain,x):
                            w=(A,B)[j]
                            entries.append(tuple(None if t is None else t+w for t in before[a][j]))
                    choose=min if j==0 else max
                    rep.append(tuple(choose((v[z] for v in entries if v[z] is not None),default=None)
                                     for z in (0,1)))
                after.append(tuple(rep))
            before=after
        return before

    def actual(self,x,k):
        answer=self.evaluate(x)[0][k]
        return answer if answer is None or len(self.rows)%2==0 else (-answer[1],-answer[0])

    def pieces(self,k):
        refined=self.refined()
        pieces=[]
        points=set(refined)
        for a,b in zip(refined,refined[1:]):
            pair=self.expressions(Q(a+b,2))[k]
            if pair is None:
                continue
            cuts={a,b}
            for c,d in pair:
                if c is not None and d is not None and a<c-d<b:
                    cuts.add(c-d)
            points.update(cuts)
            cuts=sorted(cuts)
            for lo,hi in zip(cuts,cuts[1:]):
                x=Q(lo+hi,2)
                sides=[]
                for j,(c,d) in enumerate(pair):
                    use_constant=d is None or (c is not None and
                        (c<=x+d if j==0 else c>=x+d))
                    sides.append((0,c) if use_constant else (1,d))
                if len(self.rows)%2:
                    sides=[(-s,-d) for s,d in sides[::-1]]
                pieces.append((lo,hi,*sides))
        for x in sorted(points):
            actual=self.actual(x,k)
            if actual is not None:
                pieces.append((x,x,(0,actual[0]),(0,actual[1])))
        return pieces


def membership(pieces,x,y):
    return any((a<x<b or a==b==x) and l*x+c<=y<=u*x+d
               for a,b,(l,c),(u,d) in pieces)


def data_bands(ordinary,H):
    return [[(r-c,r)]+[(r-c-b,r)]*H for r,c,b in ordinary]


def brute_path(ordinary,caps,k,x,y):
    n=len(ordinary)
    if n==0:
        return x==y and 0<=x<=caps[0]
    if x<0 or y<0 or x>caps[0] or y>caps[-1]:
        return False
    adjusted=list(ordinary)
    for i,load in [(0,x),(n-1,y)]:
        r,c,b=adjusted[i]
        r-=load
        if r<0:
            return False
        adjusted[i]=(r,c,b)
    edges={(i,i+1):caps[i+1] for i in range(n-1)}
    return any(direct(adjusted,edges,S,0)
               for b in range(k+1) for S in combinations(range(n),b))


def exact_fm(inequalities,dim,witness=False):
    def compact(ineq):
        rows={}
        for A,b,strict in ineq:
            scale=next((abs(x) for x in A if x),0)
            if not scale:
                if b<0 or b==0 and strict:
                    return None
                continue
            normal=tuple(Q(a,scale) for a in A)
            rhs=Q(b,scale)
            if normal not in rows or rhs<rows[normal][0] or rhs==rows[normal][0] and strict:
                rows[normal]=(rhs,strict)
        return [(A,b,s) for A,(b,s) in rows.items()]

    inequalities=compact(inequalities)
    history=[]
    for removed in range(dim):
        if inequalities is None:
            return None if witness else False
        width=dim-removed
        j=min(range(width),key=lambda j:sum(A[j]>0 for A,_,_ in inequalities)
                                       *sum(A[j]<0 for A,_,_ in inequalities))
        if witness:
            history.append((j,inequalities))
        pos=[v for v in inequalities if v[0][j]>0]
        neg=[v for v in inequalities if v[0][j]<0]
        new=[(A[:j]+A[j+1:],b,s) for A,b,s in inequalities if A[j]==0]
        for A,a,s in pos:
            for B,b,t in neg:
                left,right=-B[j],A[j]
                new.append((tuple(left*A[z]+right*B[z] for z in range(width) if z!=j),
                            left*a+right*b,s or t))
        inequalities=compact(new)
    if inequalities is None or not witness:
        return inequalities is not None if not witness else None
    values=[]
    for j,rows in reversed(history):
        lows,highs=[],[]
        for A,b,strict in rows:
            if A[j]==0:
                continue
            residual=b-sum(a*t for a,t in zip(A[:j]+A[j+1:],values))
            (highs if A[j]>0 else lows).append((residual/A[j],strict))
        lo=max((a for a,_ in lows),default=None)
        hi=min((a for a,_ in highs),default=None)
        if lo is not None and hi is not None:
            q=(lo+hi)/2
        elif lo is not None:
            q=lo+1
        elif hi is not None:
            q=hi-1
        else:
            q=Q(0)
        assert all(q>a or q==a and not s for a,s in lows)
        assert all(q<a or q==a and not s for a,s in highs)
        values.insert(j,q)
    return values


def theta_bands(bands,paths,caps,H,witness=False):
    scale=lcm(*(Q(t).denominator for row in bands.values()
                for pair in row if pair is not None for t in pair),
              *(Q(c).denominator for c in caps.values()))
    bands={u:[None if p is None else tuple(int(x*scale) for x in p)
              for p in table] for u,table in bands.items()}
    caps={e:int(c*scale) for e,c in caps.items()}
    data=[]
    for path in paths:
        rel=Relation([bands[v] for v in path[1:-1]],
                     [caps[edge(a,b)] for a,b in zip(path,path[1:])],H)
        data.append([rel.pieces(k) for k in range(H+1)])

    def row(items,b,s=False):
        A=[0]*6
        for i,a in items:
            A[i]+=a
        return tuple(A),b,s

    def inequalities(index,piece):
        x,y=2*index,2*index+1
        a,b,(l,c),(u,d)=piece
        return [row([(x,-1)],-a,a!=b),row([(x,1)],b,a!=b),
                row([(x,l),(y,-1)],-c),row([(x,-u),(y,1)],d)]

    def recover(ports,splits,hub_costs):
        sizes={0:hub_costs[0],1:hub_costs[1]}
        flows={}
        for p,path in enumerate(paths):
            x,y=ports[2*p:2*p+2]
            internal=path[1:-1]
            if not internal:
                assert x==y
                flows[edge(*path)]=x
                continue
            local={u:bands[u][:splits[p]+1] for u in internal}
            for u,load in [(internal[0],x),(internal[-1],y)]:
                local[u]=[None if v is None else interval(max(0,v[0]-load),v[1]-load)
                          for v in local[u]]
            solver=PathForest(internal,local,caps,splits[p],0)
            assert has(solver.root_table[splits[p]],0)
            allocated,loads=solver.recover(splits[p],0)
            sizes.update(allocated)
            flows.update(loads)
            flows[edge(0,internal[0])]=x
            flows[edge(1,internal[-1])]=y
        return sizes,{e:Q(t,scale) for e,t in flows.items()}

    for h0 in range(H+1):
        for h1 in range(H-h0+1):
            remain=H-h0-h1
            base=[]
            for j,h in enumerate((h0,h1)):
                degree=bands[j][h]
                if degree is None:
                    break
                L,U=degree
                base.extend([row([(j,1),(j+2,1),(j+4,1)],U),
                             row([(j,-1),(j+2,-1),(j+4,-1)],-L)])
            if len(base)!=4:
                continue
            for a in range(remain+1):
                for b in range(remain-a+1):
                    d=remain-a-b
                    for pieces in product(data[0][a],data[1][b],data[2][d]):
                        rows=base+[r for j,piece in enumerate(pieces) for r in inequalities(j,piece)]
                        solution=exact_fm(rows,6,witness)
                        if witness and solution is not None:
                            return recover(solution,(a,b,d),(h0,h1))
                        if not witness and solution:
                            return True
    return None if witness else False


def theta(ordinary,paths,caps,H):
    return theta_bands(dict(enumerate(data_bands(ordinary,H))),paths,caps,H)


def composition_check():
    paths=[(0,2,1),(0,3,4,1),(0,5,1)]
    theta_caps={edge(u,v):2 for p in paths for u,v in zip(p,p[1:])}
    triangle={(1,6):1,(6,7):2,(1,7):1}
    caps=theta_caps|triangle
    data=[(3,0,2),(3,1,2),(2,0,1),(3,0,2),(3,0,1),(2,0,2),(2,0,1),(2,0,1)]
    passed = {0:0,3:0}
    for H in (0,1,2,4):
        cactus=Cactus(data,{1:[(1,6,7)]},triangle,H)
        bands=dict(enumerate(data_bands(data,H)))
        bands[1]=cactus.vertex(1)
        for root in (0,3):
            for y in (Q(0),Q(3,2),Q(3)):
                query=bands.copy()
                query[root]=[(y,y)]*(H+1)
                adjusted=list(data)
                adjusted[root]=(y,0,0)
                expected=any(direct(adjusted,caps,S,0)
                             for k in range(H+1)
                             for S in combinations([v for v in range(8) if v!=root],k))
                solution=theta_bands(query,paths,theta_caps,H,True)
                assert (solution is not None)==expected
                if solution is None:
                    continue
                passed[root] += 1
                budgets,flows=solution
                root_transport=sum(t for e,t in flows.items() if 1 in e)
                selected,branch=cactus.recover(1,budgets[1],root_transport)
                flows.update(branch)
                assert set(flows)==set(caps)
                for v,(r,c,b) in enumerate(adjusted):
                    degree=sum(t for e,t in flows.items() if v in e)
                    if v not in (root,1,6,7) and r-degree>c:
                        assert budgets[v]>=1
                        selected.add(v)
                    assert 0<=r-degree<=c+(b if v in selected else 0)
                assert len(selected)<=H
                assert all(0<=x<=caps[e] for e,x in flows.items())

    assert all(passed.values()) and sum(passed.values())<24
    print(f"24 articulation-load queries and {sum(passed.values())} recovered witnesses agreed with uncollapsed flow")


def main():
    assert brute_path([(2,0,1)]*2,[1,1,1],1,Q(0),Q(1))
    assert brute_path([(2,0,1)]*2,[1,1,1],1,Q(1),Q(0))
    assert not brute_path([(2,0,1)]*2,[1,1,1],1,Q(1,2),Q(1,2))
    # Empty local bands are discarded, even if their incompatible bounds
    # could pass a test that only checks the preceding load interval.
    assert Relation([[(0,2)],[None]],[2,2,2],0).pieces(0) == []
    nested_empty = Relation([[(0,2),(0,2)],[None,(1,2)]],[2,2,2],1)
    assert nested_empty.pieces(0) == []
    assert membership(nested_empty.pieces(1),Q(1,2),Q(1))
    composition_check()
    large=2**150+1
    wide=Relation(data_bands([(2*large,0,large)]*2,1),[large]*3,1).pieces(1)
    assert membership(wide,Q(0),Q(large)) and membership(wide,Q(large),Q(0))
    assert not membership(wide,Q(large,2),Q(large,2))
    direct_path=[(0,1),(0,2,1),(0,3,1)]
    direct_caps={edge(u,v):1 for path in direct_path for u,v in zip(path,path[1:])}
    direct_data=[(2,0,1),(2,0,1),(1,0,0),(1,0,0)]
    exact=next(k for k in range(5) if any(direct(direct_data,direct_caps,S,0)
               for S in combinations(range(4),k)))
    assert theta(direct_data,direct_path,direct_caps,exact)
    assert not exact or not theta(direct_data,direct_path,direct_caps,exact-1)
    rng=Random(225)
    checks=0
    cap_splits=0
    for _ in range(110):
        n=rng.randrange(1,6)
        data=[]
        for v in range(n):
            r=rng.randrange(5)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((r,c,b))
        caps=[rng.randrange(1,5) for _ in range(n+1)]
        rel=Relation(data_bands(data,n),caps,n)
        cap_splits+=len(rel.refined())-len(rel.points)
        for k in (0,1,n):
            pieces=rel.pieces(k)
            xs={Q(i,2) for i in range(2*caps[0]+1)}
            xs.update(Q(a+b,2) for a,b,_,_ in pieces)
            for x in xs:
                for j in range(2*caps[-1]+1):
                    y=Q(j,2)
                    assert membership(pieces,x,y)==brute_path(data,caps,k,x,y),(data,caps,k,x,y,pieces)
                    checks+=1
    for k in range(32):
        paths=[]
        n=2
        for m in range(3):
            count=rng.randrange(1,3)
            paths.append((0,*range(n,n+count),1))
            n+=count
        caps={edge(u,v):rng.randrange(1,4) for p in paths for u,v in zip(p,p[1:])}
        data=[]
        for _ in range(n):
            r=rng.randrange(1,4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((r,c,b))
        exact=next((k for k in range(n+1) if any(direct(data,caps,S,0)
                    for S in combinations(range(n),k))),None)
        for budget in (0,1,2):
            assert theta(data,paths,caps,budget)==(exact is not None and exact<=budget)
        if exact is None:
            assert not theta(data,paths,caps,n)
        else:
            assert theta(data,paths,caps,exact)
            if exact:
                assert not theta(data,paths,caps,exact-1)

    extra=0
    for _ in range(28):
        n,H=rng.randint(2,4),3
        bands=[]
        for i in range(n):
            L,U=rng.randint(1,3),rng.randint(3,4)
            row=[]
            for _ in range(H+1):
                row.append((L,U))
                L=max(0,L-rng.randrange(2))
                U+=rng.randrange(2)
            bands.append(row)
        caps=[rng.randint(1,3) for _ in range(n+1)]
        rel=Relation(bands,caps,H)
        for k in (0,H):
            pieces=rel.pieces(k)
            for i in range(2*caps[0]+1):
                for j in range(2*caps[-1]+1):
                    x,y=Q(i,2),Q(j,2)
                    expected=False
                    for alloc in product(range(k+1),repeat=n):
                        if sum(alloc)>k:
                            continue
                        data=[(U,U-L,0) for L,U in (bands[v][b] for v,b in enumerate(alloc))]
                        if brute_path(data,caps,0,x,y):
                            expected=True
                            break
                    assert membership(pieces,x,y)==expected
                    extra+=1
    print(f"110 fixed-upper paths ({checks} port pairs, {cap_splits} extra cap splits), "
          f"28 nested-band paths ({extra} port pairs), and 32 exact theta minima plus 96 budget probes passed")


if __name__=="__main__":
    main()
