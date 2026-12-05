from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
from random import Random

from bridge_oracle import Cactus,PathForest,direct,edge,interval
from check_theta_fixed_charge import Relation,exact_fm,has


class CachedRelation(Relation):
    def refined(self):
        if not hasattr(self,'_refinement'):
            self._refinement=super().refined()
        return self._refinement


def kernel_bands(bands,paths,caps,H,want_witness=False):
    scale=lcm(*(Q(x).denominator for table in bands.values()
                for pair in table if pair is not None for x in pair),
              *(Q(c).denominator for c in caps.values()))
    data={u:[None if pair is None else tuple(int(x*scale) for x in pair)
             for pair in tab] for u,tab in bands.items()}
    cap={e:int(c*scale) for e,c in caps.items()}
    dim=2*len(paths)
    ports={}
    groups=[]

    def row(items,b,strict=False):
        A=[0]*dim
        for j,a in items:
            A[j]+=a
        return tuple(A),b,strict

    for j,path in enumerate(paths):
        x,y=2*j,2*j+1
        ports.setdefault(path[0],[]).append(x)
        ports.setdefault(path[-1],[]).append(y)
        if len(path)==2:
            C=cap[edge(*path)]
            groups.append([((0,j),0,[row([(x,-1)],0),row([(x,1)],C),
                                      row([(x,1),(y,-1)],0),row([(x,-1),(y,1)],0)])])
            continue
        rel=CachedRelation([data[u] for u in path[1:-1]],
                           [cap[edge(v,w)] for v,w in zip(path,path[1:])],H)
        unique={}
        for k in range(H+1):
            for piece in rel.pieces(k):
                unique.setdefault(piece,k)
        options=[]
        for (a,b,(l,c),(u,d)),k in unique.items():
            limits=[row([(x,-1)],-a,a!=b),row([(x,1)],b,a!=b),
                    row([(x,l),(y,-1)],-c),row([(x,-u),(y,1)],d)]
            options.append(((0,j),k,limits))
        groups.append(options)
    for v,incident in ports.items():
        unique={}
        for k,band in enumerate(data[v]):
            if band is not None:
                unique.setdefault(band,k)
        groups.append([((1,v),k,
                        [row([(j,1) for j in incident],U),
                         row([(j,-1) for j in incident],-L)])
                       for (L,U),k in unique.items()])
    groups.sort(key=len)

    def recover(assignment,budgets):
        chosen={v:k for (kind,v),k in budgets.items() if kind==1}
        flows={}
        for j,path in enumerate(paths):
            x,y=assignment[2*j:2*j+2]
            internal=path[1:-1]
            if not internal:
                assert x==y
                flows[edge(*path)]=x
                continue
            k=budgets[0,j]
            local={u:data[u][:k+1] for u in internal}
            for u,value in [(internal[0],x),(internal[-1],y)]:
                local[u]=[None if p is None else interval(max(0,p[0]-value),p[1]-value)
                          for p in local[u]]
            forest=PathForest(internal,local,cap,k,0)
            assert has(forest.root_table[k],0)
            budget,witness=forest.recover(k,0)
            chosen.update(budget)
            flows.update(witness)
            flows[edge(path[0],internal[0])]=x
            flows[edge(path[-1],internal[-1])]=y
        return chosen,{e:Q(t,scale) for e,t in flows.items()}

    def search(i,left,rows,budgets):
        if i==len(groups):
            result=exact_fm(rows,dim,want_witness)
            if want_witness:
                return None if result is None else recover(result,budgets)
            return True if result else None
        for key,k,inequalities in groups[i]:
            if k>left:
                continue
            budgets[key]=k
            answer=search(i+1,left-k,rows+inequalities,budgets)
            if answer is not None:
                return answer
        return None

    return search(0,H,[],{})


def ordinary_bands(data,fees,H):
    return {v:[(r-c-b if fees[v] is not None and k>=fees[v] else r-c,r)
               for k in range(H+1)] for v,(r,c,b) in enumerate(data)}


def optimum(data,caps,fees):
    allowed=[u for u,p in enumerate(fees) if p is not None]
    return min((sum(fees[u] for u in chosen)
                for k in range(len(allowed)+1)
                for chosen in combinations(allowed,k)
                if direct(data,caps,chosen,0)),default=None)


def validate(data,caps,witness,fees,H):
    budgets,loads=witness
    assert set(loads)==set(caps) and sum(budgets.values())<=H
    selected=set()
    for v,(r,c,b) in enumerate(data):
        degree=sum(x for e,x in loads.items() if v in e)
        if r-degree>c:
            selected.add(v)
            assert fees[v] is not None and budgets[v]>=fees[v]
        assert 0<=r-degree<=c+(b if v in selected else 0)
    assert all(0<=x<=caps[e] for e,x in loads.items())
    return selected


def make_k4(subdivided):
    paths=[]
    next_v=4
    for u,v in combinations(range(4),2):
        if (u,v) in subdivided:
            paths.append((u,next_v,v))
            next_v+=1
        else:
            paths.append((u,v))
    return paths,next_v


def caps_for(paths,rng=None):
    return {edge(u,v):1 if rng is None else rng.randint(1,2)
            for path in paths for u,v in zip(path,path[1:])}


def check_integer(data,paths,caps,fees,H):
    expected=optimum(data,caps,fees)
    if expected is None or expected>H:
        assert kernel_bands(ordinary_bands(data,fees,H),paths,caps,H) is None
    else:
        witness=kernel_bands(ordinary_bands(data,fees,expected),paths,caps,expected,True)
        assert witness is not None
        assert sum(fees[v] for v in validate(data,caps,witness,fees,expected))==expected
        if expected:
            assert kernel_bands(ordinary_bands(data,fees,expected-1),paths,caps,expected-1) is None
    return expected


def approximation(data,paths,caps,fees,eps):
    def run(f,H):
        return kernel_bands(ordinary_bands(data,f,H),paths,caps,H,True)

    available=[p for p in fees if p is not None]
    if run([0 if p is not None else None for p in fees],0) is None:
        return None
    zero=run([0 if p==0 else None for p in fees],0)
    if zero is not None:
        return validate(data,caps,zero,[0 if p==0 else None for p in fees],0)
    M=next(p for p in sorted(set(available)) if p>0 and
           run([0 if q is not None and q<=p else None for q in fees],0) is not None)
    n=len(data)
    U=M
    H=(2*n)//eps
    best=None
    while True:
        delta=eps*U/(2*n)
        q=[None if p is None or p>U else p//delta for p in fees]
        answer=run(q,H)
        if answer is not None:
            # Find the minimum scaled budget using the monotone decision.
            lo,hi=0,H
            while lo<hi:
                mid=(lo+hi)//2
                candidate=run(q,mid)
                if candidate is not None:
                    answer,hi=candidate,mid
                else:
                    lo=mid+1
            selected=validate(data,caps,answer,q,lo)
            if best is None or sum(fees[v] for v in selected)<sum(fees[v] for v in best):
                best=selected
        if U==n*M:
            return best
        U=min(2*U,n*M)


def composition():
    paths,n=make_k4({(0,1),(2,3)})
    root,child=5,4
    triangle={(child,n):1,(child,n+1):1,(n,n+1):2}
    caps=caps_for(paths)|triangle
    ordinary=[(2,0,2)]*(n+2)
    ordinary[root]=(3,0,3)
    count=witnesses=0
    for H in (0,2,4):
        cactus=Cactus(ordinary,{child:[(child,n,n+1)]},triangle,H)
        table=ordinary_bands(ordinary[:n],[1]*n,H)
        table[child]=cactus.vertex(child)
        for quota in (Q(0),Q(1,2),Q(2),Q(3)):
            count+=1
            data=ordinary.copy()
            data[root]=(quota,0,0)
            query=table.copy()
            query[root]=[(quota,quota)]*(H+1)
            raw=optimum(data,caps,[None if v==root else 1 for v in range(n+2)])
            expected=raw is not None and raw<=H
            found=kernel_bands(query,paths,caps_for(paths),H,True)
            assert (found is not None)==expected
            if found is None:
                continue
            witnesses+=1
            budgets,loads=found
            degree=sum(x for e,x in loads.items() if child in e)
            selected,child_loads=cactus.recover(child,budgets[child],degree)
            loads.update(child_loads)
            for v,(r,c,b) in enumerate(data):
                load=sum(x for e,x in loads.items() if v in e)
                if v not in (child,n,n+1,root) and r-load>c:
                    assert budgets[v]>=1
                    selected.add(v)
                assert 0<=r-load<=c+(b if v in selected else 0)
            assert len(selected)<=H
            assert all(0<=x<=caps[e] for e,x in loads.items())
    assert 0<witnesses<count, (witnesses,count)
    print(f"{count} articulation queries and {witnesses} composed witnesses follow uncollapsed exact budgets")


def run():
    bridge=[(0,1)]
    bridge_caps={(0,1):Q(1,2)}
    bridge_data=[(Q(1),Q(0),Q(1,2))]*2
    assert check_integer(bridge_data,bridge,bridge_caps,[2,2],2)==4
    assert check_integer(bridge_data,bridge,bridge_caps,[1,1],2)==2
    rng=Random(227)
    complete=list(combinations(range(4),2))
    minima=0
    all_paths,n=make_k4(set(complete))
    assert check_integer([(3,0,3)]*4+[(2,0,2)]*6,
                         all_paths,caps_for(all_paths),[1]*n,0)==0
    minima+=1
    for i in range(24):
        paths,n=make_k4(set(rng.sample(complete,1+i%3)))
        caps=caps_for(paths,rng)
        fees=[]
        data=[]
        for v in range(n):
            r=rng.randint(0,4)
            c=rng.randint(0,r)
            b=rng.randint(0,r-c)
            d=rng.randint(1,3)
            data.append((Q(r,d),Q(c,d),Q(b,d)))
            fees.append(None if rng.randrange(4)==0 else rng.randrange(4))
        check_integer(data,paths,caps,fees,6)
        minima+=1

    loop=[(0,1,2,0)]
    assert check_integer([(2,0,0),(2,0,0),(2,0,0)],loop,caps_for(loop),[None]*3,0)==0
    parallel=[(0,2,1),(0,3,1),(0,4,1)]
    assert check_integer([(3,0,1),(3,0,1)]+[(2,0,2)]*3,parallel,caps_for(parallel),[1]*5,2)==0

    paths,n=make_k4({(0,1)})
    caps=caps_for(paths)
    data=[(3,0,3)]*4+[(2,0,2)]
    fees=[Q(1,3),Q(2),Q(3),Q(5),Q(7)]
    # Reduce one incident edge so that paid capacity is essential.
    caps[0,4]=Q(1,2)
    exact=optimum(data,caps,fees)
    assert exact is not None and exact>0
    chosen=approximation(data,paths,caps,fees,Q(1,2))
    assert chosen is not None and exact<=sum(fees[u] for u in chosen)<=Q(3,2)*exact
    composition()
    print(f"{minima} K4 subdivision kernel checks, loop and parallel ports, and a positive weighted FPTAS case passed")


if __name__=="__main__":
    run()
