from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

oracle=run_path(str(Path(__file__).with_name('arbitrary-diagonal-check.py')))
candidates,clone_witness,verify=(oracle[k] for k in ('candidates','clone_witness','verify'))

def direct_opt(arcs,r,c,modes):
    best=None
    for choice in product(*modes):
        caps,fees=zip(*choice)
        price=sum(fees)
        if (best is None or price<best) and clone_witness(arcs,r,c,caps) is not None:
            best=price
    return best

def bands(arcs,r,c,modes,B,plans):
    answer=None
    for residual,margin,loads in plans:
        tables=[]
        for v,levels in enumerate(modes):
            best=None
            table=[]
            for b in range(B+1):
                cap=max((min(margin[v],d) for d,fee,*_ in levels if fee<=b),default=None)
                if cap is not None and cap!=best:
                    table.append((b,cap))
                    best=cap
            tables.append(table)
        for choices in product(*tables):
            b,caps=zip(*choices)
            price=sum(b)
            if price>B or (answer is not None and price>=answer[0]):
                continue
            reciprocal=clone_witness(residual,margin,margin,caps)
            if reciprocal is None:
                continue
            lifted={(a,b):Q(x+reciprocal[b,a],2) for (a,b),x in reciprocal.items()}
            for e,x in loads.items():
                lifted[e]=lifted.get(e,0)+x
            mode=tuple(min((lvl for lvl in levels if lvl[0]>=lifted[v,v] and lvl[1]<=b[v]),
                           key=lambda x:(x[1],x[2])) for v,levels in enumerate(modes))
            assert sum(x[1] for x in mode)==price
            verify(lifted,arcs,r,c,[x[0] for x in mode])
            answer=(price,mode)
    return answer

def approximate(arcs,r,c,modes,eps,plans):
    def ceiling(p):
        caps=[max((d for d,q in opts if q<=p),default=None) for opts in modes]
        return all(c is not None for c in caps) and clone_witness(arcs,r,c,caps) is not None
    max_p=max(q for opts in modes for d,q in opts)
    if not ceiling(max_p):
        return None
    if ceiling(0):
        return 0
    M=next(p for p in sorted({p for levels in modes for _,p in levels if p>0}) if ceiling(p))
    n=len(r)
    U=M
    results=[]
    while True:
        s=eps*U/(2*n)
        B=int(2*n/eps)
        allowed=tuple(tuple((d,int(p/s),p) for d,p in levels if p<=U) for levels in modes)
        if all(allowed):
            answer=bands(arcs,r,c,allowed,B,plans)
            if answer is not None:
                results.append(sum(x[2] for x in answer[1]))
        if U==n*M:
            break
        U=min(2*U,n*M)
    return min(results)

def compare(arcs,r,c,modes):
    plans=tuple(candidates(arcs,r,c))
    expected=direct_opt(arcs,r,c,modes)
    nonuniform=tuple(tuple((d,Q(p,(d%3)+1)) for d,p in levels) for levels in modes)
    rational=direct_opt(arcs,r,c,nonuniform)
    res=approximate(arcs,r,c,nonuniform,Q(1,2),plans)
    assert (rational is None)==(res is None)
    if rational is not None:
        assert rational<=res<=Q(3,2)*rational
    expanded=tuple(tuple((d,p,p) for d,p in levels) for levels in modes)
    limits={0,sum(max(p for d,p in levels) for levels in modes)}
    if expected:
        limits.update((expected-1,expected))
    for budget in limits:
        actual=bands(arcs,r,c,expanded,budget,plans)
        assert (None if actual is None else actual[0])==(expected if expected is not None and expected<=budget else None)
    return expected,rational,res

def controls():
    triangle={(0,1):1,(1,2):1,(2,0):1}
    triangle.update({e[::-1]:v for e,v in tuple(triangle.items())})
    margins=(5,1,1)
    modes=(((0,0),(3,1),(5,4)),((0,0),),((0,0),))
    result=compare(triangle,margins,margins,modes)
    assert result==(1,Q(1),Q(1))
    mandatory=(((3,2),(5,4)),((0,0),),((0,0),))
    assert compare(triangle,margins,margins,mandatory)[0]==2
    equal=(1,1,1)
    fixed=(((0,0),),)*3
    assert compare(triangle,equal,equal,fixed)[0]==0
    assert oracle['audit'](triangle,equal,equal,(0,)*3,(0,)*3,(None,)*3)[1][2]==1
    print('strict internal-price optimum and mandatory positive mode; half-integral odd-cycle control passed')

if __name__=='__main__':
    controls()
    rng=Random(175633)
    counts=[0,0,0,0]
    for rep in range(128):
        n=rng.randrange(2,5)
        all_edges=list(combinations(range(n),2))
        rng.shuffle(all_edges)
        selected=all_edges[:rng.randrange(len(all_edges)+1)]
        arcs={}
        r=[0]*n
        c=[0]*n
        for a,b in selected:
            z=rng.randrange(1,4)
            for u,v,k in ((a,b,z),(b,a,z-(rng.randrange(3)==0))):
                arcs[u,v]=k
                units=rng.randrange(k+1)
                r[u]+=units
                c[v]+=units
        modes=[]
        for v in range(n):
            pad=rng.randrange(6)
            r[v]+=pad
            c[v]+=pad
            modes.append(tuple((rng.randrange(7),rng.randrange(6)) for _ in range(rng.randrange(1,4))))
        if rep%17==0:
            c[0]+=1
        optimum,rat,approx=compare(arcs,r,c,modes)
        counts[0]+=1
        counts[1]+=optimum is not None
        counts[2]+=optimum is not None and optimum>0
        counts[3]+=approx is not None and approx>rat
    print('listed mode cases / feasible / positive / strict approximation gaps',counts)

