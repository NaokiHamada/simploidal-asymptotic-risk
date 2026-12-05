from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct


def signed_offsets(data):
    ds = [row-col for row,col,*_ in data]
    assert sum(ds)==0
    ss = [0]
    for d in ds[1:]:
        ss.append(ss[-1]+d)
    return ss


def residual(data, arcs, t, mode):
    n=len(data)
    offsets=signed_offsets(data)
    margins=[row for row,*_ in data]
    reduced={}
    for i, offset in enumerate(offsets):
        j=(i+1)%n
        high,back=arcs[i,j],arcs[j,i]
        y=t+offset
        if not -back<=y<=high:
            return None,None
        margins[i]-=max(0,y)
        margins[j]-=max(0,-y)
        reduced[i,j]=reduced[j,i]=min(high-max(0,y),back-max(0,-y))
    local=[(m,m,free+(paid if i in mode else 0),0)
           for i,(m,(_,_,free,paid)) in enumerate(zip(margins,data,strict=True))]
    return local,reduced


def accepts(data, arcs, t, mode):
    residual_data,edges = residual(data,arcs,t,mode)
    return residual_data is not None and min(x[0] for x in residual_data)>=0 and direct(residual_data,edges,())


def merge(intervals):
    current=[]
    for lo,hi in sorted(intervals):
        if current and lo<=current[-1][1]:
            current[-1]=(current[-1][0],max(hi,current[-1][1]))
        else:
            current.append((lo,hi))
    return current


def intersect(lo, hi, tests):
    start,end=lo,hi
    for f,g in tests:
        if f<0 and g<0:
            return None
        if f<0:
            start=max(start,lo+(hi-lo)*Q(-f,g-f))
        if g<0:
            end=min(end,lo+(hi-lo)*Q(f,f-g))
        if start>end:
            return None
    return start,end


def mode_bands(data, arcs, mode):
    n=len(data)
    ss=signed_offsets(data)
    hi=min(arcs[i,(i+1)%n]-s for i,s in enumerate(ss))
    lo=max(-arcs[(i+1)%n,i]-s for i,s in enumerate(ss))
    if lo>hi:
        return []
    if lo==hi:
        return [(lo,hi)] if accepts(data,arcs,lo,mode) else []
    knots={lo,hi}
    for i,s in enumerate(ss):
        for knot in (-s,arcs[i,(i+1)%n]-arcs[(i+1)%n,i]-s):
            if lo<knot<hi:
                knots.add(knot)
    knots=sorted(knots)
    subsets=[{v for v in range(n) if mask>>v&1} for mask in range(1<<n)]
    intervals=[]
    for a,b in zip(knots,knots[1:]):
        D0,C0=residual(data,arcs,a,mode)
        D1,C1=residual(data,arcs,b,mode)
        C0.update({(i,i):x[2] for i,x in enumerate(D0)})
        C1.update({(i,i):x[2] for i,x in enumerate(D1)})
        def tests():
            yield from ((x[0],y[0]) for x,y in zip(D0,D1))
            for rows,cols in product(subsets,repeat=2):
                want0=sum(D0[i][0] for i in rows)-sum(D0[i][1] for i in cols)
                want1=sum(D1[i][0] for i in rows)-sum(D1[i][1] for i in cols)
                reach0=sum(c for (u,v),c in C0.items() if u in rows and v not in cols)
                reach1=sum(c for (u,v),c in C1.items() if u in rows and v not in cols)
                yield reach0-want0,reach1-want1
        if (inter:=intersect(a,b,tests())) is not None:
            intervals.append(inter)
    return merge(intervals)


def all_modes(n):
    return (tuple(i for i in range(n) if mask>>i&1) for mask in range(1<<n))


def reciprocal(centers,radii,M,integer_buffer=False):
    n=2*len(centers)
    data=[]
    for i,(s,r) in enumerate(zip(centers,radii)):
        margin=2*M-r
        data.append((margin,margin,0,margin))
        d=s-centers[(i+1)%len(centers)]
        left=2*M+max(d,0) if integer_buffer else 2*M+Q(d,2)
        right=2*M+max(-d,0) if integer_buffer else 2*M-Q(d,2)
        data.append((left,right,min(left,right),0))
    arcs={(u,v):M for i in range(n) for u,v in ((i,(i+1)%n),((i+1)%n,i))}
    return data,arcs


def samples(bands):
    knots=sorted({k for band in bands for k in band})
    return [knots[0]-Q(1,2), *(knots), *((p+q)/2 for p,q in zip(knots,knots[1:])), knots[-1]+Q(1,2)]


def count_check(data,arcs,allowed,bands,most,centers=None):
    count=0
    for t in samples(bands):
        want=any(a<=t<=b for a,b in bands)
        actual=any(accepts(data,arcs,t-(centers[0] if centers else 0),mode)
                   for mode in allowed if len(mode)<=most)
        assert actual == want, (t, want,bands)
        count += 1
    return count


def main():
    # C4 start at anchor 0. Coherent arcs meeting it have caps (2, 1).
    tiny=[(3,3,0,3),(2,2,0,0),(3,3,0,3),(2,2,0,0)]
    arcs={}
    for i,(u,v) in enumerate(((2,1),(1,2),(1,2),(2,1))):
        arcs[i,(i+1)%4]=u
        arcs[(i+1)%4,i]=v
    assert merge(sum((mode_bands(tiny,arcs,s) for s in ((),(0,),(2,))),[]))==[(-1,-1),(1,1)]
    checked=random_modes=0
    for m in range(2,6):
        eta=Q(1,2)
        n=2*m
        d=2*(3*m)-eta
        margins=[(d,d,0,d) if i%2==0 else (d,d,d,0) for i in range(n)]
        arcs={}
        for i in range(n):
            anchor=(i if i%2==0 else (i+1)%n)//2+1
            arcs[i,(i+1)%n]=3*m+anchor
            arcs[(i+1)%n,i]=3*m-anchor
        modes=[tuple(2*i for i in sel) for sel in all_modes(m)]
        expected=[(2*i-eta,2*i+eta) for i in range(1,m+1)]
        checked+=count_check(margins,arcs,modes,expected,m-1)
        centers=[2*i for i in (*range(1,m+1,2),*reversed(range(2,m+1,2)))]
        data,arcs=reciprocal(centers,[eta]*m,3*m)
        checked+=count_check(data,arcs,modes,expected,m-1,centers)
    for m in range(1,5):
        N=2*m+1
        centers=[0]*m+[1]*m
        radii=[Q(2*i-1,N) for i in range(1,m+1)]+[1-Q(2*i,N) for i in range(1,m+1)]
        data,arcs=reciprocal(centers,radii,2)
        expected=[(-Q(1,N),Q(1,N))]+[(Q(2*i,N),Q(2*i+1,N)) for i in range(1,m)]+[(Q(2*m,N),1+Q(1,N))]
        modes=[tuple(2*i for i in sel) for sel in all_modes(2*m)]
        checked+=count_check(data,arcs,modes,expected,m)
    for k in range(1,5):
        centers=list(range(k+1))
        data,arcs=reciprocal(centers,[0]*(k+1),k+1,True)
        expected=[(i,i) for i in centers]
        modes=[tuple(2*i for i in sel) for sel in all_modes(k+1)]
        checked+=count_check(data,arcs,modes,expected,k)

    rng=Random(263)
    for sample in range(140):
        n=rng.choice((3,4))
        arcs={}
        R,S=[0]*n,[0]*n
        for i in range(n):
            j=(i+1)%n
            cap=rng.randint(1,3)
            arcs[i,j]=arcs[j,i]=cap
            for u,v in ((i,j),(j,i)):
                x=rng.randrange(cap+1)
                R[u]+=x
                S[v]+=x
        data=[]
        for r,s in zip(R,S):
            diag=rng.randrange(3)
            data.append((r+diag,s+diag,rng.randrange(3),rng.randrange(3)))
        offsets=signed_offsets(data)
        K=sum(max(0,r-s) for r,s,*_ in data)
        grid=range(-max(offsets),1-min(offsets))
        assert len(grid)<=K+1
        intervals=[]
        for mode in all_modes(n):
            bands=mode_bands(data,arcs,mode)
            random_modes+=1
            assert bool(bands)==direct(data,arcs,mode)
            assert len(bands)<=1
            if bands:
                l,u=bands[0]
                assert Q(l).denominator==Q(u).denominator==1
                assert any(l<=t<=u for t in grid)
                intervals.append((len(mode),l,u))
        for cost in range(n+1):
            assert len(merge((l,u) for price,l,u in intervals if price<=cost))<=K+1

    # A zero net may have only a half-integral transport. Original integral
    # clone flow at the retained mode can change this net (triangle permutation).
    tri=[(1,1,0,0)]*3
    triangle={(i,j):1 for i,j in product(range(3),repeat=2) if i!=j}
    assert mode_bands(tri,triangle,())==[(-1,1)] and accepts(tri,triangle,0,())
    assert not any(a+b==b+c==c+a==1 for a,b,c in product((0,1),repeat=3))
    assert direct(tri,triangle,())

    cap_case=[(3,3,1,0),(1,1,0,0),(1,1,0,0),(2,2,0,1)]
    capped=triangle|{(0,3):1,(3,0):1}
    assert not direct(cap_case,capped,()) and direct(cap_case,capped,(3,))
    assert direct(cap_case,capped|{(0,3):2,(3,0):2},())

    K=2**123+31
    forced_bridge=[(K+1,1,0,0),(1,1,0,0),(1,1,0,0),(0,K,0,0)]
    assert direct(forced_bridge,triangle|{(0,3):K,(3,0):K},())
    assert sum(r-s for r,s,*_ in (forced_bridge[0],forced_bridge[3]))==0
    print(checked,"exact family cells /",random_modes,"random fixed modes; integral interval endpoints, capped tree, half-integral t=0 and 124-bit bridge checked")


if __name__=="__main__":
    main()
