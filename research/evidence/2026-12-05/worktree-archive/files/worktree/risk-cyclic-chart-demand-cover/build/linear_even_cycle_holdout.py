from random import Random
from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover,_cycle_path_cover
rng=Random(15231)

def match(ds):
    opt=[0,0]
    for d in ds: opt.append(max(opt[-1],opt[-2]+d))
    selected=[]
    end=len(ds)
    while end>0:
        if opt[end+1]>opt[end]:
            selected.append(end-1)
            end-=2
        else:
            end-=1
    return opt[-1], selected

def solve(ds):
    n=len(ds)
    skip,selected=match(ds[:-1])
    take,others=match(ds[1:-2])
    if take+ds[-1]>skip:
        selected=[n-1,*(i+1 for i in others)]
    if 2*len(selected)<n:
        covered={v for e in selected for v in (e,(e+1)%n)}
        root=next(i for i in range(n) if i not in covered)
        weights=ds[root:]+ds[:root]
        cover=_cycle_path_cover(weights,0)
    else:
        root=selected[0]%2
        weights=ds[root:]+ds[:root]
        a,b=weights[::2],weights[1::2]
        m=n//2
        s=[0]*m
        for i in range(2*m):
            j=i%m
            s[(j+1)%m]=max(0,s[j]+b[j]-a[j])
        cover=[x for p,q in zip(s,a) for x in (p,q-p)]
    return tuple(cover[(i-root)%n] for i in range(n))

for trial in range(9000):
    n=rng.choice(range(4,22,2))
    ds=tuple(rng.randrange(96)*rng.choice((1,1,1,10**64)) for i in range(n))
    expected=minimum_cycle_row_cover(ds,work_limit=3_000_000)
    observed=solve(ds)
    assert min(observed)>=0
    assert all(observed[i]+observed[(i+1)%n]>=d for i,d in enumerate(ds))
    assert sum(observed)==sum(expected),(ds,observed,expected)
print("9000 even cycles agree with the independent convex search")

