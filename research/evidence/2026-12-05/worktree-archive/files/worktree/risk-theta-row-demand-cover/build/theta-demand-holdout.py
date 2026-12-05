from random import Random
from tools.risk_research.robust_bipartite_evaluation import minimum_theta_row_cover

rng = Random(120314)
for _ in range(840):
    raw=[tuple(rng.randrange(7) for _ in range(rng.randrange(1,5))) for _ in range(rng.randrange(2,5))]
    n=2
    demands={}
    vertices=[]
    for path in raw:
        order=(0,*range(n,n+len(path)-1),1)
        vertices.append(order)
        n+=len(path)-1
        for (i,j),value in zip(zip(order,order[1:]),path):
            edge=tuple(sorted((i,j)))
            demands[edge]=max(demands.get(edge,0),value)
    limits=[max((d for e,d in demands.items() if i in e),default=0) for i in range(n)]
    best=sum(limits)
    def visit(i,minimum,total):
        global best
        if total+sum(minimum[i:])>=best:return
        if i==n:
            best=total
            return
        for x in range(minimum[i],min(limits[i],best-total-sum(minimum[i+1:]))+1):
            carry=minimum.copy()
            for j in range(i+1,n):
                carry[j]=max(carry[j],demands.get((i,j),0)-x)
            visit(i+1,carry,total+x)
    visit(0,[0]*n,0)
    left,right,interiors=minimum_theta_row_cover(raw)
    assert left+right+sum(map(sum,interiors))==best,(raw,left,right,interiors,best)
    for weights,inner in zip(raw,interiors):
        counts=(left,*inner,right)
        assert all(a+b>=d for a,b,d in zip(counts,counts[1:],weights))
print("840 exact theta integer covers agree with bounded enumeration")

