from random import Random
from tools.risk_research.robust_bipartite_evaluation import cycle_attachment_cost, _cycle_path_cover

rng = Random(1192519)
checked=0
for trial in range(1300):
    n=rng.randrange(3,14)
    d=tuple(rng.randrange(20)*rng.choice((1,1,1,10**45)) for i in range(n))
    base,a,b=cycle_attachment_cost(d)
    assert 0<=a<=b
    cap=max(d[0],d[-1])
    if cap<50:
        samples=range(cap+3)
    else:
        samples={0,1,cap,cap+1,max(0,a-1),a,a+1,max(0,b-1),b,b+1}
    for k in samples:
        assert base+max(0,a-k)+max(0,b-k)==sum(_cycle_path_cover(d,k))-k, (d,k,base,a,b)
        checked+=1
print(checked,"conditional integer costs in 1300 attached cycles")

