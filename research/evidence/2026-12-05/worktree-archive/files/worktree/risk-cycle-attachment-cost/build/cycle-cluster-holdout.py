from random import Random
from tools.risk_research.robust_bipartite_evaluation import cycle_attachment_cost,_cycle_path_cover
rng=Random(185991)
for _ in range(660):
    cycles=[tuple(rng.randrange(30) for _ in range(rng.randrange(3,11))) for _ in range(rng.randrange(1,7))]
    profiles=[cycle_attachment_cost(d) for d in cycles]
    base=sum(c for c,a,b in profiles)
    root=max(b for c,a,b in profiles)
    true=min(t+sum(sum(_cycle_path_cover(d,t))-t for d in cycles) for t in range(31))
    observed=sum(sum(_cycle_path_cover(d,root))-root for d in cycles)+root
    assert true==observed==base+root
print("660 independent shared-vertex cycle clusters")

