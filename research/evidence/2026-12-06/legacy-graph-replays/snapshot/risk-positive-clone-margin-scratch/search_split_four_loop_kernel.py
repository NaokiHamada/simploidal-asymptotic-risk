from itertools import combinations
from random import Random
from check_bipartite_backbone_split_four import attachment

rng = Random(19971)
found = {}
for trial in range(10000):
    n = rng.choice((3,3,4,4,5))
    edges = {e:rng.randint(1,3) for e in combinations(range(n),2) if rng.randrange(3)}
    degree = [0]*n
    for (u,v), cap in edges.items():
        x = rng.randint(0,cap)
        degree[u] += x
        degree[v] += x
    private = []
    for i in range(1,n):
        delta = 1 if i<=2 else 0
        free = rng.randrange(2)
        margin = degree[i] + rng.randrange(free+delta+1)
        private.append((margin,margin,free,delta))
    fees = {1:{0:0,1:1},2:{0:0,1:2}}
    ans,events = attachment(private,edges,fees)
    for e in events:
        if e not in found:
            print(trial,e,private,edges,fees,ans,flush=True)
            i=n
            extra=[(4,4,0,2),(2,2,0,0)]
            print('with free plus/minus two:',attachment(private+extra,edges|{(0,i):2,(0,i+1):2,(i,i+1):2}, fees|{i:{0:0,1:3,2:4}}),flush=True)
            found[e]=trial
    if len(found)==2:
        break
print('done', trial, found,flush=True)
