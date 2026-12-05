from collections import defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from directed_oracle import direct
from check_bipartite_backbone_private_openings import reciprocal, verify
from check_bipartite_backbone_two_unit_attachments import tail_signature

def runflow(n, capacities, s, z, stop=None):
    residual = [defaultdict(int) for _ in range(n)]
    for (u,v), c in capacities.items():
        residual[u][v] += c
        residual[v][u] += 0
    total = 0
    while stop is None or total < stop:
        parents = {s:s}
        queue = deque([s])
        while queue and z not in parents:
            u = queue.popleft()
            for v,c in residual[u].items():
                if c and v not in parents:
                    parents[v] = u
                    queue.append(v)
        if z not in parents:
            break
        v, trail = z, []
        while v != s:
            u = parents[v]
            trail.append((u,v))
            v = u
        amount = min(residual[u][v] for u,v in trail)
        if stop is not None:
            amount = min(amount,stop-total)
        total += amount
        for u,v in trail:
            residual[u][v] -= amount
            residual[v][u] += amount
    return total, residual


def endpoint_network(data, arcs, tail):
    n = len(data)+1
    s,z = (0,n) if tail > 0 else (n,0)
    network = {(u,n+v):c for (u,v), c in arcs.items()}
    for i,(margin,_,free,_) in enumerate(data,1):
        network[s,i] = max(0,margin-free)
        network[n+i,z] = margin
    val,res = runflow(2*n,network,s,z)
    base = sum(max(0,margin-free) for margin,_,free,_ in data)
    d = sum(min(k,max(0,r-f)) for r,_,f,k in data)
    clipped = {(u,v): min(c,d) for u,nbr in enumerate(res) for v,c in nbr.items()
               if c and z not in (u,v) and v != s}
    return s,z,val-base,clipped,d


def verify_split(n, side, s, z, maxrank, d, arc, res, value, exits):
    # Recover a matching witness from the integral augmenting flow. Opposite residual
    # flows can be canceled first, with no change to the terminal loads.
    possible = [defaultdict(int) for _ in range(n)]
    for (u,v), cap in arc.items():
        if cap>res[u][v]:
            possible[u][v]=cap-res[u][v]
    flows = defaultdict(int)
    done = 0
    while done < value:
        parents = {s:s}
        queue = deque([s])
        while z not in parents:
            u = queue.popleft()
            for v,x in possible[u].items():
                if x and v not in parents:
                    parents[v] = u
                    queue.append(v)
        path, v = [], z
        while v != s:
            u = parents[v]
            path.append((u,v))
            v = u
        x = min(possible[u][v] for u,v in path)
        for u,v in path:
            possible[u][v] -= x
            flows[u,v] += x
        done += x
    for i in exits:
        assert not possible[i][z]
    indeg,outdeg = [0]*n,[0]*n
    for (u,v),x in flows.items():
        outdeg[u] += x
        indeg[v] += x
    assert outdeg[s] == indeg[z] == value
    for i in range(n):
        if i not in (s,z):
            assert indeg[i] == outdeg[i] <= d
            assert indeg[i] + (d-outdeg[i]) == outdeg[i] + (d-outdeg[i]) == d
    count = sum(flows.get((i,z),0) for i in exits)
    assert count == value
    join = maxrank-value
    root_edge = value if side>0 else join
    assert root_edge + (join if side>0 else value) == maxrank
    return {i:flows.get((i,z),0) for i in exits}


def checks(data, edges, fees, *, tariffs=True, exhaust=True):
    if not tariffs:
        fees = {i:{0:0,data[i-1][3]:p} for i,p in fees.items()}
    L = sum(c for e,c in edges.items() if 0 in e)
    arcs, sites = reciprocal(edges), sorted(fees)
    n = 2*(len(data)+1)
    charges = {}
    endpoints = {side:endpoint_network(data,arcs,side) for side in (-1,1)}
    modes = []
    for choices in product(*(fees[i] for i in sites)):
        mode = dict(zip(sites,choices))
        changed = [(r,s,c+mode.get(i,0),0) for i,(r,s,c,d) in enumerate(data,1)]
        price = sum(fees[i][x] for i,x in mode.items())
        loads = [t for t in range(L+1) if direct([(t,t,0,0),*changed],arcs,())]
        assert loads
        assert loads == list(range(loads[0],loads[-1]+1))
        for t in loads:
            charges[t] = min(charges.get(t,price),price)
        modes.append((mode,price,(loads[0],loads[-1])))
    a,b = modes[0][2]
    lo,hi = modes[-1][2]
    assert {side: value[2] for side,value in endpoints.items()} == {-1:-a,1:b}
    costs = {}
    for side,R in ((-1,a-lo),(1,hi-b)):
        s,z,base,arc,d = endpoints[side]
        mode_charge = {}
        for mode,price,ends in modes:
            exits = {i:min(k,max(0,data[i-1][0]-data[i-1][2]))
                     for i,k in mode.items() if k}
            active = arc | {(i,z):k for i,k in exits.items() if k}
            rank,_ = runflow(n,active,s,z)
            assert rank == (ends[1]-b if side>0 else a-ends[0])
            for k in range(rank+1):
                value,res = runflow(n,active,s,z,stop=k)
                assert value == k
                output = verify_split(n,side,s,z,R,d,active,res,value,exits)
                p = 0
                for i in sites:
                    used = output.get(i,0)
                    tariff = tuple(min(f for count,f in fees[i].items() if count>=j)
                                   for j in range(max(fees[i])+1))
                    sig = tail_signature(tariff,False)
                    p += sig[used]
                assert p <= price
                out = k if side>0 else R-k
                mode_charge[out] = min(mode_charge.get(out,p),p)
        costs[side] = mode_charge
    predicted = {}
    for x,y,z in product(costs[-1], range(b-a+1), costs[1]):
        t, p = lo+x+y+z, costs[-1][x]+costs[1][z]
        predicted[t] = min(predicted.get(t,p),p)
    assert charges == predicted
    return predicted


def fixture(rng,pattern):
    n = len(pattern)+1
    edges = {e:rng.randint(1,2) for e in combinations(range(n),2) if rng.randrange(3)}
    degree = [0]*n
    for (u,v),c in edges.items():
        x = rng.randint(0,c)
        degree[u] += x
        degree[v] += x
    data, fees = [], {}
    for i,d in enumerate(pattern,1):
        f = rng.randrange(2)
        r = degree[i]+rng.randrange(f+1)
        data.append((r,r,f,d))
        p = Q(rng.randrange(11),rng.randint(1,8))
        fees[i] = {0:0,d:p}
        if d==2 and rng.randrange(2):
            fees[i][1] = p*Q(rng.randrange(6),5)
    return data,edges,fees

if __name__ == '__main__':
    rng=Random(2127)
    data,edges,fees=[],{},{}
    for i in range(5):
        u,v=2*i+1,2*i+2
        data.extend(((4,4,0,2),(2,2,0,0)))
        edges.update({(0,u):2,(0,v):2,(u,v):2})
        fees[u]={0:0,1:Q(2,7),2:Q(3,7)}
    exact=checks(data,edges,fees)
    assert exact == {t:Q(3*(abs(t-10)//2)+2*(abs(t-10)%2),7) for t in range(21)}
    for j in range(84):
        pattern=((2,2,1),(1,1,1,1,1),(2,1,2,1),(2,2,2))[j%4]
        checks(*fixture(rng,pattern))
    modes=0
    for j in range(72):
        sites = [(2,2,2),(1,1,1,1,1),(2,1,2)][j%3]
        pieces=[]
        margins=[]
        c = rng.randint(1,3)
        f = rng.randrange(c+1)
        for i in (0,1):
            data,edges,fees=fixture(rng,sites)
            pieces.append((i,data,edges,{v:tiers[max(tiers)] for v,tiers in fees.items()}))
            port = rng.choice(tuple(checks(*pieces[-1][1:],tariffs=False)))
            margins.append(port+f)
        back=[(r,r,0,0) for r in margins]
        modes+=verify(back,{(0,1):c},{},pieces,lambda *case,**kwargs:checks(*case,tariffs=False,**kwargs))
    print('85 arbitrary-site attachments, both signed tails, 5–10 stated units')
    print(f'72 whole backbones, {modes:,} exact fixed modes')
