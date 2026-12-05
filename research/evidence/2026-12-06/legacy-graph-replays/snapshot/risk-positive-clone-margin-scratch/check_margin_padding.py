from fractions import Fraction as Q

from check_positive_clone_margins_2m import positive_simulation
from directed_oracle import direct,reduction,sets,symmetric_unequal


def pad(data,arcs,groups,fees,delta):
    A=max(max(row,column) for row,column,_,_ in data)
    M=max(1,-((-Q(A)/delta)//1))
    n=len(data)
    values=[(row+M,column+M,free,paid) for row,column,free,paid in data]
    values.extend([(M,M,0,0)]*n)
    caps=arcs.copy()
    for v in range(n):
        caps[v,v+n]=caps[v+n,v]=M
    parts=[[*group,*(v+n for v in group)] for group in groups]+[[n]]
    return values,caps,parts,fees+[None]*n,M


def bipartite(n,caps):
    adjacency=[set() for _ in range(n)]
    for u,v in caps:
        adjacency[u].add(v)
        adjacency[v].add(u)
    colors={}
    for root in range(n):
        if root in colors:
            continue
        colors[root]=0
        todo=[root]
        while todo:
            u=todo.pop()
            for v in adjacency[u]:
                expected=1-colors[u]
                if v not in colors:
                    colors[v]=expected
                    todo.append(v)
                elif colors[v]!=expected:
                    return False
    return True


def check_fixed_modes(base,delta):
    data,arcs,groups,fees=base
    expanded,caps,parts,prices,M=pad(*base,delta)
    n=len(data)
    assert parts[-1]==[n]
    assert [len(group) for group in parts[:-1]]==[2*len(group) for group in groups]
    assert prices[:n]==fees and prices[n:]==[None]*n
    assert all(M<=r<=(1+delta)*M and M<=s<=(1+delta)*M for r,s,_,_ in expanded)
    assert all(expanded[v][2:]==data[v][2:] for v in range(n))
    assert all(caps[e]==c for e,c in arcs.items())
    assert all(c==caps[v,u] for (u,v),c in caps.items())
    assert bipartite(len(expanded),caps)
    for v in range(n):
        assert [(u,x) for u,x in caps if u==v+n]==[(v+n,v)]
        assert [(u,x) for u,x in caps if x==v+n]==[(v,v+n)]
        assert expanded[v+n]==(M,M,0,0)
    visited=0
    best=None
    eligible=[v for v,cost in enumerate(fees) if cost is not None]
    for opened in sets(eligible):
        old=direct(data,arcs,opened)
        new=direct(expanded,caps,opened)
        assert old==new
        visited+=1
        if new:
            value=sum(fees[v] for v in opened)
            best=value if best is None else min(best,value)
    return best,visited,M.bit_length()


def positive_integral(weights,B):
    d=2*len(weights)+1
    data,arcs,groups,fees=positive_simulation(*reduction(weights,B),Q(1,d))
    return [tuple(int(d*x) for x in row) for row in data],{e:int(d*c) for e,c in arcs.items()},groups,fees


def run():
    wide=(2**183+1,2**179+1)
    cases=[
        ((2,2),1,Q(1,7),3),
        ((2,2),2,Q(1,9),2),
        ((2,4,8),7,Q(1,10**4),4),
        ((2,4,8),10,Q(1,11),3),
        (wide,wide[0],Q(1,2**211+1),2),
        (wide,wide[0]+1,Q(1,2**211+1),3),
    ]
    nr=bits=0
    for weights,B,delta,answer in cases:
        optimum,tested,width=check_fixed_modes(positive_integral(weights,B),delta)
        assert optimum==answer
        nr+=tested
        bits=max(bits,width)

    # The same padding removes zeros in the unperturbed symmetric-capacity gadget.
    old=symmetric_unequal(*reduction((2,3),1))
    optimum,tested,width=check_fixed_modes(old,Q(1,49))
    assert optimum==3
    nr+=tested
    bits=max(bits,width)
    print(f"7 padded hardness cases; {nr} fixed-mode exact flow comparisons; largest M has {bits} bits")


if __name__=="__main__":
    run()
