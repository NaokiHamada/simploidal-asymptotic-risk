from collections import deque
from fractions import Fraction as Q
from itertools import product
from random import Random

def directed_saturation(edges, row, col, caps, settled=None):
    n = len(row)
    source, sink = 2*n, 2*n+1
    residual = [dict() for _ in range(2*n+2)]
    originals = {}
    def arc(a,b,v):
        assert v>=0 and b not in residual[a]
        residual[a][b] = v
        residual[b][a] = 0
    for v,(r,c) in enumerate(zip(row,col)):
        diagonal = settled.get(v,0) if settled is not None else 0
        arc(source,v,r-diagonal)
        arc(n+v,sink,c-diagonal)
    for a,b in edges:
        for i,j in ((a,b),(b,a)):
            arc(i,n+j,edges[a,b])
            originals[i,j]=edges[a,b]
    for v, cap in caps.items():
        if settled is None:
            arc(v,n+v, cap)
            originals[v,v]=cap
    while True:
        pred={source:None}
        queue=deque([source])
        while queue and sink not in pred:
            a=queue.popleft()
            for b, v in residual[a].items():
                if v>0 and b not in pred:
                    pred[b]=a
                    queue.append(b)
        if sink not in pred:
            if any(residual[source].values()):
                return None
            values={(a,b):cap-residual[a][n+b] for (a,b), cap in originals.items()}
            values.update({(v,v): z for v,z in (settled or {}).items()})
            return values
        path=[]
        b=sink
        while b!=source:
            a=pred[b]
            path.append((a,b))
            b=a
        delta=min(residual[a][b] for a,b in path)
        for a,b in path:
            residual[a][b]-=delta
            residual[b][a]+=delta

def verify(x, edges, row, col, caps):
    n=len(row)
    for (a,b),v in x.items():
        assert v>=0
        assert v <= (caps.get(a,0) if a==b else edges.get(tuple(sorted((a,b))),0))
    for v in range(n):
        assert sum(x.get((v,w),0) for w in range(n))==row[v]
        assert sum(x.get((w,v),0) for w in range(n))==col[v]

def all_paths(edges, s,t):
    if s==t:
        yield (s,)
        return
    def extend(path):
        end=path[-1]
        for a,b in edges:
            v=b if a==end else a if b==end else None
            if v is None or v in path:
                continue
            candidate=(*path,v)
            if v==t:
                yield candidate
            else:
                yield from extend(candidate)
    yield from extend((s,))

def path_edges(path):
    return tuple(tuple(sorted(pair)) for pair in zip(path,path[1:]))

def basis_paths(edges, s,t):
    visited={s}
    stack=[s]
    tree=set()
    while stack:
        a=stack.pop()
        for i,j in edges:
            b=j if i==a else i if j==a else None
            if b is not None and b not in visited:
                tree.add((i,j))
                visited.add(b)
                stack.append(b)
    if t not in visited:
        return set()
    basis=[set(path_edges(next(all_paths(tree,a,b))))|{(a,b)}
           for a,b in edges if a in visited and (a,b) not in tree]
    root=set(path_edges(next(all_paths(tree,s,t))))
    found=set()
    for bits in product((0,1),repeat=len(basis)):
        chosen=root.copy()
        for bit,cycle in zip(bits,basis):
            if bit:
                chosen ^= cycle
        for path in all_paths(chosen,s,t):
            if set(path_edges(path))==chosen:
                found.add(path)
    return found

def canonical(x, edges, row, col, caps, s,t):
    verify(x,edges,row,col,caps)
    total={(a,b):x[a,b]+x[b,a] for a,b in edges}
    orig_degrees={v:sum(q for edge,q in total.items() if v in edge) for v in range(len(row))}
    removed=0
    # An edge plus an alternative path makes an odd-total cycle.
    while True:
        odd={edge for edge,q in total.items() if q%2}
        for a,b in odd:
            route=next(all_paths(odd-{(a,b)},a,b),None)
            if route:
                cycle=(*path_edges(route),(a,b))
                assert len(cycle)%2==0
                for j,edge in enumerate(cycle):
                    total[edge]+=1 if j%2==0 else -1
                    assert 0<=total[edge]<=2*edges[edge]
                removed+=1
                break
        else:
            break
    assert orig_degrees=={v:sum(q for edge,q in total.items() if v in edge) for v in range(len(row))}
    path=next(all_paths(odd,s,t))
    assert set(path_edges(path))==odd
    rebuild={}
    for (a,b),q in total.items():
        rebuild[a,b]=rebuild[b,a]=q//2
    for a,b in zip(path,path[1:]):
        rebuild[a,b]+=1
    rebuild.update({(v,v):x.get((v,v),0) for v in caps})
    verify(rebuild,edges,row,col,caps)
    return path,removed

def path_reduction(edges, row, col, caps, path):
    residual=[min(a,b) for a,b in zip(row,col)]
    for v in path[1:-1]:
        residual[v]-=1
        if residual[v]<0:
            return None
    reduced=edges.copy()
    for e in path_edges(path):
        reduced[e]-=1
    clipped={v:min(z,residual[v]) for v,z in caps.items()}
    w=directed_saturation(reduced,residual,residual,clipped)
    if w is None:
        return None
    out={(a,b):Q(w[a,b]+w[b,a],2) for a,b in w if a!=b}
    out.update({(i,i):w.get((i,i),0) for i in caps})
    for a,b in zip(path,path[1:]):
        out[a,b]+=1
    verify(out,edges,row,col,caps)
    return out

def audit(edges, row, col, modes, fees, s,t, sync=True):
    paths=tuple(all_paths(edges,s,t))
    assert set(paths)==basis_paths(edges,s,t)
    vertex_ids=tuple(modes)
    original_cost=path_cost=None
    tested=cycle_count=0
    for bits in product((0,1),repeat=len(modes)):
        caps={v:modes[v][bit] for v,bit in zip(vertex_ids,bits)}
        primary=directed_saturation(edges,row,col,caps)
        alternatives=tuple(path for path in paths if path_reduction(edges,row,col,caps,path) is not None)
        assert (primary is not None)==bool(alternatives)
        fee=sum(cost*bit for cost,bit in zip(fees,bits))
        if primary is not None:
            path,removed=canonical(primary,edges,row,col,caps,s,t)
            assert path in alternatives
            cycle_count+=removed
            original_cost=fee if original_cost is None else min(fee,original_cost)
        if alternatives:
            path_cost=fee if path_cost is None else min(fee,path_cost)
        if sync:
            one=[min(a,b) for a,b in zip(row,col)]
            two=one.copy()
            one[s]+=1
            two[t]+=1
            joint=False
            for z in product(*(range(min(row[v],bound)+1) for v,bound in caps.items())):
                diagonal=dict(zip(caps,z))
                if directed_saturation(edges,one,one,caps,diagonal) is not None and directed_saturation(edges,two,two,caps,diagonal) is not None:
                    joint=True
                    break
            assert joint == bool(alternatives)
        tested+=1
    assert original_cost==path_cost
    return tested,cycle_count,original_cost

def controls():
    # Chain obstruction with every margin positive and a paid unit at the middle hub.
    row=(2,1,1,1,1,1,1,1)
    col=(1,2,1,1,1,1,1,1)
    edge={e:1 for e in ((0,3),(2,3),(2,4),(1,4),(0,5),(1,6),(2,7))}
    mode={3:(1,1),4:(1,1),5:(0,0),6:(0,0),7:(0,1)}
    caps={v:a for v,(a,b) in mode.items()}
    assert directed_saturation(edge,row,row,caps) is not None
    assert directed_saturation(edge,col,col,caps) is not None
    assert directed_saturation(edge,row,col,caps) is None
    assert audit(edge,row,col,mode,(0,0,0,0,Q(17,5)),0,1)[2]==Q(17,5)
    # A deliberately noncanonical witness with a directed 4-cycle.
    edge={(0,3):1,(1,3):1,(2,4):1,(1,4):1,(1,5):1,(2,5):1}
    row=(1,1,1,1,1,1)
    col=(0,2,1,1,1,1)
    witness={(a,b):0 for a,b in (*edge.keys(),*((b,a) for a,b in edge))}
    for a,b in ((0,3),(3,1),(2,4),(4,1),(1,5),(5,2)):
        witness[a,b]=1
    assert canonical(witness,edge,row,col,{3:0,4:0,5:0},0,1)==((0,3,1),1)
    print('positive connected companion failure and forced odd-edge cycle validated')

if __name__=='__main__':
    controls()
    rng=Random(257729)
    stats=[0,0,0,0]
    for n in (2,3):
        for bits in product((0,1),repeat=2*n):
            edge={(h,2+i):1 for j,(h,i) in enumerate(product(range(2),range(n))) if bits[j]}
            for base in product((0,1),repeat=2):
                row=(base[0]+1,base[1])+(1,)*n
                col=(base[0],base[1]+1)+(1,)*n
                tested,removed,opt=audit(edge,row,col,{2+i:(0,1) for i in range(n)},tuple(Q(i+2,i+1) for i in range(n)),0,1)
                stats[0]+=1
                stats[1]+=tested
                stats[2]+=removed
                stats[3]+=opt is not None
    print('exhaustive two-hub support/margins, instances/modes/cycles/feasible',stats)
    stats=[0,0,0,0]
    for rep in range(150):
        h=rng.randrange(2,5)
        n=rng.randrange(1,5)
        s,t=rng.sample(range(h),2)
        base=[rng.randrange(4) for i in range(h)]
        row=base.copy()
        col=base.copy()
        row[s]+=1
        col[t]+=1
        leaf=[rng.randrange(1,4) for i in range(n)]
        row+=leaf
        col+=leaf
        edge={(i,h+j):rng.randrange(1,4) for i,j in product(range(h),range(n)) if rng.randrange(3)}
        mode={h+i:(a, min(r,a+rng.randrange(3))) for i,r in enumerate(leaf) for a in (rng.randrange(r+1),)}
        costs=tuple(Q(rng.randrange(10),rng.randrange(1,7)) for i in range(n))
        tested,removed,opt=audit(edge,row,col,mode,costs,s,t)
        stats[0]+=1
        stats[1]+=tested
        stats[2]+=removed
        stats[3]+=opt is not None
    print('seeded variable-hub support, instances/modes/cycles/feasible',stats)


