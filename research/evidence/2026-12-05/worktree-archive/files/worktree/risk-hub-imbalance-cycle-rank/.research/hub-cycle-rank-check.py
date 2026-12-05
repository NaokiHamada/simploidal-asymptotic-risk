from collections import deque
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

oracle=run_path(str(Path(__file__).with_name('single-imbalance-check.py')))
flow,verify=(oracle[k] for k in ('directed_saturation','verify'))

def graph_net(edges,x):
    return {(a,b):x[a,b]-x[b,a] for a,b in edges}

def cancel_cycles(edges,x):
    x=x.copy()
    count=0
    while True:
        net=graph_net(edges,x)
        oriented={(a,b) if y>0 else (b,a):abs(y) for (a,b),y in net.items() if y}
        for a,b in oriented:
            pred={b:None}
            queue=deque([b])
            while queue and a not in pred:
                v=queue.popleft()
                for p,q in oriented:
                    if p==v and q not in pred:
                        pred[q]=v
                        queue.append(q)
            if a not in pred:
                continue
            cycle=[(a,b)]
            v=a
            while v!=b:
                u=pred[v]
                cycle.append((u,v))
                v=u
            width=min(oriented[a,b] for a,b in cycle)
            for a,b in cycle:
                x[a,b]-=Q(width,2)
                x[b,a]+=Q(width,2)
            count+=1
            break
        else:
            assert all(Q(z).denominator==1 for z in net.values())
            return {e:int(z) for e,z in net.items()},x,count

def tree_structure(edges,n):
    parents={}
    order=[]
    forest=set()
    for root in range(n):
        if root in parents:
            continue
        parents[root]=None
        queue=deque([root])
        while queue:
            a=queue.popleft()
            order.append(a)
            for i,j in edges:
                b=j if i==a else i if j==a else None
                if b is not None and b not in parents:
                    parents[b]=a
                    forest.add((i,j))
                    queue.append(b)
    return parents,order,forest

def chord_nets(edges,delta):
    parents,order,forest=tree_structure(edges,len(delta))
    chords=tuple(e for e in edges if e not in forest)
    k=sum(max(0,z) for z in delta)
    for values in product(*(range(-min(k,edges[e]),min(k,edges[e])+1) for e in chords)):
        residual=list(delta)
        net=dict(zip(chords,values))
        for (a,b),z in net.items():
            residual[a]-=z
            residual[b]+=z
        for v in reversed(order):
            p=parents[v]
            if p is None:
                if residual[v]!=0:
                    break
            else:
                z=residual[v]
                edge=min(v,p),max(v,p)
                if abs(z)>edges[edge] or abs(z)>k:
                    break
                net[edge]=z if v<p else -z
                residual[p]+=z
        else:
            yield net

def symmetric_residual(edges,y,row,col,caps,n_h, diagonals=None):
    r=list(row)
    c=list(col)
    trimmed={}
    for (a,b),z in y.items():
        if z>0:
            r[a]-=z
            c[b]-=z
        else:
            r[b]+=z
            c[a]+=z
        trimmed[a,b]=edges[a,b]-abs(z)
    assert r==c
    if min(r,default=0)<0:
        return None
    upper={i:min(cap,r[i]) for i,cap in caps.items()}
    if diagonals is None:
        both=flow(trimmed,r,r,upper)
        if both is None:
            return None
        diagonals={i:both[i,i] for i in caps}
        # The directed symmetric residual may use asymmetric entries; transpose averaging
        # proves its fixed realized diagonal vector admits symmetric transport.
    supply=[r[i] if i<n_h else 0 for i in range(len(r))]
    demand=[0 if i<n_h else r[i]-diagonals.get(i,0) for i in range(len(r))]
    if any(q<0 for q in demand):
        return None
    forward=flow(trimmed,supply,demand,{})
    assert forward is not None
    witness={(i,i):z for i,z in diagonals.items()}
    for a,b in edges:
        witness[a,b]=forward[a,b]+max(y[a,b],0)
        witness[b,a]=forward[a,b]+max(-y[a,b],0)
    assert all(isinstance(x,int) for x in witness.values())
    verify(witness,edges,row,col,caps)
    return witness

def check(edges,row,col,modes,prices,n_h):
    delta=tuple(a-b for a,b in zip(row,col))
    candidates=tuple(chord_nets(edges,delta))
    opts=[None,None]
    diagnostics=[0,0,0]
    for bits in product((0,1),repeat=len(modes)):
        caps={v:modes[v][b] for v,b in zip(modes,bits)}
        original=flow(edges,row,col,caps)
        got=next((w for y in candidates if (w:=symmetric_residual(edges,y,row,col,caps,n_h)) is not None),None)
        assert (original is None)==(got is None)
        if original is not None:
            diagnostics[1]+=1
            net,nocycle,count=cancel_cycles(edges,original)
            verify(nocycle,edges,row,col,caps)
            assert net in candidates
            saved={i:original[i,i] for i in caps}
            witness=symmetric_residual(edges,net,row,col,caps,n_h,saved)
            assert witness is not None
            assert all(witness[i,i]==z for i,z in saved.items())
            diagnostics[2]+=count
        fee=sum(cost*b for cost,b in zip(prices,bits))
        for j,w in enumerate((original,got)):
            if w is not None:
                opts[j]=fee if opts[j] is None else min(opts[j],fee)
        diagnostics[0]+=1
    assert opts[0]==opts[1]
    return diagnostics,opts[0],len(candidates)

def controls():
    edges={(0,2):1,(0,3):1,(1,2):1,(1,3):1}
    margins=(1,1,1,1)
    x={(a,b):int((a,b) in {(0,2),(2,1),(1,3),(3,0)}) for e in edges for a,b in (e,e[::-1])}
    x[2,2]=x[3,3]=0
    y,residual,count=cancel_cycles(edges,x)
    assert count==1 and not any(y.values()) and all(residual[a,b]==Q(1,2) for a,b in edges)
    assert symmetric_residual(edges,y,margins,margins,{2:0,3:0},2,{2:0,3:0})
    k=2**90
    # A forest with huge binary imbalance and two balanced reciprocal units beyond the net.
    edges={(0,2):k+1,(1,2):k+1}
    row=(k+1,1,k+2)
    col=(1,k+1,k+2)
    assert check(edges,row,col,{2:(0,2)},(Q(3,7),),2)[1:]==(0,1)
    edges[0,2]=k-1
    assert check(edges,row,col,{2:(0,2)},(Q(3,7),),2)[1:]==(None,0)
    print('odd cycle half-integer repair and 2**90 forest controls passed')

if __name__=='__main__':
    controls()
    stats=[0,0,0,0]
    for topology in product((0,1),repeat=4):
        edges={e:1 for e,b in zip(product(range(2),range(2,4)),topology) if b}
        for h in product((0,1),repeat=2):
            for k in range(4):
                margins=(*h,1,1)
                row=(h[0]+k,*margins[1:])
                col=(h[0],h[1]+k,1,1)
                counts,_,_=check(edges,row,col,{2:(0,1),3:(0,1)},(Q(1,2),Q(3,2)),2)
                for i,v in enumerate(counts,1):
                    stats[i]+=v
                stats[0]+=1
    print('exhaustive small instances / modes / feasible / cycles',stats)
    rng=Random(592846)
    stats=[0,0,0,0]
    for rep in range(190):
        h=rng.randrange(2,5)
        n=rng.randrange(1,5)
        side=rng.randrange(1,h)
        k=rng.randrange(4)
        row=[rng.randrange(4) for i in range(h)]
        col=row.copy()
        for _ in range(k):
            row[rng.randrange(side)]+=1
            col[rng.randrange(side,h)]+=1
        margins=tuple(rng.randrange(1,4) for j in range(n))
        row.extend(margins)
        col.extend(margins)
        pairs=list(product(range(h),range(h,h+n)))
        rng.shuffle(pairs)
        edges={p:rng.randrange(1,4) for p in pairs[:rng.randrange(min(len(pairs),h+n+1)+1)]}
        modes={h+i:(c,min(m,c+rng.randrange(3))) for i,m in enumerate(margins) for c in (rng.randrange(m+1),)}
        costs=tuple(Q(rng.randrange(7),rng.randrange(1,6)) for _ in margins)
        counts,_,_=check(edges,row,col,modes,costs,h)
        for i,v in enumerate(counts,1):
            stats[i]+=v
        stats[0]+=1
    print('seeded general instances / modes / feasible / cycles',stats)


