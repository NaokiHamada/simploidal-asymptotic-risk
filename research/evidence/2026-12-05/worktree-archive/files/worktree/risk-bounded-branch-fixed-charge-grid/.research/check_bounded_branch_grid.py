from fractions import Fraction as Q
from itertools import combinations
from random import Random

from bridge_oracle import direct,edge


def best(table,key,value):
    if key not in table or value[0]<table[key][0]:
        table[key]=value


def join(a,b):
    return a[0]+b[0],a[1]|b[1],a[2]|b[2]


def charge(data,fees,v,degree):
    r,c,b=data[v]
    rem=2*r-degree
    if rem<0 or rem>2*(c+b):
        return None
    if rem<=2*c:
        return 0,set(),{}
    return (fees[v],{v},{}) if fees[v] is not None else None


def paths_of(root,edges):
    adj={}
    for u,v in edges:
        adj.setdefault(u,[]).append(v)
        adj.setdefault(v,[]).append(u)
    marked={root}|{u for u in adj if len(adj[u])>=3}
    unseen=set(edges)
    paths=[]
    for start in sorted(marked):
        for neighbor in adj[start]:
            if edge(start,neighbor) not in unseen:
                continue
            prev,current=start,neighbor
            path=[prev,current]
            unseen.remove(edge(prev,current))
            while current not in marked:
                assert len(adj[current])==2
                future=next(v for v in adj[current] if v!=prev)
                unseen.remove(edge(current,future))
                path.append(future)
                prev,current=current,future
            paths.append(path)
    assert not unseen
    return sorted(marked),paths


def solve_grid(data,fees,caps,blocks,roots):
    vertex_tables={}
    block_tables={}
    path_lengths=[]
    mark_counts=[]

    def max_load(e):
        u,v=e
        return 2*min(caps[e],data[u][0],data[v][0])

    def vertex(v):
        out={0:(0,set(),{})}
        for E in blocks.get(v,[]):
            other=block(v,E)
            nxt={}
            for a,x in out.items():
                for b,y in other.items():
                    if a+b<=2*data[v][0]:
                        best(nxt,a+b,join(x,y))
            out=nxt
        complete={}
        for external in range(2*data[v][0]+1):
            for s,child in out.items():
                fee=charge(data,fees,v,external+s)
                if fee is not None:
                    best(complete,external,join(child,fee))
        vertex_tables[v]=complete
        return complete

    def path_table(P,children):
        links=[edge(u,v) for u,v in zip(P,P[1:])]
        L=[max_load(e) for e in links]
        out={}
        for first in range(L[0]+1):
            states={first:(0,set(),{links[0]:first})}
            for j,v in enumerate(P[1:-1],1):
                nxt={}
                for prev,a in states.items():
                    for future in range(L[j]+1):
                        b=children[v].get(prev+future)
                        if b is not None:
                            best(nxt,future,join(join(a,b),(0,set(),{links[j]:future})))
                states=nxt
            for last,witness in states.items():
                out[first,last]=witness
        return out

    def block(root,E):
        names={v for e in E for v in e}
        child={v:vertex(v) for v in sorted(names-{root})}
        if len(E)==1:
            e=E[0]
            v=next(iter(names-{root}))
            result={t:join(rec,(0,set(),{e:t}))
                    for t,rec in child[v].items() if t<=max_load(e)}
            block_tables[root,tuple(E)]=result
            return result
        marks,paths=paths_of(root,E)
        path_lengths.extend(len(P)-1 for P in paths)
        mark_counts.append(len(marks))
        index={v:i for i,v in enumerate(marks)}
        states={(0,)*len(marks):(0,set(),{})}
        for P in paths:
            a,b=index[P[0]],index[P[-1]]
            nxt={}
            profiles=path_table(P,child)
            for s,x in states.items():
                for (left,right),rec in profiles.items():
                    totals=list(s)
                    totals[a]+=left
                    totals[b]+=right
                    if totals[a]<=2*data[P[0]][0] and totals[b]<=2*data[P[-1]][0]:
                        best(nxt,tuple(totals),join(x,rec))
            states=nxt
        result={}
        for sums,x in states.items():
            for v,t in zip(marks,sums):
                if v==root:
                    continue
                entry=child[v].get(t)
                if entry is None:
                    break
                x=join(x,entry)
            else:
                best(result,sums[index[root]],x)
        block_tables[root,tuple(E)]=result
        return result

    witness=(0,set(),{})
    for r in roots:
        table=vertex(r)
        if 0 not in table:
            witness=None
        elif witness is not None:
            witness=join(witness,table[0])
    return witness,vertex_tables,block_tables,path_lengths,mark_counts


def brute(data,caps,fees):
    eligible=[u for u,p in enumerate(fees) if p is not None]
    return min((sum(fees[u] for u in S) for k in range(len(eligible)+1)
                for S in combinations(eligible,k) if direct(data,caps,S,0)),default=None)


def verify(data,fees,caps,blocks,roots):
    expected=brute(data,caps,fees)
    actual,table,by_block,lengths,marks=solve_grid(data,fees,caps,blocks,roots)
    assert (actual and actual[0])==expected,(data,fees,caps,blocks,expected,actual)
    if actual is not None:
        cost,opened,witness=actual
        assert sum(fees[u] for u in opened)==cost
        assert set(witness)==set(caps)
        for u,(r,c,b) in enumerate(data):
            degree=sum(x for e,x in witness.items() if u in e)
            assert 0<=2*r-degree<=2*(c+(b if u in opened else 0))
        assert all(0<=x<=2*caps[e] for e,x in witness.items())
    return actual,table,by_block,lengths,marks


def common_edges(paths):
    return sorted({edge(u,v) for P in paths for u,v in zip(P,P[1:])})


def check():
    triangle=[(0,1),(0,2),(1,2)]
    result,table,_,lengths,marks=verify([(1,0,0)]*3,[None]*3,{e:1 for e in triangle},{0:[triangle]},[0])
    assert result[2]=={e:1 for e in triangle}  # scaled load one is physical load one half
    assert 1 not in table[0] and lengths==[3] and marks==[1]
    assert direct([(1,0,0)]*3,{e:1 for e in triangle},[],Q(1,2))  # real completion needs quarters
    huge={e:2**160+1 for e in triangle}
    assert verify([(1,0,0)]*3,[None]*3,huge,{0:[triangle]},[0])[0][2]==result[2]

    P=[(0,2,1),(0,3,4,1),(0,5,1)]
    E=common_edges(P)
    child=[(4,6),(4,7),(6,7)]
    margins=[(1,0,1)]*8
    fees=[Q(i+1,2**(i+1)+1) for i in range(8)]
    result,_,_,lengths,marks=verify(margins,fees,{e:2 for e in E+child},
                                   {3:[E],4:[child]},[3])
    assert max(marks)==3 and len(lengths)==5

    wide=[(0,2+i,1) for i in range(7)]
    E=common_edges(wide)
    costs=[None,None]+[Q(i+1,3*i+1) for i in range(7)]
    verify([(3,0,0),(4,0,0)]+[(2,0,2)]*7,costs,{e:1 for e in E},{0:[E]},[0])

    paths=[[0,4,1]]+[list(e) for e in combinations(range(4),2) if e!=(0,1)]
    E=common_edges(paths)
    verify([(2,0,2)]*6,[Q(i+1,5) for i in range(6)],{e:1 for e in E+[(4,5)]},
           {4:[E,[(4,5)]]},[4])

    edges=[(0,1),(2,3)]
    fees=[Q(1,2**511+1),Q(2**503+1,19),Q(1,5),Q(23,2**200+1)]
    verify([(1,0,1)]*4,fees,{e:0 for e in edges},{0:[[(0,1)]],2:[[(2,3)]]},[0,2])

    # A length-one chain has no subsequent transition to enforce its cap.
    E=common_edges([(0,1),(0,2,1),(0,3,1)])
    r=[(4,0,0),(4,0,0),(2,2,0),(2,2,0)]
    caps={e:1 for e in E}
    assert verify(r,[None]*4,caps,{0:[E]},[0])[0] is None
    caps[0,1]=2
    assert verify(r,[None]*4,caps,{0:[E]},[0])[0] is not None
    rng=Random(229)
    affordable=0
    for _ in range(96):
        if rng.randrange(2):
            P=[(0,2,1),(0,3,1),(0,4,1)]
            if rng.randrange(2):
                P[-1]=(0,4,5,1)
            n=1+max(v for p in P for v in p)
            root=rng.randrange(n)
            E=common_edges(P)
            blocks={root:[E]}
        else:
            root=0
            n=5
            E=[(0,1),(1,2),(0,2)]
            T=[(1,3),(3,4),(1,4)]
            blocks={0:[E],1:[T]}
            E=E+T
        if rng.randrange(3)==0:
            shared=rng.randrange(n)
            branch=edge(shared,n)
            blocks.setdefault(shared,[]).append([branch])
            E=E+[branch]
            n+=1
        data=[]
        fees=[]
        caps={e:rng.randrange(4) for e in E}
        for v in range(n):
            r=rng.randrange(4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((r,c,b))
            fees.append(None if rng.randrange(4)==0 else Q(rng.randrange(8),rng.randint(1,7)))
        if verify(data,fees,caps,blocks,[root])[0] is not None:
            affordable+=1
    print(f"104 exact block-grid optimum comparisons, {affordable} feasible seeded cases, "
          "including half-integral, conditional quarter, split-root, loop, many-path and wide-fee checks")


if __name__=="__main__":
    check()
