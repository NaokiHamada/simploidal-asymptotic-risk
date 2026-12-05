from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from random import Random

from bridge_oracle import direct,edge


@dataclass
class Node:
    mode: str
    bag: tuple
    kids: tuple=()
    item: object=None


def validate_decomposition(bags,links,n,edges):
    neighbors=[set() for _ in bags]
    for u,v in links:
        neighbors[u].add(v)
        neighbors[v].add(u)

    def reached(indices,start):
        seen={start}
        active=[start]
        while active:
            u=active.pop()
            todo=(neighbors[u]&indices)-seen
            seen.update(todo)
            active.extend(todo)
        return seen

    assert len(links)+1==len(bags)
    assert reached(set(range(len(bags))),0)==set(range(len(bags)))
    for u in range(n):
        indices={i for i,b in enumerate(bags) if u in b}
        assert indices and reached(indices,min(indices))==indices
    for u,v in edges:
        assert any({u,v}<=set(B) for B in bags)
    return neighbors


def nice(bags,links,n,edges):
    adjacent=validate_decomposition(bags,links,n,edges)
    owners=[[] for _ in bags]
    for e in edges:
        i=next(i for i,bag in enumerate(bags) if set(e)<=set(bag))
        owners[i].append(e)

    def move(node,target):
        old=set(node.bag)
        for v in sorted(old-target):
            old.remove(v)
            node=Node("forget",tuple(sorted(old)),(node,),v)
        for v in sorted(target-old):
            old.add(v)
            node=Node("introduce",tuple(sorted(old)),(node,),v)
        return node

    def visit(i,parent):
        bag=set(bags[i])
        kids=[move(visit(v,i),bag) for v in sorted(adjacent[i]-{parent})]
        if kids:
            node=kids[0]
            for child in kids[1:]:
                node=Node("join",node.bag,(node,child))
        else:
            node=move(Node("leaf",()),bag)
        for e in owners[i]:
            node=Node("edge",node.bag,(node,),e)
        return node

    root=move(visit(0,None),set())
    stats=Counter()
    edge_count=Counter()
    forget_count=Counter()

    def note(node):
        assert len(node.bag)<=max(map(len,bags))
        stats[node.mode]+=1
        if node.mode=="edge":
            edge_count[node.item]+=1
        if node.mode=="forget":
            forget_count[node.item]+=1
        for child in node.kids:
            note(child)

    note(root)
    assert edge_count==Counter(edges.keys())
    assert forget_count==Counter(range(n))
    return root,stats


def least(table,state,value):
    if state not in table or value[0]<table[state][0]:
        table[state]=value


def solve(data,caps,fees,bags,links):
    root,stats=nice(bags,links,len(data),caps)
    margins=[2*r for r,_,_ in data]

    def table(node):
        name=node.mode
        if name=="leaf":
            assert node.bag==() and not node.kids
            return {(): (0,set(),{})}
        old=table(node.kids[0])
        old_bag=node.kids[0].bag
        ans={}
        if name=="introduce":
            u=node.item
            assert set(node.bag)==set(old_bag)|{u} and u not in old_bag
            j=node.bag.index(u)
            for state,record in old.items():
                ans[state[:j]+(0,)+state[j:]]=record
        elif name=="edge":
            u,v=node.item
            assert node.bag==old_bag and u in old_bag and v in old_bag
            a,b=node.bag.index(u),node.bag.index(v)
            cap=min(2*caps[node.item],margins[u],margins[v])
            for state,(value,opens,loads) in old.items():
                assert node.item not in loads
                bound=min(cap,margins[u]-state[a],margins[v]-state[b])
                for load in range(bound+1):
                    nxt=list(state)
                    nxt[a]+=load
                    nxt[b]+=load
                    least(ans,tuple(nxt),(value,opens,loads|{node.item:load}))
        elif name=="forget":
            u=node.item
            j=old_bag.index(u)
            assert node.bag==old_bag[:j]+old_bag[j+1:]
            r,c,b=data[u]
            for state,(value,opens,loads) in old.items():
                deficit=2*r-state[j]
                if deficit<=2*c:
                    pay=0
                    chosen=opens
                elif deficit<=2*(c+b) and fees[u] is not None:
                    pay=fees[u]
                    assert u not in opens
                    chosen=opens|{u}
                else:
                    continue
                least(ans,state[:j]+state[j+1:],(value+pay,chosen,loads))
        else:
            assert name=="join" and node.bag==old_bag==node.kids[1].bag
            other=table(node.kids[1])
            for a,(x,S,F) in old.items():
                for b,(y,T,G) in other.items():
                    total=tuple(i+j for i,j in zip(a,b))
                    if all(z<=margins[u] for u,z in zip(node.bag,total)):
                        assert not S&T and not F.keys()&G.keys()
                        least(ans,total,(x+y,S|T,F|G))
        return ans

    return table(root).get(()),stats


def optimum(data,caps,fees):
    eligible=[i for i,p in enumerate(fees) if p is not None]
    return min((sum(fees[u] for u in S)
                for k in range(len(eligible)+1) for S in combinations(eligible,k)
                if direct(data,caps,S,0)),default=None)


def verify(data,caps,fees,bags,links):
    expected=optimum(data,caps,fees)
    result,stats=solve(data,caps,fees,bags,links)
    assert (result and result[0])==expected,(data,caps,fees,bags,expected,result)
    if result is not None:
        cost,opened,loads=result
        assert sum(fees[v] for v in opened)==cost and set(loads)==set(caps)
        assert all(0<=x<=2*caps[e] for e,x in loads.items())
        for v,(r,c,b) in enumerate(data):
            d=2*r-sum(x for e,x in loads.items() if v in e)
            assert 0<=d<=2*(c+(b if v in opened else 0))
    return result,stats


def reduction(weights,B):
    data=[(B,0,0),(sum(weights)-B,0,0)]
    fees=[None,None]
    caps={}
    bags=[(0,1)]
    links=[]
    for i,w in enumerate(weights):
        a,b,c=range(2+3*i,5+3*i)
        start=len(bags)
        bags.extend([(0,1,a),(1,a,b),(1,b,c)])
        links.extend([(0,start),(start,start+1),(start+1,start+2)])
        caps.update({edge(u,v):w for u,v in [(0,a),(a,b),(b,c),(c,1)]})
        data.extend([(2*w,0,2*w),(w,0,0),(2*w,0,2*w)])
        fees.extend([1,None,1])
    return data,caps,fees,bags,links


def run():
    assert verify([],{},[],[()],[])[0][0]==0
    # Shared hub must pay once, after summing its two joined incident loads.
    data=[(3,0,1),(1,0,0),(1,0,0)]
    caps={(0,1):1,(0,2):1}
    fees=[Q(7,3),None,None]
    bags=[(0,),(0,1),(0,2)]
    result,stats=verify(data,caps,fees,bags,[(0,1),(0,2)])
    assert result[0]==Q(7,3) and stats['join']==1

    triangle={(0,1):1,(1,2):1,(0,2):1}
    result,_=verify([(1,0,0)]*3,triangle,[None]*3,[(0,1,2)],[])
    assert result[2]=={e:1 for e in triangle}
    too_large={e:2**168+1 for e in triangle}
    assert verify([(1,0,0)]*3,too_large,[None]*3,[(0,1,2)],[])[0][2]==result[2]
    finite=triangle.copy()
    finite[0,1]=0
    assert verify([(1,0,0)]*3,finite,[None]*3,[(0,1,2)],[])[0] is None

    result,stats=verify([(1,0,1)]*2,{},[Q(1,2**180+1),Q(2**200+3,11)],
                        [(),(0,),(1,)],[(0,1),(0,2)])
    assert stats['join']==1 and result[1]=={0,1}
    for B,yes in [(3,True),(4,False)]:
        reduction_data=reduction([2,3,3],B)
        answer,stats=verify(*reduction_data)
        assert answer is not None and (answer[0]<=3)==yes and stats['join']

    rng=Random(230)
    nodes=0
    for _ in range(108):
        n=rng.randint(1,7)
        k=rng.randint(0,3)
        bags=[(0,)]
        links=[]
        for v in range(1,n):
            parent=rng.randrange(len(bags))
            shared=rng.sample(bags[parent],rng.randrange(min(k,len(bags[parent]))+1))
            links.append((parent,len(bags)))
            bags.append(tuple(sorted(shared+[v])))
        possible={edge(i,j) for B in bags for i,j in combinations(B,2)}
        caps={e:rng.randrange(4) for e in sorted(possible) if rng.randrange(4)}
        data=[]
        fees=[]
        for _ in range(n):
            r=rng.randrange(4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((r,c,b))
            fees.append(None if rng.randrange(4)==0 else Q(rng.randrange(9),rng.randrange(1,8)))
        _,counts=verify(data,caps,fees,bags,links)
        nodes+=counts['join']
    print(f"116 exact tree-decomposition optimum checks and {nodes} seeded joins; "
          "half-integral traceback, clipped finite caps, one fee across join, and width-two bands passed")


if __name__=="__main__":
    run()
