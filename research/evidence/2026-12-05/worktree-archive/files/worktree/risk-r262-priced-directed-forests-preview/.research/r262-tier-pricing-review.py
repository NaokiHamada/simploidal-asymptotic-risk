from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path
import sys

reference=Path(__file__).resolve().parents[2]/"risk-bounded-cycle-rank-reciprocal-core/.research"
sys.path.insert(0,str(reference))
old=run_path(str(reference/"bounded-rank-core-check.py"))
direct=run_path(str(reference/"directed_oracle.py"))["direct"]

def literal(R,S,arcs,tiers):
    return min((sum(p for c,p in levels) for levels in product(*tiers)
                if direct([(r,s,c,0) for r,s,(c,p) in zip(R,S,levels)],arcs,())),default=None)

def overlap_union(intervals):
    sorted_bands=sorted(intervals)
    if not sorted_bands: return None
    left,right=sorted_bands[0]
    for a,b in sorted_bands[1:]:
        assert a<=right, sorted_bands
        right=max(right,b)
    return left,right

class Tree:
    def __init__(self,v,children,margin,caps,tiers,B,C):
        self.v=v
        self.r=margin[v]
        self.tiers=tiers[v]
        self.children=[Tree(u,children,margin,caps,tiers,B,caps[v,u]) for u in children[v]]
        self.aggregates=[[(Q(0),Q(0))]*(B+1)]
        for child in self.children:
            old_table=self.aggregates[-1]
            self.aggregates.append([overlap_union(
                (x[0]+y[0],x[1]+y[1]) for j in range(b+1)
                if (x:=old_table[j]) is not None and (y:=child.table[b-j]) is not None
            ) for b in range(B+1)])
        self.table=[overlap_union(
            (a,b) for c,p in self.tiers
            if p<=k and (state:=self.aggregates[-1][k-p]) is not None
            and (a:=max(0,self.r-min(c,self.r)-state[1]))<=(b:=min(C,self.r-state[0]))
        ) for k in range(B+1)]
        nonempty=[x for x in self.table if x is not None]
        assert all(a>=c and b<=d for (a,b),(c,d) in zip(nonempty,nonempty[1:]))

    def recover(self,k,p,transport,selected):
        for i,(c,fee) in enumerate(self.tiers):
            if fee>k or (state:=self.aggregates[-1][k-fee]) is None: continue
            a=max(state[0],self.r-min(c,self.r)-p)
            b=min(state[1],self.r-p)
            if a<=b: break
        else: raise AssertionError((k,p,self.table))
        used=a
        budget=k-fee
        for j,child in reversed(list(enumerate(self.children))):
            for left in range(budget+1):
                C=self.aggregates[j][left]
                D=child.table[budget-left]
                if C is None or D is None: continue
                low=max(D[0],a-C[1]); high=min(D[1],a-C[0])
                if low<=high: break
            else: raise AssertionError((k,p))
            child.recover(budget-left,low,transport,selected)
            transport[self.v,child.v]=transport[child.v,self.v]=low
            budget=left
            a-=low
        transport[self.v,self.v]=self.r-p-used
        selected[self.v]=i

def solve(R,S,arcs,tiers,B):
    data=[(a,b,0,0) for a,b in zip(R,S)]
    plan=old["prep"](data,arcs)
    if plan is None: return None
    beta,P,M,net,reserve,caps,one,children,blocks=plan
    core={v for e in one for v in e}|{v for _,es in blocks for e in es for v in e}
    faces=set(P); tables=[]
    for vs,es in blocks:
        roots=tuple(Tree(v,children,M,caps,tiers,B,M[v] if v in core else 0) for v in vs)
        states=[]
        for root in roots:
            seen={}
            for b,interval in enumerate(root.table):
                if interval is not None: seen.setdefault(interval,b)
            states.append(tuple((b,x) for x,b in seen.items()))
        feasible=[]
        for choice in product(*states):
            k=sum(b for b,_ in choice)
            if k>B: continue
            projected=old["fmap"](old["block_rows"](beta,vs,es,arcs,one,net,choice),len(es))
            if projected is not None:
                faces.update(projected[0])
                feasible.append((k,*projected,choice))
        if not feasible: return None
        tables.append((vs,es,roots,feasible))
    best=None
    for rows in combinations(faces,beta):
        t=old["intersection"](rows,beta)
        if t is None or not old["has"](P,t): continue
        choices=[]
        for vs,es,roots,feasible in tables:
            viable=[x for x in feasible if old["has"](x[1],t)]
            if not viable: break
            choices.append((vs,es,roots,min(viable,key=lambda x:x[0])))
        else:
            fee=sum(pick[0] for *_,pick in choices)
            if fee>B or (best is not None and fee>=best[0]): continue
            q={e:old["value"](f,t) for e,f in one.items()}
            for vs,es,roots,(_,_,trace,states) in choices:
                q.update(zip(es,old["restore"](t,trace)))
            transport={}
            selected={}
            for vs,es,roots,(_,_,trace,states) in choices:
                for v,root,(k,band) in zip(vs,roots,states):
                    root.recover(k,sum(x for e,x in q.items() if v in e),transport,selected)
            for e,x in reserve.items():
                transport[e]=transport.get(e,0)+x
            for (a,b),x in q.items():
                half=old["value"](net[a,b],t)/2
                transport[a,b]=x+half
                transport[b,a]=x-half
            assert all(0<=x<=(tiers[u][selected[u]][0] if u==v else arcs.get((u,v),0)) for (u,v),x in transport.items())
            assert tuple(sum(x for (u,v),x in transport.items() if u==i) for i in range(len(R)))==R
            assert tuple(sum(x for (u,v),x in transport.items() if v==i) for i in range(len(R)))==S
            assert sum(tiers[v][i][1] for v,i in selected.items())==fee
            best=fee,selected
    return best

def check(R,S,arcs,tiers):
    exact=literal(R,S,arcs,tiers)
    B=sum(max(p for c,p in t) for t in tiers)
    found=solve(R,S,arcs,tiers,B)
    assert (None if found is None else found[0])==exact
    if exact:
        assert solve(R,S,arcs,tiers,exact-1) is None
        assert solve(R,S,arcs,tiers,exact)[0]==exact
    return exact

# With all prices integral, the cap on the attached edge forces the last tier.
R=S=(Q(1),)*4
caps={(0,1):Q(1),(1,2):Q(1),(2,0):Q(1),(0,3):Q(1,3),(3,0):Q(1,3)}
tiers=[[(Q(1),0),(Q(2),1)]]*3+[[(Q(0),0),(Q(1,3),1),(Q(2,3),2),(Q(2,3),4)]]
assert check(R,S,caps,tiers)==2
# Equal-price tiers, no free choice at one label, and a budget-zero free enlargement.
assert check((Q(1),Q(1)),(Q(1),Q(1)),{(0,1):Q(1,2),(1,0):Q(1,2)},
             (((Q(0),0),(Q(1,2),0)),((Q(1,3),1),(Q(1,2),1),(Q(1),3))))==1

rng=Random(120426)
counts={}
for no in range(126):
    case=no%3
    support=[(0,1),(1,2),(1,3),(3,4)] if case==0 else [(0,1),(1,2),(0,2),(2,3),(3,4)] if case==1 else [(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]
    arcs={}
    for a,b in support:
        if rng.randrange(2): a,b=b,a
        arcs[a,b]=Q(rng.randrange(1,5),rng.randrange(1,5))
        if rng.randrange(2): arcs[b,a]=Q(rng.randrange(1,5),rng.randrange(1,5))
    flow={e:c*rng.choice((Q(0),Q(1,3),Q(1,2),Q(1))) for e,c in arcs.items()}
    flow.update({(v,v):Q(rng.randrange(3),3) for v in range(5)})
    R=tuple(sum(x for (a,b),x in flow.items() if a==v) for v in range(5))
    S=tuple(sum(x for (a,b),x in flow.items() if b==v) for v in range(5))
    tiers=[]
    for v in range(5):
        # Costs and caps intentionally not in sorted order, with equal and dominated choices.
        levels=[(Q(rng.randrange(4),3),rng.randrange(2)) for _ in range(2)]
        if v in (0,2): levels.append((Q(1),rng.randrange(4)))
        tiers.append(tuple(levels))
    actual=check(R,S,arcs,tiers)
    counts.setdefault(case,[0,0,0])
    counts[case][0]+=1
    counts[case][1]+=actual==0
    counts[case][2]+=actual is not None and actual>0

# A budget-H arbitrary witness does not imply the FPTAS bound; minimum does.
n=3
R=S=(Q(1),)*n
w=(((Q(1),Q(1)),),((Q(1),Q(3,5)),(Q(1),Q(9,10))),((Q(1),Q(3,5)),(Q(1),Q(9,10))))
eps=Q(1,10)
H=int(2*n/eps)
opt=literal(R,S,{},w)
assert opt==Q(11,5)
for U in map(Q,(1,2,3)):
    unit=eps*U/(2*n)
    scaled=tuple(tuple((c,int(f/unit)) for c,f in t if f<=U) for t in w)
    ans=solve(R,S,{},scaled,H)
    if U<3: assert ans is None
    else:
        assert ans[0]==44
        assert sum(w[v][i][1] for v,i in ans[1].items())==opt
        expensive=sum(t[-1][1] for t in w)
        assert sum(t[-1][1] for t in scaled)==56<=H and expensive==Q(14,5)>(1+eps)*opt
print("cases, zero-cost, positive-cost:",counts)
print("Forest and capped trees recover at exact budget and reject one-short. Scaled cheapest 44 vs arbitrary 56, original 11/5 vs 14/5.")
def ceil_feasible(R,S,arcs,tiers,M):
    data=[]
    for r,s,levels in zip(R,S,tiers):
        permitted=[c for c,p in levels if p<=M]
        if not permitted: return False
        data.append((r,s,max(permitted),0))
    return direct(data,arcs,())

def approximate(R,S,arcs,tiers,eps):
    if any(not t for t in tiers): return None
    prices=sorted({p for levels in tiers for c,p in levels})
    if not ceil_feasible(R,S,arcs,tiers,prices[-1]): return None
    if ceil_feasible(R,S,arcs,tiers,0): return Q(0)
    M=next(p for p in prices if ceil_feasible(R,S,arcs,tiers,p))
    assert M>0
    U=M
    ceiling=len(R)*M
    outcomes=[]
    H=int(2*len(R)/eps)
    while True:
        delta=eps*U/(2*len(R))
        retained=[[(c,p) for c,p in t if p<=U] for t in tiers]
        scaled=[[(c,int(p/delta)) for c,p in t] for t in retained]
        found=solve(R,S,arcs,scaled,H)
        if found is not None:
            outcomes.append(sum(retained[v][i][1] for v,i in found[1].items()))
        if U==ceiling: break
        U=min(2*U,ceiling)
    return min(outcomes)

stats=[0,0,0,0]
rng=Random(120427)
for i in range(36):
    R=S=(Q(1),)*4
    arcs={(0,1):Q(1),(1,2):Q(1),(2,0):Q(1),(0,3):Q(1,3),(3,0):Q(1,3)}
    if i%2: arcs.pop((2,0))
    tariffs=[]
    for v in range(len(R)):
        tariffs.append(tuple((Q(rng.randrange(5),3),Q(rng.randrange(5),rng.randrange(1,5)))
                             for _ in range(4)))
    exact=literal(R,S,arcs,tariffs)
    got=approximate(R,S,arcs,tariffs,Q(1,2))
    if exact is None: assert got is None
    else: assert exact<=got<=Q(3,2)*exact
    stats[0]+=1
    stats[1]+=exact is None
    stats[2]+=exact==0
    stats[3]+=exact is not None and exact>0
print("Scaled cases / infeasible / zero / positive:",stats)
