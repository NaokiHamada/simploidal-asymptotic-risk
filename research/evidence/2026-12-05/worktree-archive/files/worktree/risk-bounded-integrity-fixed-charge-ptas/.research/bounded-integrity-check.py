from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product
from collections import deque
from scipy.optimize import linprog

Q=F
Z=Q(0)

@dataclass
class Case:
    name: str
    margins: tuple
    columns: tuple
    free: dict
    offer: dict
    price: dict
    hubs: tuple
    groups: tuple
    symmetric: bool=True

def mask(values):
    return [frozenset(a for a,on in zip(values,bits) if on) for bits in product((0,1),repeat=len(values))]

def diag(case,v,opened):
    return case.free.get(v,Z)+(case.offer.get(v,Z) if v in opened else Z)

def solve_unique(a,b,n):
    mat=[list(map(Q,row))+[Q(rhs)] for row,rhs in zip(a,b)]
    k=0
    for j in range(n):
        piv=next((i for i in range(k,len(mat)) if mat[i][j]), None)
        if piv is None:
            return None
        mat[k],mat[piv]=mat[piv],mat[k]
        p=mat[k][j]
        mat[k]=[x/p for x in mat[k]]
        for i in range(len(mat)):
            if i!=k and (p:=mat[i][j]):
                mat[i]=[x-p*y for x,y in zip(mat[i],mat[k])]
        k+=1
    if any(row[-1] for row in mat[k:]):
        return None
    return tuple(row[-1] for row in mat[:k])

def vertices(a,b,upper):
    n=len(upper)
    result=set()
    for k in range(min(len(a),n)+1):
        for free_ids in combinations(range(n),k):
            fixed=[i for i in range(n) if i not in free_ids]
            sliced=[[row[i] for i in free_ids] for row in a]
            for values in product(*[tuple({Z,upper[i]}) for i in fixed]):
                rhs=[z-sum(row[i]*t for i,t in zip(fixed,values)) for row,z in zip(a,b)]
                w=solve_unique(sliced,rhs,k)
                if w is None or any(not Z<=t<=upper[i] for i,t in zip(free_ids,w)):
                    continue
                x=[Z]*n
                for i,t in zip((*fixed,*free_ids),(*values,*w)):
                    x[i]=t
                result.add(tuple(x))
    return result

def dot(x,y):
    return sum((u*v for u,v in zip(x,y)),Z)

def infinity_cap(case,p,q,cap):
    bounds=(case.margins[p],case.columns[q]) if cap is None else (case.margins[p],case.columns[q],cap)
    return min(bounds)

def exact_transport(case,opened):
    n=len(case.margins)
    source,sink=2*n,2*n+1
    mat=[{} for _ in range(2*n+2)]
    def insert(i,j,val):
        mat[i][j]=mat[i].get(j,Z)+val
        mat[j].setdefault(i,Z)
    for i,(a,b) in enumerate(zip(case.margins,case.columns)):
        insert(source,i,a)
        insert(n+i,sink,b)
        insert(i,n+i,diag(case,i,opened))
    for _,arcs in case.groups:
        for u,v,c in arcs:
            insert(u,n+v,infinity_cap(case,u,v,c))
            if case.symmetric:
                insert(v,n+u,infinity_cap(case,v,u,c))
    value=Z
    while True:
        p={source:None}
        queue=deque([source])
        while queue and sink not in p:
            u=queue.popleft()
            for v,k in mat[u].items():
                if k>0 and v not in p:
                    p[v]=u
                    queue.append(v)
        if sink not in p:
            return value==sum(case.margins)==sum(case.columns)
        stem=[]
        v=sink
        while v!=source:
            u=p[v]
            stem.append((u,v))
            v=u
        delta=min(mat[u][v] for u,v in stem)
        for u,v in stem:
            mat[u][v]-=delta
            mat[v][u]+=delta
        value+=delta

def true_optimum(case):
    free_set={i for i in case.offer if not case.price.get(i,0)}
    paid=[i for i in case.offer if case.price.get(i,0)]
    return min((sum(case.price[i] for i in mode) for mode in mask(paid)
               if exact_transport(case,mode|free_set)),default=None)

def endpoints(case,edges,v,sense):
    if case.symmetric:
        return tuple(int(v in (p,q)) for p,q,_ in edges)
    return tuple(int(v==(p,q)[sense]) for p,q,_ in edges)

def make_blocks(case,hub_open,preopen_zero):
    output=[]
    indexed=[(v,s) for v in case.hubs for s in range(1 if case.symmetric else 2)]
    for internal,arcs in case.groups:
        eligible=[v for v in internal if case.offer.get(v,0)]
        essential=[v for v in eligible if preopen_zero and not case.price.get(v,0)]
        selections=mask([v for v in eligible if v not in essential])
        block=[]
        for S in selections:
            S=S|set(essential)
            edges=arcs+tuple((v,v,diag(case,v,S)) for v in internal)
            A=[endpoints(case,edges,v,s) for v in internal for s in range(1 if case.symmetric else 2)]
            b=[(case.margins,case.columns)[s][v] for v in internal for s in range(1 if case.symmetric else 2)]
            cap=tuple(infinity_cap(case,p,q,c) for p,q,c in edges)
            port=tuple(endpoints(case,edges,v,s) for v,s in indexed)
            block.append((frozenset(S),sum(case.price.get(v,Z) for v in S),A,b,cap,port,edges))
        output.append(block)
    for v in case.hubs:
        D=infinity_cap(case,v,v,diag(case,v,hub_open))
        edges=((v,v,D),)
        port=tuple(endpoints(case,edges,w,s) for w,s in indexed)
        output.append([(frozenset(),Z,[],[],(D,),port,edges)])
    target=tuple((case.margins,case.columns)[s][v] for v,s in indexed)
    return output,target

certificate_counts={'optimal':0,'infeasible':0}
def infeasible_certificate(eq,beq,ineq,bineq):
    rows=tuple(eq)+tuple(ineq)
    rhs=tuple(beq)+tuple(bineq)
    inequality=list(map(list,zip(*rows)))
    ray=linprog([0]*len(rows),A_eq=[rhs],b_eq=[1],
        A_ub=inequality,b_ub=[0]*len(inequality),
        bounds=[(None,None)]*len(eq)+[(None,0)]*len(ineq),method='highs-ds')
    assert ray.success,ray.message
    y=tuple(Q(float(v)).limit_denominator(10**8) for v in ray.x)
    assert all(v<=0 for v in y[len(eq):])
    assert dot(rhs,y)==1 and all(dot(row,y)<=0 for row in inequality)
    certificate_counts['infeasible']+=1

def lp(cost,eq,beq,ineq=(),bineq=()):
    if not cost:
        if any(beq) or any(v<0 for v in bineq):
            certificate_counts['infeasible']+=1
            return None
        certificate_counts['optimal']+=1
        return (),Z
    solve=linprog(cost,A_eq=eq or None,b_eq=beq or None,A_ub=ineq or None,b_ub=bineq or None,method='highs-ds')
    if solve.status==2:
        infeasible_certificate(eq,beq,ineq,bineq)
        return None
    assert solve.success,solve.message
    exact=lambda x: Q(float(x)).limit_denominator(10**8)
    x=tuple(map(exact,solve.x))
    dual_eq=tuple(map(exact,solve.eqlin.marginals))
    dual_ub=tuple(map(exact,solve.ineqlin.marginals))
    assert all(v>=0 for v in x)
    assert all(dot(row,x)==b for row,b in zip(eq,beq))
    assert all(dot(row,x)<=b for row,b in zip(ineq,bineq))
    assert all(v<=0 for v in dual_ub)
    for j,c in enumerate(cost):
        assert dot([row[j] for row in eq],dual_eq)+dot([row[j] for row in ineq],dual_ub)<=c
    value=dot(cost,x)
    assert value==dot(beq,dual_eq)+dot(bineq,dual_ub)
    certificate_counts['optimal']+=1
    return x,value

def column_lp(blocks,target):
    records=[]
    for i,block in enumerate(blocks):
        for S,c,A,b,upper,port,edges in block:
            for x in sorted(vertices(A,b,upper)):
                records.append((i,S,c,x,port,edges))
    eq=[[int(i==j) for i,S,c,x,port,e in records] for j in range(len(blocks))]
    eq+=[[dot(x,port[j]) for i,S,c,x,port,e in records] for j in range(len(target))]
    out=lp([r[2] for r in records],eq,[1]*len(blocks)+list(target))
    if out is None:
        return None
    values,value=out
    groups=[[] for _ in blocks]
    for (i,S,c,x,port,e), lam in zip(records,values):
        if lam:
            groups[i].append((S,c,lam,x,port,e))
    return groups,value,len(records)

def compact_lp(blocks,target):
    cost=[]
    records=[]
    for i,block in enumerate(blocks):
        for S,c,A,b,upper,port,edges in block:
            j=len(cost)
            cost.extend([c]+[Z]*len(upper))
            records.append((i,j,S,c,A,b,upper,port,edges))
    n=len(cost)
    zeros=lambda: [Z]*n
    eq=[zeros() for _ in range(len(blocks)+len(target))]
    beq=[1]*len(blocks)+list(target)
    ineq=[]
    for i,j,S,c,A,b,upper,port,edges in records:
        eq[i][j]=1
        for row,p in zip(eq[len(blocks):],port):
            row[j+1:j+1+len(p)]=p
        for row,rhs in zip(A,b):
            d=zeros()
            d[j]=-rhs
            d[j+1:j+1+len(row)]=row
            eq.append(d)
            beq.append(Z)
        for k,u in enumerate(upper):
            d=zeros()
            d[j]=-u
            d[j+k+1]=1
            ineq.append(d)
    out=lp(cost,eq,beq,ineq,[Z]*len(ineq))
    if out is None:
        return None
    vals,value=out
    groups=[[] for _ in blocks]
    for i,j,S,c,A,b,upper,port,edges in records:
        if (lam:=vals[j]):
            groups[i].append((S,c,lam,tuple(t/lam for t in vals[j+1:j+1+len(upper)]),port,edges))
    return groups,value,n

def rounded(case,groups,hub_open,target,value):
    assert all(group for group in groups)
    openings=set(hub_open)
    hub_ports=[Z]*len(target)
    load={}
    fee=Z
    for group in groups:
        assert sum(r[2] for r in group)==1
        for S,c,l,x,port,edge in group:
            openings.update(S)
            fee+=l*c
            for i,row in enumerate(port):
                hub_ports[i]+=l*dot(row,x)
            for (u,v,cap),w in zip(edge,x):
                load[u,v]=load.get((u,v),Z)+l*w
                if case.symmetric and u!=v:
                    load[v,u]=load.get((v,u),Z)+l*w
    assert fee==value and tuple(hub_ports)==target
    assert all(value>=0 for value in load.values())
    for i in range(len(case.margins)):
        assert sum(v for (j,k),v in load.items() if j==i)==case.margins[i]
        assert sum(v for (j,k),v in load.items() if k==i)==case.columns[i]
        assert load.get((i,i),Z)<=diag(case,i,openings)
    for _,edges in case.groups:
        for u,v,c in edges:
            assert load.get((u,v),Z)<=infinity_cap(case,u,v,c)
            if case.symmetric:
                assert load.get((v,u),Z)<=infinity_cap(case,v,u,c)
    assert exact_transport(case,openings)
    return sum((case.price.get(i,Z) for i in openings),Z)

def test_case(case,compare_column=True,epsilon=None):
    opt=true_optimum(case)
    cert=[]
    approx=[]
    for opened in mask([v for v in case.hubs if case.offer.get(v,0)]):
        compact_blocks,target=make_blocks(case,opened,True)
        tests=[compact_lp(compact_blocks,target)]
        if compare_column:
            blocks,_=make_blocks(case,opened,False)
            tests.append(column_lp(blocks,target))
        cap=[None if t is None else t[1] for t in tests]
        assert all(v==cap[0] for v in cap), (case.name,cap)
        if cap[0] is None:
            continue
        h=len(case.hubs)
        rho=h if case.symmetric else max(0,2*h-1)
        base=sum((case.price.get(i,Z) for i in opened),Z)
        for groups,lc,vars_n in tests:
            excess=sum(len(g)-1 for g in groups)
            assert excess<=rho,(case.name,excess,rho)
            got=rounded(case,groups,opened,target,lc)
            assert opt<=got
            cert.append((lc+base,got,excess,vars_n))
        if epsilon is not None:
            mode_items=[(i,k) for i,g in enumerate(compact_blocks) for k,x in enumerate(g) if x[1]]
            threshold_candidates={Z}|{compact_blocks[i][k][1] for i,k in mode_items}
            candidates=[]
            for tau in sorted(threshold_candidates):
                for size in range(min(len(compact_blocks),int(rho/epsilon))+1):
                    for sel in combinations(range(len(compact_blocks)),size):
                        for modes in product(*[range(len(compact_blocks[i])) for i in sel]):
                            fixed=dict(zip(sel,modes))
                            blocks_attempt=[
                                [b[fixed[i]]] if i in fixed else [mode for mode in b if mode[1]<=tau]
                                for i,b in enumerate(compact_blocks)]
                            if not all(blocks_attempt):
                                continue
                            result=compact_lp(blocks_attempt,target)
                            if result is not None:
                                groups2,lc2,_=result
                                rounded_fee=rounded(case,groups2,opened,target,lc2)
                                assert rounded_fee<=lc2+base+rho*tau
                                candidates.append(rounded_fee)
            approx.extend(candidates)
    if opt is None:
        assert not cert
    else:
        assert cert and min(z[0] for z in cert)<=opt<=min(z[1] for z in cert)
        if epsilon is not None:
            assert opt<=min(approx)<=(1+epsilon)*opt
    return opt,cert,(None if not approx else min(approx))

def q(*numbers):
    return tuple(Q(x) for x in numbers)

def examples():
    interiors=[(2+3*i,3+3*i,4+3*i) for i in range(3)]
    offers=dict.fromkeys((v for a,b,c in interiors for v in (a,c)),Q(4))
    yield Case('parallel band split',q(3,3,*((4,2,4)*3)),q(3,3,*((4,2,4)*3)),{},offers,
        dict.fromkeys(offers,Q(1)),(0,1),tuple(((a,b,c),((0,a,2),(a,b,2),(b,c,2),(c,1,2))) for a,b,c in interiors))
    yield Case('branched nonpath with shared hubs',q('4/3',2,2,2,2,2,1),q('4/3',2,2,2,2,2,1),{6:Q(1)},
        {5:Q(1)},{5:Q('3/7')},(0,1),(
          ((2,3,4,5),((2,3,None),(2,4,None),(2,5,1),(0,3,2),(1,4,None),(0,5,None))),
          ((6,),((0,6,None),(1,6,None)))))
    yield Case('near-zero fee and finite plus unlimited caps',q('3/2',1,1),q('3/2',1,1),{}, {1:Q(1),2:Q(1)},
        {1:Q('1/100003'),2:Q(3)},(0,),(((1,),((0,1,None),)),((2,),((0,2,1),))))
    yield Case('exact zero with zero-cost opening',q('1/2',1,0),q('1/2',1,0),{}, {1:Q(1)},
        {1:Z},(0,),(((1,),((0,1,None),)),((2,),())))
    yield Case('finite bottleneck and positive closed singleton',q(1,1,1),q(1,1,1),{}, {},{},(0,),
        (((1,),((0,1,Q('1/2')),)),((2,),())))
    yield Case('zero hubs including isolated site',q(1,1,1),q(1,1,1),{}, {2:Q(1)}, {2:Q('2/3')},(),
        (((0,1),((0,1,None),)),((2,),())))
    yield Case('a returning component and a hub-only edge',q(2,2,1,1),q(2,2,1,1),{}, {1:Q(2),2:Q(1)},
        {1:Q('1/2'),2:Q(2)},(0,1),(
            ((2,3),((0,2,None),(2,3,None),(3,0,1))),((),((0,1,None),))))
    yield Case('asymmetric directed path groups',q(1,1,1,1,1),q(1,1,1,1,1),{}, {0:Q(1),4:Q(1)}, {0:Q(1),4:Z},
        (0,1),(((2,3),((0,2,None),(2,3,Q(1)),(3,1,None))),((4,),((1,4,None),(4,0,Q(1))))),False)
    yield Case('asymmetric unequal clone margins',q('3/2','1/2',1),q('1/2',1,'3/2'),{}, {},{},(0,1),
        (((2,),((0,2,None),(2,1,1),(1,2,Q('1/2')))),((),((0,1,Q('1/2')),(1,0,1)))),False)
    yield Case('directed sharp rank three',q(3,3,2),q(3,3,2),{0:Q(3)}, {},{},(0,1),
        (((),((0,1,None),)),((),((1,0,None),)),((2,),((1,2,None),(2,1,None)))),False)
    yield Case('directed sharp rank with three mixed modes',q(2,2,2,2,2,1),q(2,2,2,2,2,1),{},
        dict.fromkeys((2,3,4),Q(2)),dict.fromkeys((2,3,4),Q(1)),(0,1),
        (((2,),((0,2,None),(2,1,None))),((3,),((1,3,None),(3,0,None))),
          ((4,),((0,4,None),(4,0,None))),((5,),((1,5,None),(5,1,None)))),False)
    n=23
    yield Case('many free sites in one unbounded component',q(1,*([1]*(n-1))),q(1,*([1]*(n-1))),{},
        dict.fromkeys(range(2,n),Q(1)),{2:Q('1/100003')},(0,),
        (((1,),((0,1,None),)),(tuple(range(2,n)),((0,2,None),(2,3,Q('1/2')))+tuple((v,v+1,None) for v in range(3,n-1)))))

if __name__=='__main__':
    expected=q(4,'3/7','1/100003',0,0,'2/3',0,0,0,0,3,'1/100003')
    for i,case in enumerate(examples()):
        opt, results, approx=test_case(case,compare_column=not case.name.startswith('many'),
            epsilon=Q(1,2) if case.name in {'parallel band split','near-zero fee and finite plus unlimited caps','exact zero with zero-cost opening'} else None)
        assert opt==(None if i==4 else expected[i]),(case.name,opt)
        print(case.name,opt,results,'ptas',approx,flush=True)
        if case.name=='parallel band split':
            assert results[0][:3]==(3,4,1) and results[1][:3]==(3,4,1),results
        if case.name=='directed sharp rank with three mixed modes':
            assert results[0][:3]==(Q('3/2'),3,3) and results[1][:3]==(Q('3/2'),3,3),results
        if case.name=='directed sharp rank three':
            assert results[1][2]==3,results


    p=Q(1,2**120)
    near_zero=next(case for case in examples() if case.name.startswith('near-zero'))
    near_zero.price[1]=p
    assert true_optimum(near_zero)==p
    blocks,target=make_blocks(near_zero,(),False)
    for block in blocks[:2]:
        for S,c,A,b,upper,port,e in block:
            assert all(c>=p*(1-dot(x,port[0])) for x in vertices(A,b,upper))
    groups=[
        [(frozenset(),Z,Q('1/2'),q(1,0),blocks[0][0][5],blocks[0][0][6]),
         (frozenset({1}),p,Q('1/2'),q(0,1),blocks[0][1][5],blocks[0][1][6])],
        [(frozenset(),Z,Q(1),q(1,0),blocks[1][0][5],blocks[1][0][6])],
        [(frozenset(),Z,Q(1),q(0),blocks[2][0][5],blocks[2][0][6])],
    ]
    assert p*(2-target[0])==p/2
    assert rounded(near_zero,groups,(),target,p/2)==p
    print('analytic 120-bit fee certificate',p/2,p,flush=True)
    print('exact LP certificates',certificate_counts,flush=True)
