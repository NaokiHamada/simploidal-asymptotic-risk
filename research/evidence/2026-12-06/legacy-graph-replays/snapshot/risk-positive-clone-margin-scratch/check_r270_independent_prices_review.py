from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from directed_oracle import direct

cycles = [(0,1,2), (0,3,4)]
edges = [(a,b) for cyc in cycles for a,b in zip(cyc,(*cyc[1:],cyc[0]))]
priced_allowed = (1,3)


def affine_add(left,right):
    return tuple(a+b for a,b in zip(left,right))


def affine_mult(val, affine):
    return tuple(val*x for x in affine)


def affine_sum(values):
    return tuple(map(sum,zip((0,0,0),*values)))


def dot(form,p):
    return form[0]+form[1]*p[0]+form[2]*p[1]


def reconstruct(margins, caps, options, forms, point):
    q, upper, selected = {}, {}, {}
    for u,v in edges:
        y=dot(forms[u,v],point)
        q[u,v]=abs(y)/2
        upper[u,v]=min(caps[u,v]-y/2,caps[v,u]+y/2)
        if q[u,v]>upper[u,v]:
            return None
    for v,menu in options.items():
        incident=[e for e in edges if v in e]
        low=sum(q[e] for e in incident)
        high=sum(upper[e] for e in incident)
        m=sum(margins[v])/2
        eligible=[(price,d) for d,price in menu if low<=m and high>=m-d]
        if not eligible:
            return None
        fee,d=min(eligible)
        chosen=max(m-d,low)
        remaining=chosen-low
        for e in incident:
            x=min(remaining,upper[e]-q[e])
            q[e]+=x
            remaining-=x
        assert remaining==0
        selected[v]=fee,d
    rows, cols = [Q(0)]*5, [Q(0)]*5
    for u,v in edges:
        y=dot(forms[u,v],point)
        f,g=q[u,v]+y/2,q[u,v]-y/2
        assert 0<=f<=caps[u,v] and 0<=g<=caps[v,u]
        rows[u]+=f
        cols[v]+=f
        rows[v]+=g
        cols[u]+=g
    for v,(r,s) in enumerate(margins):
        diag=r-rows[v]
        available=selected[v][1] if v in selected else min(r,s)
        assert s-cols[v]==diag and 0<=diag<=available
    return sum(f for f,_ in selected.values())


def arrangement(margins, raw, options):
    delta=[r-s for r,s in margins]
    assert sum(delta)==0
    caps={e:min(raw[e],margins[e[0]][0],margins[e[1]][1])
          for u,v in edges for e in ((u,v),(v,u))}
    for v,(r,s) in enumerate(margins):
        if v not in options:
            assert sum(c for e,c in caps.items() if v in e)<=r+s
    axes, forms = [], {}
    for i,cyc in enumerate(cycles):
        offset=0
        low,high=None,None
        knots=set()
        for u,v in zip(cyc,(*cyc[1:],cyc[0])):
            forms[u,v]=(offset,int(i==0),int(i==1))
            a,b=-caps[v,u]-offset,caps[u,v]-offset
            low=a if low is None else max(low,a)
            high=b if high is None else min(high,b)
            knots.update((-offset,caps[u,v]-caps[v,u]-offset))
            offset+=delta[v]
        if low>high:
            return None
        knots=sorted({low,high}|{x for x in knots if low<x<high})
        axes.append(list(zip(knots,knots[1:])) if len(knots)>1 else [(low,high)])
    result=None
    for bounds in product(*axes):
        mid=tuple((a+b)/2 for a,b in bounds)
        constraints=[(-a,int(i==0),int(i==1)) for i,(a,b) in enumerate(bounds)]
        constraints += [(b,-int(i==0),-int(i==1)) for i,(a,b) in enumerate(bounds)]
        for v,menu in options.items():
            los, his = [], []
            for u,w in edges:
                if v not in (u,w):
                    continue
                y=forms[u,w]
                y_mid=dot(y,mid)
                los.append(affine_mult(Q(1,2) if y_mid>=0 else Q(-1,2),y))
                forwards=affine_add((caps[u,w],0,0),affine_mult(Q(-1,2),y))
                backwards=affine_add((caps[w,u],0,0),affine_mult(Q(1,2),y))
                his.append(min((forwards,backwards),key=lambda g:dot(g,mid)))
            mu=sum(margins[v])/2
            constraints.append(affine_add((mu,0,0),affine_mult(-1,affine_sum(los))))
            constraints.extend(affine_add((d-mu,0,0),affine_sum(his)) for d,fee in menu)
        for (r,a,b),(s,c,d) in combinations(constraints,2):
            det=a*d-b*c
            if det==0:
                continue
            x,y=Q(s*b-r*d,det),Q(r*c-s*a,det)
            if not all(lo<=val<=hi for (lo,hi),val in zip(bounds,(x,y))):
                continue
            fee=reconstruct(margins,caps,options,forms,(x,y))
            if fee is not None and (result is None or fee<result):
                result=fee
    return result


def exact(margins,caps,options):
    records=[]
    for levels in product(*(options[v] for v in options)):
        chosen=dict(zip(options,levels))
        data=[(r,s,chosen.get(i,(min(r,s),0))[0],0) for i,(r,s) in enumerate(margins)]
        if direct(data,caps,()):
            records.append(sum(c for d,c in levels))
    return min(records,default=None)


def balanced_cycle_caps():
    return {e:Q(1) for u,v in edges for e in ((u,v),(v,u))}


def examples():
    caps=balanced_cycle_caps()
    options={1:[(0,0)],3:[(0,0),(Q(1,2),Q(4,7))]}
    one=[(Q(8),Q(10)),(Q(1),Q(1)),(Q(6),Q(4)),
         (Q(3,2),Q(3,2)),(Q(6),Q(6))]
    two=[(Q(8),Q(12)),*one[1:-1],(Q(6),Q(4))]
    assert arrangement(one,caps,options)==exact(one,caps,options)==0
    assert arrangement(two,caps,options)==exact(two,caps,options)==Q(4,7)

    rng=Random(270)
    totals=[0,0,0]
    for it in range(324):
        caps={e:Q(rng.randrange(1,7),rng.randrange(1,5))
              for u,v in edges for e in ((u,v),(v,u))}
        rows,cols=[Q(0)]*5,[Q(0)]*5
        for (u,v),c in caps.items():
            x=rng.choice((Q(0),Q(1,2),Q(1)))*c
            rows[u]+=x
            cols[v]+=x
        subset=[0] if it>=260 else [v for v in priced_allowed if rng.randrange(3)]
        margins=[]
        for v,(r,s) in enumerate(zip(rows,cols)):
            d=Q(rng.randrange(3),rng.randrange(1,4)) if v in subset else Q(40)
            margins.append((r+d,s+d))
        options={u:[(Q(rng.randrange(5),rng.randrange(1,5)),Q(rng.randrange(6),rng.randrange(1,5)))
                    for _ in range(3)] for u in subset}
        answer=exact(margins,caps,options)
        assert arrangement(margins,caps,options)==answer, (margins,caps,options,answer)
        totals[0 if answer is None else 1 if answer==0 else 2]+=1
    print("324 exact rank-two cases (64 coupled-price junctions; infeasible/zero/positive):", totals,
          "plus forced segment and singleton with nonuniform rational fees")


if __name__=="__main__":
    examples()
