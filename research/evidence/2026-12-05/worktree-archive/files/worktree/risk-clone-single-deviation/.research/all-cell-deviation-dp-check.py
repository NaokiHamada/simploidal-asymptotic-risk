from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

api=run_path(str(Path(__file__).with_name('single-deviation-check.py')))
baseline,direct_opt,verify,fee_at=(api[k] for k in ('baseline','direct_opt','verify','fee_at'))

def tree_dp(row,col,modes,bags,links):
    original=modes
    fixed={e:0 for e,ls in modes.items() if not any(c for c,p in ls)}
    constant=sum(fee_at(modes[e],0) for e in fixed)
    modes={e:p for e,p in modes.items() if e not in fixed}
    x0,S0,_=baseline(row,col,modes)
    if x0 is None:
        return None
    owners=[[] for _ in bags]
    for u,v in sorted({tuple(sorted(e)) for e in modes if e[0]!=e[1]}):
        owner=next(i for i,b in enumerate(bags) if u in b and v in b)
        owners[owner].append((u,v))
    adj=[[] for _ in bags]
    for i,j in links:
        adj[i].append(j)
        adj[j].append(i)
    def keep(tab,key,p,w):
        if key not in tab or p<tab[key][0]:
            tab[key]=(p,w)
    def switch(tab,old,new):
        result={}
        for key,(price,loads) in tab.items():
            amounts=dict(zip(old,key))
            w=loads.copy()
            for v in set(old)-set(new):
                out,inc=amounts[v]
                if out!=inc:
                    break
                e=v,v
                diag=x0.get(e,0)-out
                fee=fee_at(modes.get(e,((0,0),)),diag) if diag>=0 else None
                if fee is None:
                    break
                price+=fee
                if e in modes:
                    w[e]=diag
            else:
                keep(result,tuple(amounts.get(v,(0,0)) for v in new),price,w)
        return result
    def walk(i,p):
        bag=bags[i]
        U={((0,0),)*len(bag):(0,{})}
        for j in adj[i]:
            if j==p:
                continue
            V=switch(walk(j,i),bags[j],bag)
            joined={}
            for k,(fee,x) in U.items():
                for l,(other,y) in V.items():
                    state=tuple((a+c,b+d) for (a,b),(c,d) in zip(k,l))
                    if all(abs(z)<=S0 for x_pair in state for z in x_pair):
                        assert not x.keys()&y.keys()
                        keep(joined,state,fee+other,x|y)
            U=joined
        for u,v in owners[i]:
            e,f=(u,v),(v,u)
            ea,fb=x0.get(e,0),x0.get(f,0)
            prices=[]
            for cell,d in ((e,ea),(f,fb)):
                vals=[]
                for delta in range(-S0,S0+1):
                    phi=fee_at(modes.get(cell,((0,0),)),d+delta) if d+delta>=0 else None
                    if phi is not None:
                        vals.append((delta,phi))
                prices.append(vals)
            upd={}
            iu,iv=bag.index(u),bag.index(v)
            for key,(price,loads) in U.items():
                a,b=key[iu]
                c,d=key[iv]
                for (x,cx),(y,cy) in product(*prices):
                    state=list(key)
                    state[iu]=(a+x,b+y)
                    state[iv]=(c+y,d+x)
                    if all(abs(z)<=S0 for place in state for z in place):
                        out=loads.copy()
                        for cell,val in ((e,ea+x),(f,fb+y)):
                            if cell in modes:
                                out[cell]=val
                        keep(upd,tuple(state),price+cx+cy,out)
            U=upd
        return U
    value=switch(walk(0,None),bags[0],())
    assert () in value
    answer,w=value[()]
    assert answer+constant==verify(row,col,original,w|fixed)
    return answer+constant,S0

if __name__=='__main__':
    forced={(0,0):((0,0),(2,0)),(0,1):((0,Q(1,2)),(0,Q(3,4)))}
    assert tree_dp((2,0),(2,0),forced,((0,),(1,)),((0,1),))==(Q(1,2),2)
    assert direct_opt((2,0),(2,0),forced)==Q(1,2)
    print('mandatory positive fee on a zero-capacity cell outside width-zero support passed')
    rng=Random(428615)
    stats=[0,0,0,0]
    links=((0,1),(0,2))
    bags=((2,), (0,1,2),(2,3))
    support={(a,b) for bag in bags for a,b in product(bag,repeat=2)}
    for rep in range(110):
        modes={}
        row=[0]*4
        col=[0]*4
        for a,b in sorted(support):
            if rng.randrange(4)==0:
                continue
            base=rng.randrange(2)
            pairs=tuple((base+i,Q(rng.randrange(8),rng.randrange(1,6))) for i in range(rng.randrange(1,3)))
            modes[a,b]=pairs
            units=rng.randrange(max(c for c,p in pairs)+1)
            row[a]+=units
            col[b]+=units
        if rep%17==0:
            row[0]+=1
        ans=tree_dp(row,col,modes,bags,links)
        assert (ans[0] if ans is not None else None)==direct_opt(row,col,modes)
        stats[0]+=1
        if ans is not None:
            stats[1]+=1
            stats[2]+=ans[1]>1
            stats[3]=max(stats[3],ans[1])
    print('width-two all-cell cases / feasible / radius above one / maximum radius',stats)

