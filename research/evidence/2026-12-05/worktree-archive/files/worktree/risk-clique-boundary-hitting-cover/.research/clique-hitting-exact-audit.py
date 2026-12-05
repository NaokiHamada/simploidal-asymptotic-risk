from contextlib import ExitStack
from fractions import Fraction
from itertools import combinations, product
from random import Random
from unittest.mock import patch
import sys

from torch_bsf import BezierSpace, SimploidalSet, sampling
from torch_bsf import _robust_bipartite_budget as budget
from torch_bsf import _robust_two_terminal_cover as terminal

old=terminal._certified_port_hits

def minimal_masks(port_sets, trial):
    trial(len(port_sets))
    unique=dict.fromkeys(port_sets)
    minimal=[]
    for ports in unique:
        trial(1)
        subset=(ports-1)&ports
        while subset:
            trial(1)
            if subset in unique:
                break
            subset=(subset-1)&ports
        else:
            minimal.append(ports)
    return minimal

def packing(masks,trial):
    used=lower=0
    trial(len(masks))
    for ports in masks:
        if not ports&used:
            used|=ports
            lower+=1
    return lower

def certify(masks,trial):
    lower=packing(masks,trial)
    selected=0
    while masks and selected.bit_count()<lower:
        counts={}
        for ports in masks:
            while ports:
                trial(1)
                bit=ports&-ports
                counts[bit]=counts.get(bit,0)+1
                ports^=bit
        trial(len(counts)+len(masks))
        best=max(counts,key=lambda bit:(counts[bit],-bit))
        selected|=best
        masks=[p for p in masks if not p&best]
    return None if masks else selected

def split(masks,trial):
    # Each scan either removes at least one pending mask or ends a component.
    # There are at most m scans across all groups after charging the seeds.
    m=len(masks)
    quote=2*m*m+3*m
    if trial.remaining<quote:
        return None
    trial(m)
    pending=masks.copy()
    groups=[]
    for _ in range(m):
        if not pending:
            break
        trial(1)
        union=pending.pop()
        group=[union]
        while pending:
            trial(1+2*len(pending))
            outside=[]
            for edge in pending:
                if edge&union:
                    group.append(edge)
                    union|=edge
                else:
                    outside.append(edge)
            if len(outside)==len(pending):
                break
            pending=outside
        groups.append(group)
    return groups

def cap_search(m,r,k):
    if not k:
        return 1
    if k==1:
        return m+1
    return 1+r*(m+1+cap_search(m,r,k-1))

def decision(masks,k,trial):
    if not masks:
        trial(1)
        return 0
    if k==0:
        trial(1)
        return None
    if k==1:
        trial(1+len(masks))
        common=masks[0]
        for edge in masks:
            common &= edge
        return (common & -common) or None
    trial(1)
    pivot=masks[0]
    while pivot:
        bit=pivot&-pivot
        pivot^=bit
        trial(1+len(masks))
        rest=[edge for edge in masks if not edge&bit]
        got=decision(rest,k-1,trial)
        if got is not None:
            return bit|got
    return None

def exact_hits(masks,trial):
    groups=split(masks,trial)
    if groups is None:
        return None
    bracket=[]
    quote=0
    for group in groups:
        lower=packing(group,trial)
        remain=group
        incumbent=0
        while remain:
            trial(1+len(remain))
            bit=remain[0]&-remain[0]
            incumbent|=bit
            remain=[edge for edge in remain if not edge&bit]
        m=len(group)
        upper=incumbent.bit_count()
        # Rank scan and a complete recurrence table, including group bookkeeping.
        trial(m+2*upper+1)
        r=max(edge.bit_count() for edge in group)
        q=[1,m+1]
        for k in range(2,upper):
            q.append(1+r*(m+1+q[-1]))
        quote+=sum(1+q[k] for k in range(lower,upper))
        bracket.append((group,lower,upper,incumbent))
    if quote>trial.remaining:
        return None
    selected=0
    for group,lower,upper,incumbent in bracket:
        for k in range(lower,upper):
            trial(1)
            witness=decision(group,k,trial)
            if witness is not None:
                incumbent=witness
                break
        selected|=incumbent
    return selected

def extension(port_sets,trial):
    masks=minimal_masks(port_sets,trial)
    hit=certify(masks,trial)
    if hit is not None:
        return hit
    return exact_hits(masks,trial)

def bitmask(values):
    return sum(1<<i for i in values)

def brute(masks):
    vertices=sorted(i for i in range(max(masks,default=0).bit_length()) if any(m>>i & 1 for m in masks))
    for width in range(len(vertices)+1):
        for picked in combinations(vertices,width):
            selected=bitmask(picked)
            if all(selected&mask for mask in masks):
                return selected
    raise AssertionError('no witness')

def graph(shore=14,which='both'):
    size=2*shore
    edges=list(product(range(shore),range(shore,size)))
    hyper=[[],[]]
    left_gap={0:(1,2,3),3:(1,4,5),6:(2,4,5)}
    right_gap={1:(2,3,4),4:(2,5,6),7:(3,5,6)}
    if which=='cycle':
        left_gap={3*j:(j,(j+1)%5,j) for j in range(5)}
        right_gap={3*j+1:(j,(j+1)%5,j) for j in range(5)}
    for offset in range(shore):
        for width in (3,4):
            v=range(size,size+width)
            ports=tuple((offset+j)%shore+shore*(offset%3 if offset%3<2 else j%2) for j in range(width))
            chosen=(left_gap.get(offset) if which in ('left','both','cycle') else None)
            shift=0
            if chosen is None and which in ('right','both','cycle'):
                chosen=right_gap.get(offset)
                shift=shore
            if chosen is not None:
                ports=tuple(shift+z for z in chosen)
                if width==4:
                    ports+=ports[:1]
            if all(u<shore for u in ports):
                hyper[0].append(bitmask(set(ports)))
            elif all(u>=shore for u in ports):
                hyper[1].append(bitmask(set(ports)))
            edges.extend(combinations(v,2))
            edges.extend(zip(ports,v))
            size+=width
    cover=size-2*shore-2*shore+shore+min(brute(hyper[0]).bit_count(),brute(hyper[1]).bit_count())
    return size,edges,cover,hyper

def classification(shore,which,seed=None):
    size,edges,cover,_=graph(shore,which)
    if seed is not None:
        labels=list(range(size))
        Random(seed).shuffle(labels)
        edges=[(labels[a],labels[b]) for a,b in edges]
    neighbors=budget._adjacency(edges)
    out=[]
    for candidate in (old,extension):
        meter=budget._ProportionalCutWork(4*len(edges))
        with patch.object(terminal,'_certified_port_hits',candidate):
            try:
                plan=terminal._plan_two_terminal_cover(neighbors,meter)
            except budget._RobustSpecializationUnavailable:
                plan=None
        if plan is not None:
            got=terminal._solve_clique_boundary_cover(plan)
            assert len(got)==cover and all(a in got or b in got for a,b in edges)
        out.append((plan is not None,meter.remaining))
    return out

def public(shore,which,seed=None):
    n,edges,cover,hyper=graph(shore,which)
    labels=list(range(n))
    if seed is not None:
        Random(seed).shuffle(labels)
    domain=SimploidalSet()
    blocks=[[domain.add_vertex() for _ in range(8)] for _ in range(n)]
    space=BezierSpace.on_set(domain,degree=1)
    charts=[dict.fromkeys(blocks[labels[i]]+blocks[labels[j]],1) for i,j in edges]
    target=1-Fraction(3,32)
    original=budget._try_two_terminal_tight_cover
    for cap in (n+cover,n+cover-1):
        for new in (False,True):
            log=[]
            def observed(adj,e,w):
                before=w.remaining
                res=original(adj,e,w)
                log.append((before,w.remaining,None if res is None else len(res)))
                return res
            with ExitStack() as stack:
                stack.enter_context(patch.object(budget,'_try_two_terminal_tight_cover',observed))
                if new:
                    stack.enter_context(patch.object(terminal,'_certified_port_hits',extension))
                try:
                    result=sampling.minimum_robust_skeleton_risk_counts(space,target,charts,max_additional_rows=cap)
                except (ValueError,ArithmeticError) as e:
                    status=(type(e).__name__,str(e))
                else:
                    status=sum(result.values())
                    assert status==9*n+cover and cap==n+cover
                    assert all(sum(Fraction(1,16*result[space.cell_id(v)]) for v in chart)<=target for chart in charts)
                print('public',shore,which,seed,n,len(edges),cap,new,status,log,flush=True)

def tiny():
    no_common=[[0,1,2],[0,3,4],[1,3,5]]
    poor_greedy=[[0,1],[0,2],[1,3],[2,4]]
    # The third fixture uses genuine rank-four sets and a packing gap.
    rank4=[[0,1,2,3],[0,4,5,6],[1,4,6,7]]
    rank4_depth_two=list(combinations(range(6),4))
    fixtures=(('triangle-packing-gap',no_common),('greedy-order-gap',poor_greedy),
               ('rank-four-gap',rank4),('full-rank-four-depth-two',rank4_depth_two))
    for name,edges in fixtures:
        masks=list(map(bitmask,edges))
        meter=budget._ProportionalCutWork(100_000)
        current=old(masks,meter)
        later=extension(masks,meter)
        assert later is not None and brute(masks).bit_count()==later.bit_count()
        print('tiny',name,None if current is None else current.bit_count(),later.bit_count(),100_000-meter.remaining,flush=True)
    rng=Random(21670)
    found=0
    for rep in range(600):
        n=rng.randrange(1,11)
        masks=[bitmask(rng.sample(range(n),rng.randrange(1,min(n,4)+1))) for _ in range(rng.randrange(1,18))]
        truths=brute(masks)
        meter=budget._ProportionalCutWork(10**8)
        witness=extension(masks,meter)
        assert witness is not None and witness.bit_count()==truths.bit_count() and all(witness&h for h in masks)
        if old(masks,budget._ProportionalCutWork(100000)) is None:
            found+=1
        for k in range(min(n,4)):
            quote=cap_search(len(masks),max(h.bit_count() for h in masks),k)
            w=budget._ProportionalCutWork(quote)
            opt=decision(masks,k,w)
            assert (opt is not None)==(truths.bit_count()<=k)
            if opt is not None:
                assert opt.bit_count()<=k and all(opt&mask for mask in masks)
    print('600 exact comparisons, certificate misses',found,flush=True)

def route_guards():
    for name in ('none','both','cycle'):
        for seed in range(100):
            expectations=classification(14,name,seed)
            if name=='none':
                assert expectations[0]==expectations[1]
            else:
                assert expectations[0][0] is False and expectations[1][0] is True,(name,seed,expectations)
        print('recognition parity 100 labels',name,flush=True)
    for name in ('both','cycle'):
        n,edges,size,_=graph(14,name)
        neighbors=budget._adjacency(edges)
        recognized=4*len(edges)
        def plan(limit):
            meter=budget._ProportionalCutWork(limit)
            try:
                opt=terminal._plan_two_terminal_cover(neighbors,meter)
            except budget._RobustSpecializationUnavailable:
                opt=None
            return opt,meter.remaining
        with patch.object(terminal,'_certified_port_hits',extension):
            target,left=plan(recognized)
            assert target is not None
            work=recognized-left+12*(n+len(edges))
            for allowance in (work+52,work+53):
                w=budget._ProportionalCutWork(allowance)
                w.reconstruction_fixed_work=53
                got=budget._try_two_terminal_tight_cover(neighbors,len(edges),w)
                if allowance==work+52:
                    assert got is None and w.remaining==allowance
                else:
                    assert len(got)==size and w.remaining==53
                    assert all(i in got or j in got for i,j in edges)
            cutoff=next(i for i in range(recognized-left,recognized+1) if plan(i)[0] is not None)
            assert plan(cutoff-1)[0] is None and plan(cutoff)[0] is not None
            print('budget',name,'recognition paid',recognized-left,'recognition capacity threshold',cutoff,
                'solver with reserve',work+53,flush=True)

if __name__=='__main__':
    if len(sys.argv)>1:
        public(int(sys.argv[1]),sys.argv[2],None if len(sys.argv)<4 else int(sys.argv[3]))
    else:
        tiny()
        route_guards()
        for s in (14,):
            for mode in ('none','left','right','both','cycle'):
                print('classification',s,mode,classification(s,mode),flush=True)

