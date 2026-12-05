from pathlib import Path
p=Path('.research/one-hub-symmetric-check.py')
s=p.read_text()
i=s.index('\ndef intersect(')
f=r"""
cut_checks=0
def cut_endpoints(case,component,opened):
    # Independently intersect all doubled s-t cut bounds on the shared hub load.
    nodes=(0,*component)
    vertices=set(nodes)
    cap={(v,v):diag(case,v,opened) for v in component}
    for u,v,c in case.edges:
        if u in vertices and v in vertices:
            cap[u,v]=cap[v,u]=min(case.r[u],case.r[v]) if c is None else min(c,case.r[u],case.r[v])
    lo,hi=Z,case.r[0]
    cuts=masks(nodes)
    pairs=tuple(cuts)
    for I in pairs:
        for J in pairs:
            a=sum((case.r[v] for v in I if v),Z)-sum((case.r[v] for v in J if v),Z)
            rhs=sum((amount for (u,v),amount in cap.items() if u in I and v not in J),Z)-a
            coeff=int(0 in I)-int(0 in J)
            if coeff==0:
                if rhs<0:
                    return None
            elif coeff==1:
                hi=min(hi,rhs)
            else:
                lo=max(lo,-rhs)
            if lo>hi:
                return None
    return lo,hi
"""
s=s[:i]+"\n"+f+s[i:]
s=s.replace("        self.case=case\n        self.groups", "        global cut_checks\n        self.case=case\n        self.groups")
s=s.replace("                extent=bounds(case,comp,mode|self.free)\n                if extent", "                extent=bounds(case,comp,mode|self.free)\n                if len(comp)<=3:\n                    assert extent==cut_endpoints(case,comp,mode|self.free),(case,comp,mode,extent)\n                    cut_checks+=1\n                if extent")
s=s.replace("    n=24\n","    yield 'touching-only-incomparable-modes',Case(qr('4/3',1,'3/2'),((0,2,None),(1,2,None)),{},\n            {1:Q(1),2:Q('3/2')},{1:Q(1),2:Q(1)}),Q(1)\n    n=24\n")
s=s.replace("    prices={i:(Q(1) if fee_style==0 else rng.choice(qr(0,'1/73','3/5','1','4/3','7/4',3,10))) for i in b}","""    fee_list=[qr(1),qr(0,'1/73','3/5','1','4/3','7/4',3,10),qr(0,1,2,4,9)][fee_style]
    prices={i:(Q(1) if fee_style==0 else rng.choice(fee_list)) for i in b}""")
s=s.replace("        print('hand',name,correct,got,len(check.groups),check.interval_count,scaled_zero,flush=True)","""        if name.startswith('touching'):
            assert check.minimal_cost_overlap==[
                (frozenset({2}),(Z,Q('1/2')),frozenset({1}),(Q('1/2'),Q('4/3')),(Q('1/2'),Q('1/2')))]
        print('hand',name,correct,got,len(check.groups),check.interval_count,scaled_zero,flush=True)""")
s=s.replace("    rng=Random(257041)", """    strict=Case(qr(2,1,1,1,1),((0,1,None),(1,2,None),(0,3,Q(1)),(3,4,Q(1))),{},
                {0:Q(2),2:Q(1),4:Q(1)},{0:Q('99/50'),2:Q(1),4:Q('99/100')})
    got,_=Instance(strict).approximate(Q(1))
    assert true_optimum(strict)==Q('99/50') and got==Q('199/100')
    print('hand strict approximation',true_optimum(strict),got,flush=True)
    rng=Random(257041)""")
s=s.replace("    for style in (0,1):\n        for rep in range(150):","    for style in (0,1,2):\n        for rep in range((150,150,100)[style]):")
s=s.replace("            if not style:\n                got=check.integral()", "            if style!=1:\n                got=check.integral()")
s=s.replace("    print('seeded',dict(outcomes),flush=True)","    print('seeded',dict(outcomes),'independent mode cut checks',cut_checks,flush=True)")
p.write_text(s)
