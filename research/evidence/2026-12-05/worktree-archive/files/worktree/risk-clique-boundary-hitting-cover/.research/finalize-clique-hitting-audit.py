from pathlib import Path
p=Path('.research/clique-hitting-exact-audit.py')
s=p.read_text()
s=s.replace("""        r=max(edge.bit_count() for edge in group)
        m=len(group)
        upper=incumbent.bit_count()
        quote+=sum(cap_search(m,r,k) for k in range(lower,upper))""","""        m=len(group)
        upper=incumbent.bit_count()
        # Rank scan and a complete recurrence table, including group bookkeeping.
        trial(m+2*upper+1)
        r=max(edge.bit_count() for edge in group)
        q=[1,m+1]
        for k in range(2,upper):
            q.append(1+r*(m+1+q[-1]))
        quote+=sum(1+q[k] for k in range(lower,upper))""")
s=s.replace("""        for k in range(lower,upper):
            witness=decision(group,k,trial)""","""        for k in range(lower,upper):
            trial(1)
            witness=decision(group,k,trial)""")
s=s.replace("""        if old(masks,budget._ProportionalCutWork(100000)) is None:
            found+=1
    print('600 exact comparisons, certificate misses',found,flush=True)""","""        if old(masks,budget._ProportionalCutWork(100000)) is None:
            found+=1
        for k in range(min(n,4)):
            quote=cap_search(len(masks),max(h.bit_count() for h in masks),k)
            w=budget._ProportionalCutWork(quote)
            opt=decision(masks,k,w)
            assert (opt is not None)==(truths.bit_count()<=k)
            if opt is not None:
                assert opt.bit_count()<=k and all(opt&mask for mask in masks)
    print('600 exact comparisons, certificate misses',found,flush=True)""")
i=s.index("\nif __name__=='__main__':")
s=s[:i]+"""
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
"""+s[i:]
s=s.replace("        tiny()\n", "        tiny()\n        route_guards()\n")
p.write_text(s)
