from pathlib import Path
p=Path('.research/bounded-integrity-check.py')
s=p.read_text()
s=s.replace("def lp(cost,eq,beq,ineq=(),bineq=()):", """certificate_counts={'optimal':0,'infeasible':0}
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

def lp(cost,eq,beq,ineq=(),bineq=()):""")
s=s.replace("    if not cost:\n        return ((),Z) if not any(beq) else None","    if not cost:\n        if any(beq) or any(v<0 for v in bineq):\n            certificate_counts['infeasible']+=1\n            return None\n        certificate_counts['optimal']+=1\n        return (),Z")
s=s.replace("    if solve.status==2:\n        return None","    if solve.status==2:\n        infeasible_certificate(eq,beq,ineq,bineq)\n        return None")
s=s.replace("    return x,value","    certificate_counts['optimal']+=1\n    return x,value",1)
s += """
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
"""
p.write_text(s)
