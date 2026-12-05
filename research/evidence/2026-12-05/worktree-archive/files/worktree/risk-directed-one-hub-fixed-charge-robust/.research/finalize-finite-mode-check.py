from inspect import getsource
from pathlib import Path
from runpy import run_path
f=Path('.research/one-hub-finite-mode-check.py')
s=f.read_text()
prior=run_path('../risk-one-hub-fixed-charge-interval/.research/one-hub-symmetric-check.py')
i=s.index('helper=run_path(')
j=s.index('Z=Q(0)',i)
funcs=[]
for output,old in [('flow','maximum_flow'),('masks','masks'),('intersect','intersect'),('minkowski','minkowski')]:
    funcs.append(getsource(prior[old]).replace('def '+old+'(', 'def '+output+'('))
s=s[:i]+'\n\n'.join(funcs)+'\n'+s[j:]
s=s.replace('from collections import defaultdict\n','from collections import defaultdict, deque\n').replace('from pathlib import Path\n','').replace('from runpy import run_path\n','')
s=s.replace("    print('seeded and exact comparisons',ncases,dict(counts),flush=True)","""    for w in ((2,2),(2,3),(3,4),(4,5),(3,3),(5,5)):
        q=exceptional(w,sum(w)-1)
        d=len(q.row)
        q.row=(q.row[0]+1,*q.row[1:],Q(1))
        q.col=(q.col[0]+1,*q.col[1:],Q(1))
        q.arcs+=((0,d,None),(d,0,None))
        q.p={v:Q(i+2,3) for i,v in enumerate(q.p)}
        model=Model(q)
        assert model.exceptions==[0,1] and len(model.groups)==3
        got=model.approx(Q('1/2'),2)
        opt=true_opt(q)
        assert opt<=got<=Q('3/2')*opt
        counts['two_exception_plus_rigid']+=1
    print('seeded and exact comparisons',ncases,dict(counts),flush=True)""")
f.write_text(s)
