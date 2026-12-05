import sys
from fractions import Fraction as F
from statistics import median
from subprocess import check_output
from time import perf_counter

if sys.argv[1]=="R":
    from tools.risk_research import overlapping_chart_budgets as current
    rev,path="da231a6bdb1242e3a956f5e0105a8a99c20fae95","tools/risk_research/overlapping_chart_budgets.py"
else:
    from torch_bsf import sampling as current
    rev,path="44a1c88a855f432aedd09461b6072913e672616f","torch_bsf/sampling.py"

space=vars(current).copy()
old=check_output(["git","show",f"{rev}:{path}"])
exec(compile(old,"base_prefixes","exec"),space)
reference=space["_dominance_restricted_chart_upper"]

n=9000
rows=[(F(9),F(5)),(F(8),F(7)),(F(6),F(8))]
rows.extend((F(i,n+1),F(1)) for i in range(1,n+1))
profiles=[tuple(enumerate(row)) for row in rows]
lo=[F(0)]*len(rows)
hi=[F(1,4),F(1,2),F(3,4)]+[F(k,8) for k in (1,3,2,4)*(n//4)]
times=[[],[]]
counts=[0,0]
for _ in range(5):
    for i,fn in enumerate((reference,current._dominance_restricted_chart_upper)):
        start=perf_counter()
        caps=fn(profiles,lo,hi)
        times[i].append(perf_counter()-start)
        assert caps[:3]==tuple(hi[:3])
        assert min(caps)>=0
        if i:
            assert all(cap==0 for cap in caps[3:])
        counts[i]=sum(bool(x) for x in caps)
print([round(median(t),4) for t in times], counts)
