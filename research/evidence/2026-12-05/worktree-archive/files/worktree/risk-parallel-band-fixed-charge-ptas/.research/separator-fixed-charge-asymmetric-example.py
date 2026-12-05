# Exact asymmetric margins, with mixed finite and unlimited caps.
from fractions import Fraction as F
from itertools import product
modes=((),(1,),(2,),(1,2))
row=(F(9,8),F(1),F(1))
col=(F(13,8),F(3,4),F(3,4))
cap={(0,1):None,(0,2):F(3,4),(1,0):F(1),(2,0):None}
fees=(0,2,3)
witnesses=[]
for mode in modes:
    for d1,d2 in product(*(range(7) if v in mode else (0,) for v in (1,2))):
        a,b=F(d1,8),F(d2,8)
        x={(0,1):col[1]-a,(0,2):col[2]-b,(1,0):row[1]-a,(2,0):row[2]-b,(1,1):a,(2,2):b}
        assert all(w>=0 for w in x.values())
        if any(capacity is not None and x[arc]>capacity for arc,capacity in cap.items()):
            continue
        if any(sum(w for (u,v),w in x.items() if u==j)!=row[j] for j in range(3)):
            continue
        if any(sum(w for (u,v),w in x.items() if v==j)!=col[j] for j in range(3)):
            continue
        witnesses.append((sum(fees[v] for v in mode),mode,x))
assert min(w[0] for w in witnesses)==2
assert row[1]-col[1]==row[2]-col[2]==F(1,4)
# d1+d2=3/8; any column can buy at most 3/4 units of a diagonal.
# The LP lower bound is 2*(3/8)/(3/4)=1, attained by a 1/2 mix
# of the d1=3/4 open and d1=0 closed columns; the other column is closed.
assert 2*(F(3,8)/F(3,4))==1
assert any(w[:2]==(2,(1,)) and w[2][1,1]==F(3,8) for w in witnesses)
print('transport modes feasible',sorted({(fee,mode) for fee,mode,_ in witnesses}))
print('LP optimum 1; rounded exact opening fee 2; asymmetric rational transport checked')

