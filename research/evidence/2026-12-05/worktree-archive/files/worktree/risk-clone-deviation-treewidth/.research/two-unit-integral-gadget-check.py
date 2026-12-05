from fractions import Fraction as Q
from itertools import product

states={}
for ab,va,vb,ad in product((0,1),repeat=4):
    if ab+va+ad==1 and ab+vb==1:
        states.setdefault(va+vb,set()).add(va+ad)
assert states=={0:{0},1:{1},2:{1}}
best={}
for ab,va,vb,ad in product((Q(0),Q(1,2),Q(1)),repeat=4):
    if ab+va+ad==1 and ab+vb==1:
        amount=va+vb
        best[amount]=min(best.get(amount,2),va+ad)
assert best[1]==Q(1,2)
print('two-unit integral gadget costs',states,'half-integral relaxation at paid degree 1',best[1])

def reciprocal(degrees,grid):
    for a,b,c in product(grid,repeat=3):
        if (a+b,a+c,b+c)==degrees:
            return a,b,c
    return None
assert reciprocal((2,2,1),tuple(map(Q,(0,1,2)))) is None
assert reciprocal((2,2,1),tuple(Q(i,2) for i in range(5)))==(Q(3,2),Q(1,2),Q(1,2))
assert reciprocal((1,2,1),tuple(map(Q,(0,1,2)))) is not None
print('triangle closed reciprocal half-integral witness and integral cost-1 fallback verified')

