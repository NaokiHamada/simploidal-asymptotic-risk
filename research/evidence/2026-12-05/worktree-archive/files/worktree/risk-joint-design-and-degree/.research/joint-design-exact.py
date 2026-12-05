from fractions import Fraction as F
from itertools import product
from math import factorial, prod

def gram(a, b):
    d = sum(a)
    c = lambda v: factorial(d) // prod(factorial(k) for k in v)
    return F(c(a)*c(b)*factorial(len(a)-1)*prod(factorial(x+y) for x,y in zip(a,b)),
             factorial(2*d+len(a)-1))

v, e, f = (2,0,0),(1,1,0),(1,0,1)
assert (gram(v,v),gram(v,e),gram(e,e),gram(e,f)) == (F(1,15),F(1,30),F(2,45),F(1,45))
assert gram(e,e)/2+gram(e,f)/2 == gram(v,e)
assert gram(v,v)-gram(v,e)-gram(v,f)+(gram(e,e)+2*gram(e,f)+gram(f,f))/4 == F(1,30)
assert (gram((2,0),(2,0)),gram((2,0),(1,1)),gram((1,1),(1,1))) == (F(1,5),F(1,10),F(2,15))

covers = [(l,12-l-r,r) for l,r in product(range(1,11),repeat=2) if l+r<12
          and (F(1,l)+F(1,r))/8+F(8,15*(12-l-r)) <= F(8,45)]
assert covers == [(3,6,3)]
weights = [6,6,3,3,32,16,16,16,16]
counts = [2,2,2,2,5,4,4,3,3]
assert sum(counts) == 27
assert min(F(w,n*(n-1)) for w,n in zip(weights,counts)) >= max(F(w,n*(n+1)) for w,n in zip(weights,counts))
assert sum(F(w,180*n) for w,n in zip(weights,counts)) == F(511,2700)
assert sum(F(w,540) for w in weights) == F(19,90)
assert F(1,30)+3*F(2,45)/F(2,5) == F(11,30)
assert (F(8,45)-F(1,9))/F(2,15) == F(1,2)
print("Exact Gram, all 55 interval count triples, joint allocation marginals, and comparison constants checked.")
