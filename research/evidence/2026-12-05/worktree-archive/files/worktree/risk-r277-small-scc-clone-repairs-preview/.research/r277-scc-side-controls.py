from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

root=Path(__file__).resolve().parents[2]
source=root/"risk-clone-bounded-scc-repairs/.research/bounded-scc-repairs-check.py"
orig=run_path(str(source))
tokens,brute,audit,direct_opt,fee_at = (orig[k] for k in ("tokens","brute","audit","direct_opt","fee_at"))

# Both SCCs receive at multiple vertices and redistribute internally.
arcs={(0,1):(0,0,0),(0,2):(0,0),(1,2):(0,4,5),(2,1):(0,0),
      (2,3):(0,1,1),(2,4):(0,0),(3,4):(0,1,2),(4,3):(0,0),(4,5):(0,0,0,0)}
fee,x=tokens(6,arcs,0,5,3)
assert fee==brute(6,arcs,0,5,3)==8
assert x[0,1]==x[1,2]==x[2,3]==x[3,4]==2
assert x[0,2]==x[2,4]==1 and x[4,5]==3
print("Two nested SCC redistribution blocks with distinct arrivals and nonlinear costs: exact value-3 cost 8.")

# A given non-minimum baseline is allowed. Use the historical implementation
# with its test-only minimum-radius assertion removed in a local scratch scope.
text=source.read_text(encoding="utf-8-sig")
function=text[text.index("def exposure("):text.index("def audit(")]
a="        assert sum(max(0,known[e]-minima[e]) for e in modes)==S"
b="        S=sum(max(0,known[e]-minima[e]) for e in modes)"
assert a in function
exec(function.replace(a,b),orig)
modes={(0,0):((1,0),(2,10)),(1,1):((0,0),(1,7)),(2,2):((0,0),(1,7)),
       (0,1):((1,0),),(0,2):((1,0),),(1,0):((1,0),),(2,0):((1,0),)}
baseline={e:(2 if e==(0,0) else 1 if e[0]==e[1] else 0) for e in modes}
r=c=(2,1,1)
cost,S,q,pin,x=orig["exposure"](r,c,modes,baseline)
assert cost==direct_opt(r,c,modes)==0 and (S,q,pin)==(3,1,(-2,-1,-1))
assert sum(v for (a,b),v in x.items() if a==6)==4
print("Given nonminimum baseline S0=3 needs k=4 in the optimal repair; exact arbitrary-baseline recovery verified.")

H=(1<<160)+1
modes={(0,0):((0,0),(3,10)),(0,1):((0,0),(3,1)),(1,0):((3,0),),
       (1,1):((6,0),),(2,2):((H,Q(1,7)),),(0,2):((0,Q(1,5)),(0,Q(3,5)))}
F={(0,0):3,(0,1):0,(1,0):0,(1,1):3,(2,2):H}
cost,S,q,pin,x=audit((3,3,H),(3,3,H),modes,F)
assert cost==1+Q(1,7)+Q(1,5) and (S,q,pin)==(3,2,(-3,))
print("161-bit mandatory priced cell, zero-cap fee, and cheaper off-diagonal repair checked; exact fee",cost)

# Opposite uses of one unpinned cell cancel with no loss of feasibility.
g=((1,Q(1,7)),(2,Q(2,7)),(3,Q(4,7)))
gross=fee_at(g,3)-fee_at(g,1)
signed=fee_at(g,2)-fee_at(g,1)
assert gross==Q(3,7) and signed==Q(1,7)
print("Unpinned gross (+2,−1) vs signed (+1,0): cost falls from 3/7 to 1/7 at identical clone balance.")
