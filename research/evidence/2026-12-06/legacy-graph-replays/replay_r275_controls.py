from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

# The original scratch paths have been replaced by their versioned equivalent.
evidence = Path(__file__).resolve().parents[2]
helper = evidence / "2026-12-05/risk-clone-two-deviations/scratch/two-deviation-check.py"
api = run_path(str(helper))
audit, brute, both, linear = (api[k] for k in ("audit","brute","both","linear"))


def verify_control(row,col,modes,known,fees,expected_pattern):
    assert audit(row,col,modes,known)==(fees,2,expected_pattern)
    transpose=lambda items: {(b,a):v for (a,b),v in items.items()}
    assert audit(col,row,transpose(modes),transpose(known))==(fees,2,expected_pattern)


def matched_endpoints():
    row,col=(2,2,0),(1,1,2)
    modes={
        (0,0):((0,0),(1,5)),
        (0,1):((0,0),(1,5)),
        (0,2):((0,0),(1,Q(2,7)),(2,Q(3,7))),
        (1,0):((1,0),),
        (1,1):((1,0),),
        (1,2):((2,0),),
        (2,0):((0,Q(1)),(0,Q(5,13))),
    }
    known = {(0,0):1,(0,1):1,(0,2):0,(1,0):0,(1,1):0,(1,2):2}
    verify_control(row,col,modes,known,Q(3,7)+Q(5,13),(1,1))

    huge=2**190+61
    modes[(2,2)]=((huge,0),)
    known[(2,2)]=huge
    verify_control((2,2,huge),(1,1,huge+2),modes,known,Q(3,7)+Q(5,13),(1,1))


def segment_overlap():
    s,a,t,x,y=range(5)
    c={(s,a):Q(1),(a,t):Q(1),(s,x):Q(1,5),(x,y):Q(0),
       (y,a):Q(3,10),(a,x):Q(2,5),(y,t):Q(1,2)}
    prefix=[(s,a),(s,x),(x,y),(y,a)]
    suffix=[(a,t),(a,x),(x,y),(y,t)]
    assert (set(prefix)&set(suffix))=={(x,y)}
    # Summing chosen segment flow would demand two on x->y, which has unit cap.
    union={e:(1,0) for e in set(prefix+suffix)}
    realized=linear(5,union,s,t,2)
    assert realized is not None
    cost=sum(c[e]*q for e,q in realized[1].items())
    assert cost<=sum(c[e] for e in prefix+suffix)
    arcs={e:(0,p) for e,p in c.items()}
    assert both(5,arcs,s,t)[0]==brute(5,arcs,s,t)==Q(27,10)

    # Both directions may occur before netting two paths. Their cancellation
    # keeps balances and removes cost charged on one direction.
    u,v=1,2
    forward=[(0,u),(u,v),(v,3)]
    backward=[(0,v),(v,u),(u,3)]
    charges={(u,v):Q(5,8)}
    combined=forward+backward
    distinct=[e for e in combined if e not in ((u,v),(v,u))]
    for e_list,want in ((combined,Q(5,8)),(distinct,0)):
        balance=[0]*4
        for i,j in e_list:
            balance[i]+=1
            balance[j]-=1
        assert balance==[2,0,0,-2]
        assert sum(charges.get(e,0) for e in e_list)==want


if __name__=="__main__":
    matched_endpoints()
    segment_overlap()
    print("Two pinned cells sharing a row or column; 191-bit control; positive zero-cap charges; discounted forward arcs; overlapping segment and opposing-flow cancellation all passed")
