from collections import Counter

shore=range(17)
port_sets=[]
for i in shore:
    l,r=i,17+i
    port_sets.append({l,r})
    port_sets.append({l} if i in (0,1) else {l,l+1} if i in (2,4,6,8) else {l,r})
forced={0,1}
a=set(shore)-forced
b=set(range(17,34))
crossings={(u,17+v) for u in shore for v in shore if (u not in (2,6) or v in (3,7)) and not (u in (4,5,8,9) and v==11)}
for moved in (False,True):
    original=(crossings-{(7,24)})|{(2,19)} if moved else crossings
    augmented=original|{tuple(sorted(q)) for q in port_sets if len(q)==2}
    surviving={(u,v) for u,v in augmented if u in a and v in b}
    lower=Counter(v for edge in original for v in edge)
    minima=(min(max(0,lower[v]-2) for v in a),min(max(0,lower[v]-2) for v in b))
    deficit=len(a)*len(b)-len(surviving)
    bounds=[s for s in range(minima[0]+1,len(a)-minima[1]+1) if s*(len(b)-s+1)<=deficit]
    ca=sum(lower[v]-2<=1 for v in a)
    cb=sum(lower[v]-2<=14 for v in b)
    assert len(original)+272==527
    assert (minima,deficit,bounds,cb)==((0,9),32,[1,2],16 if moved else 15)
    assert ca>=1
    print(f'{moved=}: {deficit=}, {minima=}, {bounds=}, {ca=}, {cb=}')
