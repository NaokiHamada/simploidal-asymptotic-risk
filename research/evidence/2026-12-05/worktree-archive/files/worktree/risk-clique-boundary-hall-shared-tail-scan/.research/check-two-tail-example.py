from collections import Counter

shore=range(17)
ports=[]
for i in shore:
    l,r=i,17+i
    ports.append((l,r))
    ports.append((l,19) if i==1 else (l,l+1) if i in (2,4,6,8) else (l,r))
for funded in (True,False):
    omissions=(4,5) if funded else (0,1,3,4,5,6,7,8,9,11,12)
    core={(u,17+v) for u in shore for v in shore if (u!=2 or v==3) and (v!=2 or u==1) and (v!=11 or u not in omissions)}
    assert all((i,17+(i+1)%17) in core for i in shore)
    augmented=core|{(u,v) for u,v in ports if v>=17}
    counts=Counter(v for e in core for v in e)
    mins=(min(counts[v] for v in shore),min(counts[v] for v in range(17,34)))
    deficit=17*17-len(augmented)
    possible=[t for t in range(mins[0]+1,17-mins[1]+1) if t*(18-t)<=deficit]
    low_a=sum(counts[v]<=15 for v in shore)
    low_b=sum(counts[v]<=15 for v in range(17,34))
    assert mins==(1,1) and possible==[2,16]
    assert 4*(len(core)+272)==(2112 if funded else 2076)
    assert deficit==(32 if funded else 40)
    if funded:
        assert (low_a,low_b)==(3,2)
    print(f'{funded=}: {deficit=}, {mins=}, {possible=}, {low_a=}, {low_b=}')
