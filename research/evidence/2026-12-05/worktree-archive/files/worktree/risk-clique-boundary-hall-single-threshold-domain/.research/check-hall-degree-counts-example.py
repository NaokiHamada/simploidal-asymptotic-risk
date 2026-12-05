from collections import Counter

shore=range(17)
ports=[]
for i in shore:
    la,rb=i,17+i
    ports.append((la,rb,la,rb))
    if i in (0,1):
        ports.append((la,la,la))
    elif i in (2,4,6,8):
        ports.append((la,la+1,la))
    else:
        ports.append((la,rb,la))
forced={0,1}
a=set(shore)-forced
b=set(range(17,34))
omissions={(2,17+j) for j in shore if j not in (2,3)}|{(4,28),(5,28)}
core={(i,17+j) for i in shore for j in shore if i!=j}-omissions
for diagonal in ((3,20),(5,22)):
    original=core|{diagonal}
    assert all((i,17+(i+1)%17) in original for i in shore)
    augmented=original|{tuple(sorted(set(q))) for q in ports if len(set(q))==2}
    crossing={(u,v) for u,v in augmented if u in a and v in b}
    missing=len(a)*len(b)-len(crossing)
    degree=Counter(v for uv in original for v in uv)
    lower={v:max(0,degree[v]-len(forced)) for v in a|b}
    minima=(min(lower[v] for v in a),min(lower[v] for v in b))
    possible=[s for s in range(minima[0]+1,len(a)-minima[1]+1) if s*(len(b)-s+1)<=missing]
    count=sum(lower[v]<=14 for v in b)
    assert (len(a),len(b),missing,minima,possible)==(15,17,17,(0,11),[1])
    assert count==(16 if diagonal==(3,20) else 17)
    private=sum(len(q)-1 for q in ports)
    tight=len(a)+len(forced)+private
    total=9*153+tight
    assert total==1479
    assert 4*(len(original)+272)==2112
    print(diagonal,missing,minima,possible,count,tight,total)
