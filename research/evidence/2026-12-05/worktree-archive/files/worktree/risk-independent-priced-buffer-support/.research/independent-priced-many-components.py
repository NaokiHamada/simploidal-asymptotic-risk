from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

orig=run_path(str(Path(__file__).with_name('independent-priced-check.py')))
compare,core_data,read_modes,extrema=(orig[k] for k in ('compare','core_data','read_modes','extrema'))
count=0
for m in range(2,9):
    n=2*m
    h=[Q(2*i-(m-1),2*m) for i in range(m)]
    eps=Q(1,4*m)
    caps={}
    for j in range(n):
        v=(j+1)%n
        owner=(j//2) if j%2==0 else (v//2)
        caps[j,v]=2+h[owner]/2
        caps[v,j]=2-h[owner]/2
    data=[(Q(4),Q(4),Q(4) if i%2 else Q(0),0) for i in range(n)]
    sites={2*i:((eps,Q(0)),(Q(4),Q(1))) for i in range(m)}
    optimum,beta=compare(data,caps,sites)
    assert beta==1 and optimum[0]==m-1
    net,box,_=core_data(data,caps)
    probes=set(extrema(box,1))|{k-eps for k in h}|{k+eps for k in h}
    ordered=sorted(probes)
    probes.update((a+b)/2 for a,b in zip(ordered,ordered[1:]))
    for x in probes:
        assert read_modes((x,),data,caps,net,sites)==m-sum(abs(x-k)<=eps for k in h)
    print(m, 'connected components;', len(probes), 'rational endpoint/gap probes')
    count+=len(probes)
print('total exact branch probes',count)

