from ast import literal_eval
from pathlib import Path
names=('old-density','density','complete','old-deficit','deficit')
r={}
for name in names:
    path=Path(f'.research/r254-{name}.txt')
    data={}
    for line in path.read_text(encoding='utf-16').splitlines():
        pre,trace=line.rsplit(' [',1)
        notes,hashid=trace.rsplit(' ',1)
        variant,seed,cap,edges,discover,plan,outcome=pre.split(' ',6)
        data[(variant,seed,int(cap))]=(int(edges),int(discover),outcome,literal_eval('['+notes)[0],hashid)
    r[name]=data
limits='The bounded robust target search exceeds its work limit.'
no='No robust design meets its targets within max_additional_rows.'
for case,old,new,top,total,edges,discovery,debit in [
    ('dense15','old-density','density',256,'1480',529,(1905,1907),(10089,10091)),
    ('cross0','density','complete',257,'1481',544,(1956,1958),(10320,10322)),
    ('cross1','old-deficit','deficit',257,'1481',543,(1953,1955),(10305,10307)),
    ('cross14','old-deficit','deficit',257,'1481',530,(1927,1928),(10123,10124)),
]:
    for i,seed in enumerate(('None','3')):
        for cap in (top,top-1):
            before=r[old][case,seed,cap]
            after=r[new][case,seed,cap]
            assert before[0]==edges and before[2]==limits and before[3][2]==0
            assert after[0]==edges and after[1]==discovery[i]
            assert after[2]==(total if cap==top else no) and after[3][2]==debit[i]
            assert before[3][:2]==after[3][:2]
for case,old,new,top in [('dense16','old-density','density',256),('cross15','old-deficit','deficit',257)]:
    for seed in ('None','3'):
        for cap in (top,top-1):
            before=r[old][case,seed,cap]
            after=r[new][case,seed,cap]
            assert before[2:]==after[2:] and after[3][2]==0
for seed in ('None','3'):
    for cap in (257,256):
        assert r['complete']['cross1',seed,cap][2]==limits
        assert r['complete']['cross1',seed,cap][3][2]==0
print(sum(map(len,r.values())),'production replays filed; all stated debits, outcomes and refusal trace equivalences verified')
