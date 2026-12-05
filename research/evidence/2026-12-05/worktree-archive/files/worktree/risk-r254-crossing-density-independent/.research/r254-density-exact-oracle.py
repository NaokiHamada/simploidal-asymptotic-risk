from itertools import combinations,product

def opt(n,edges):
    masks=[(1<<u)|(1<<v) for u,v in edges]
    candidates=sorted(range(1<<n),key=int.bit_count)
    for mask in candidates:
        if all(mask&m for m in masks):
            return mask.bit_count()

coverage=[0,0,0]
for a in range(1,4):
    for b in range(a,4):
        A=range(a);B=range(a,a+b)
        cross=list(product(A,B))
        left=list(combinations(A,2))
        right=list(combinations(B,2))
        pool=cross+left+right
        for mask in range(1<<len(pool)):
            D=len(cross)-(mask&((1<<len(cross))-1)).bit_count()
            am=[e for i,e in enumerate(left,len(cross)) if mask>>i&1]
            bm=[(u-a,v-a) for i,(u,v) in enumerate(right,len(cross)+len(left)) if mask>>i&1]
            full=min(a+opt(b,bm),b+opt(a,am))
            if (not bm and D<b) or not D or full<=a+b-D-1:
                edges=[e for i,e in enumerate(pool) if mask>>i&1]
                value=opt(a+b,edges)
                if not bm and D<b:
                    assert value==a
                    coverage[0]+=1
                if not D:
                    assert value==full
                    coverage[1]+=1
                if D and full<=a+b-D-1:
                    assert value==full
                    coverage[2]+=1
print('Exhaustive admitted graph counts',coverage,flush=True)

def minimum_cover(vertices,edges):
    mapping={v:i for i,v in enumerate(vertices)}
    rows=[0]*len(mapping)
    for u,v in edges:
        i,j=mapping[u],mapping[v]
        rows[i]|=1<<j;rows[j]|=1<<i
    memo={}
    def solve(mask):
        if mask in memo: return memo[mask]
        v=max((q for q in range(len(rows)) if mask>>q&1),key=lambda q:(rows[q]&mask).bit_count(),default=None)
        if v is None or not rows[v]&mask: return 0
        B=rows[v]&mask
        val=min(1+solve(mask^(1<<v)),B.bit_count()+solve(mask&~(B|(1<<v))))
        memo[mask]=val
        return val
    return solve((1<<len(rows))-1)

shore=range(17)
A=set(shore)-{0}; B=set(range(17,34))-{18}
original={(u,17+v) for u in shore for v in shore if u!=v}
diagonal={(i,17+i) for i in shore}
density=[(2,3),(4,5),(6,7),(8,9)]
mixed=[(2,3),(4,5),(6,7),(19,20)]
omissions=[(u,17+(u+2)%17) for u in range(1,16)]
for name,removed,inside,expected in (
    ('dense15',omissions,density,16),('dense16',[*omissions,(3,23)],density,16),
    ('complete',[],mixed,17),('cross1',[(2,21)],mixed,17),
    ('cross14',omissions[:14],mixed,17),('cross15',omissions,mixed,17),
    ('concentrated15',[(2,v) for v in B if v!=19],mixed,16),
):
    selected=original-set(removed)
    core={(u,v) for u,v in selected|diagonal if u in A and v in B}
    value=minimum_cover(sorted(A|B),core|set(inside))
    assert value==expected
    matching={(i,17+(i+1)%17) for i in shore}
    if name!='concentrated15':
        assert matching<=selected
    assert len(core)+int(''.join(c for c in name if c.isdigit()) or '0')==256
    print(name,'D=',256-len(core),'cover=',value,'tight=',value+87,flush=True)

