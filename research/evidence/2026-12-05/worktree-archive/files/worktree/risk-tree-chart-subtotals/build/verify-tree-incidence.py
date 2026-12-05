import sys
from collections import defaultdict
from fractions import Fraction as F
from random import Random

if sys.argv[1] == "R":
    from tools.risk_research.symmetric_chart_families import _profile_face_incidence_classes
else:
    from torch_bsf._symmetric_chart_families import _profile_face_incidence_classes


def reduce_supports(profiles):
    signatures = _profile_face_incidence_classes(profiles, sum(map(len,profiles)))
    assert signatures
    groups = defaultdict(set)
    for index, group in signatures.items():
        groups[group].add(index)
    vertex_sets = {i:frozenset(group) for i,group in groups.items()}
    edges = set()
    for row in profiles:
        classes = frozenset(signatures[face] for face,_ in row)
        if len(classes) == 2:
            edges.add(frozenset(vertex_sets[cls] for cls in classes))
        else:
            assert len(classes) == 1
    return set(vertex_sets.values()), edges


rng=Random(84421)
for trial in range(650):
    n=rng.randrange(3,19)
    sequence=list(range(n+1))
    child=[(rng.randrange(i),i) for i in range(1,n)]
    blocks=[]
    all_faces=list(range(4*n))
    rng.shuffle(all_faces)
    directions=[]
    for i in range(n):
        size=rng.randrange(1,5)
        blocks.append(frozenset(all_faces[4*i:4*i+size]))
        raw=[rng.randrange(1,8) for _ in range(size)]
        directions.append(tuple((face,F(cost,sum(raw))) for face,cost in zip(sorted(blocks[-1]),raw,strict=True)))
    profiles=[]
    for p,q in child:
        for _ in range(rng.randrange(1,5)):
            scales=(F(rng.randrange(1,10)),F(rng.randrange(1,10)))
            profiles.append(tuple(sorted((face,coefficient*a) for block,a in zip((p,q),scales,strict=True)
                                         for face,coefficient in directions[block])))
    for block in directions:
        if rng.randrange(2):
            profiles.append(block)
    rng.shuffle(profiles)
    groups,edges=reduce_supports(profiles)
    assert groups == set(blocks)
    assert edges == {frozenset((blocks[p],blocks[q])) for p,q in child}

for size in range(3,28):
    cycle = [tuple(sorted(((i,F(1)),((i+1)%size,F(1))))) for i in range(size)]
    classes, edges = reduce_supports(cycle)
    assert len(classes)==len(edges)==size

classes, edges = reduce_supports([((0,F(1)),(1,F(1)))])
assert classes=={frozenset((0,1))} and not edges
print("650 shuffled tree layouts recovered; 25 cycles and the two-block ambiguity reproduced")
