from itertools import product

for r in (3, 4):
    for q in (1, 2, 3):
        for s in range(q + 1):
            edges = [(i, (i + k) % r + r, demand) for i in range(r) for k,demand in enumerate((q,q,s))]
            cost = min(
                sum(counts)
                for counts in product(range(q + 1), repeat=2*r)
                if all(counts[i]+counts[j]>=demand for i,j,demand in edges)
            )
            assert cost + 8*r == (8+q)*r
print("18 mixed and uniform cycle objectives checked by direct enumeration")
