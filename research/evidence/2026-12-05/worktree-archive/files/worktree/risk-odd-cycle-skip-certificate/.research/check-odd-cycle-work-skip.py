from random import Random


def quotes(vertices, edges):
    return 8*vertices + 6*edges, 8*vertices + 4*edges, 32*vertices + 16*edges


def prior(available, color, search):
    charge = 3*color + (search if available >= 2*color+search else 0)
    return charge <= available


def certified(available, color, triangle, search):
    charge = 3*color if available < 2*color+search else 4*color+triangle
    return charge <= available


rng = Random(59411)
for _ in range(500):
    v,e = rng.randrange(1,100_000), rng.randrange(1,300_000)
    q,t,s = quotes(v,e)
    assert t+2*q <= s
    for available in (3*q-1, 3*q, 2*q+s-1, 2*q+s, 3*q+s-1, 3*q+s):
        assert certified(available,q,t,s) == (available >= 3*q)
    assert prior(2*q+s-1,q,s) and not prior(2*q+s,q,s)


for m in (3, 89, 90, 91):
    q,t,s = quotes(6*m+11,8*m+13)
    assert all(certified(w,q,t,s) == (w >= 3*q) for w in range(3*q+s+2))
    if m == 90:
        assert (3*q, 4*q+t, 2*q+s, 3*q+s) == (26_418,42_564,46_972,55_778)

print("500 exact quote checks and all allowances on four three-center sizes")
