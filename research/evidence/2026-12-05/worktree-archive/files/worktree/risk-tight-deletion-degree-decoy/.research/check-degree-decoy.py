from collections import defaultdict, deque
from fractions import Fraction


def two_color(graph, removed):
    state = {}
    for v in graph:
        if v == removed or v in state:
            continue
        state[v] = 0
        stack = deque([v])
        while stack:
            a = stack.popleft()
            for b in graph[a]:
                if b == removed:
                    continue
                if b in state:
                    if state[a] == state[b]:
                        return None
                else:
                    state[b] = 1 - state[a]
                    stack.append(b)
    return state


def check(k, q):
    dual = {}
    epsilon = Fraction(1, 4*k)
    for j in range(k):
        path = [0, *range(6*j+1, 6*j+7)]
        for p, (u, v) in enumerate(zip(path, path[1:] + [0], strict=True)):
            dual[tuple(sorted((u, v)))] = epsilon if p % 2 == 0 else 1-epsilon
        dual[0, path[3]] = 0
    n = 6*k+3
    dual[0, n-2] = dual[0, n-1] = Fraction(1, 4)
    dual[n-2, n-1] = Fraction(3, 4)
    eta = dual[1, 2]/(2*q)
    dual[1, 2] -= q*eta
    for i in range(n, n+2*q, 2):
        dual[1, i] = dual[2, i+1] = eta
        dual[i, i+1] = 1-eta
    graph = defaultdict(list)
    weight = defaultdict(Fraction)
    for (u, v), y in dual.items():
        graph[u].append(v)
        graph[v].append(u)
        weight[u] += y
        weight[v] += y
    n += 2*q
    assert len(graph) == n and len(graph[0]) == 3*k+2
    assert min(len(graph[1]), len(graph[2])) > len(graph[0])
    assert all(y == 1 for y in weight.values())
    assert [v for v in graph if two_color(graph, v) is not None] == [0]
    coloring = two_color(graph, 0)
    selected_side = min((0, 1), key=lambda c: sum(side == c for side in coloring.values()))
    cover = {0, *(v for v, side in coloring.items() if side == selected_side)}
    assert all(u in cover or v in cover for u, v in dual)
    assert len(cover) == (n+1)//2 and n+len(cover) == 9*k+5+3*q
    return n, len(dual), n+len(cover)


for k, q in ((1,4), (2,7), (8,40), (45,136), (46,139), (48,145)):
    print(k, q, *check(k,q))
