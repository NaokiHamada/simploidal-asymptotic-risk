"""Independent exact evaluations of weighted multigraph risk coefficients."""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache

@dataclass(frozen=True)
class Edge:
    """A nondegenerate one-cell, possibly with identified endpoints."""

    endpoints: tuple[int, int]
    degree: int
    weight: Fraction


@dataclass(frozen=True)
class Graph:
    """A finite multigraph with a rational evaluation probability measure."""

    vertex_weights: tuple[Fraction, ...]
    edges: tuple[Edge, ...]


def rational(value: object) -> Fraction:
    """Read integers and exact strings without accepting JSON floats or booleans."""
    if isinstance(value, str) or type(value) is int:
        return Fraction(value)
    raise ValueError("use an integer or a string for an exact rational value")


def read_graph(document: object) -> Graph:
    """Validate a graph represented by zero-based endpoints and ordered cells."""
    if not isinstance(document, dict) or set(document) != {"vertex_weights", "edges"}:
        raise ValueError("graph must contain vertex_weights and edges")
    raw_weights, raw_edges = document["vertex_weights"], document["edges"]
    if not isinstance(raw_weights, list) or not raw_weights or not isinstance(raw_edges, list):
        raise ValueError("vertex_weights must be a nonempty list and edges must be a list")
    weights = tuple(rational(value) for value in raw_weights)
    edges = []
    for index, edge in enumerate(raw_edges):
        if not isinstance(edge, dict) or set(edge) != {"endpoints", "degree", "weight"}:
            raise ValueError(f"edge {index} must contain endpoints, degree and weight")
        endpoints, degree = edge["endpoints"], edge["degree"]
        if not isinstance(endpoints, list) or len(endpoints) != 2 or any(
            type(vertex) is not int or not 0 <= vertex < len(weights) for vertex in endpoints
        ):
            raise ValueError(f"edge {index} must have two valid vertex indices")
        if type(degree) is not int or degree < 1:
            raise ValueError(f"edge {index} degree must be a positive integer")
        edges.append(Edge((endpoints[0], endpoints[1]), degree, rational(edge["weight"])))
    all_weights = (*weights, *(edge.weight for edge in edges))
    if any(weight < 0 for weight in all_weights) or sum(all_weights) != 1:
        raise ValueError("evaluation weights must be nonnegative and sum exactly to one")
    return Graph(weights, tuple(edges))


def closed_form(graph: Graph) -> dict[str, Fraction]:
    """Evaluate the closed forms in the monograph, indexed by active cell."""
    result = {f"vertex:{i}": weight for i, weight in enumerate(graph.vertex_weights)}
    for i, edge in enumerate(graph.edges):
        left, right = edge.endpoints
        degree = edge.degree
        if left == right:
            loop_norm = Fraction(2, (degree + 1) * (degree + 1 + (-1) ** degree))
            result[f"vertex:{left}"] += edge.weight * loop_norm
        else:
            norm = Fraction(1, degree * (degree + 2))
            for vertex in edge.endpoints:
                result[f"vertex:{vertex}"] += edge.weight * norm
        if degree > 1:
            result[f"edge:{i}"] = edge.weight * (degree - 1)
    return result


@cache
def gram_blocks(degree: int) -> tuple[tuple[tuple[Fraction, ...], ...], Fraction]:
    """Return the endpoint Schur complement and interior covariance trace."""
    from tests.sampling import _bernstein_moment, _exact_solve

    indices = [(degree - i, i) for i in range(degree + 1)]
    face = frozenset((0, 1))
    gram = [[_bernstein_moment(a, b, face, degree) for b in indices] for a in indices]
    boundary = (0, degree)
    interior = [row[1:-1] for row in gram[1:-1]]
    coupling = [[row[j] for j in boundary] for row in gram[1:-1]]
    projection = _exact_solve(interior, coupling)
    residual = tuple(
        tuple(
            gram[i][j] - sum(gram[i][k + 1] * row[b] for k, row in enumerate(projection))
            for b, j in enumerate(boundary)
        )
        for i in boundary
    )
    covariance_product = _exact_solve(interior, interior)
    trace = sum((row[i] for i, row in enumerate(covariance_product)), Fraction(0))
    return residual, trace


def gram_reference(graph: Graph) -> dict[str, Fraction]:
    """Propagate each global vertex innovation through exact local projections."""
    result = {f"vertex:{i}": weight for i, weight in enumerate(graph.vertex_weights)}
    for i, edge in enumerate(graph.edges):
        residual, trace = gram_blocks(edge.degree)
        for a, vertex in enumerate(edge.endpoints):
            for b, other in enumerate(edge.endpoints):
                if vertex == other:
                    result[f"vertex:{vertex}"] += edge.weight * residual[a][b]
        if edge.degree > 1:
            result[f"edge:{i}"] = edge.weight * trace
    return result
