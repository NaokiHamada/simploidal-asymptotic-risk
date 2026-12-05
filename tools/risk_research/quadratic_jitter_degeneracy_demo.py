"""Check acceptance asymptotics near a rank-deficient cardinal row."""

from importlib import import_module
from math import gamma, log, pi


def main() -> None:
    sympy = import_module("sympy")
    u, x = sympy.symbols("u x", real=True)
    b = 2 * x * (1 - x)
    row = sympy.Matrix([[1 - b, b]])
    gram = sympy.integrate(row.T * row, (x, 0, 1))
    site = sympy.Rational(1, 2)
    reference = sympy.Matrix.vstack(row.subs(x, 0), row.subs(x, site))
    moved = sympy.Matrix.vstack(row.subs(x, 0), row.subs(x, site + u))
    cardinal = (moved * reference.inv()).applyfunc(sympy.expand)
    assert cardinal[1, :] == sympy.Matrix([[4 * u**2, 1 - 4 * u**2]])
    risk = sympy.trace(gram * (moved.T * moved).inv())
    reference_risk = risk.subs(u, 0)
    assert reference_risk == sympy.Rational(11, 15)
    assert sympy.diff(risk / reference_risk, u, 2).subs(u, 0) / 2 == sympy.Rational(48, 11)
    assert sympy.diff(risk, u).subs(u, 0) == 0
    print(f"loop_reference_risk={reference_risk} relative_quadratic_coefficient=48/11")

    # g(s,t) = (s + t**2, t**2 + s*t), with uniform proposals on [-1/4,1/4]**2.
    # At fixed t the preimage of the disk is an interval in s.
    np = import_module("numpy")
    nodes, weights = np.polynomial.legendre.leggauss(640)
    z = 1.5 * nodes
    beta_value = gamma(1 / 4) * gamma(3 / 2) / gamma(7 / 4)
    limit = 4 * beta_value
    print("radius probability_over_radius_to_three_halves limiting_constant")
    for radius in (0.01, 0.001, 0.0001):
        t = np.sqrt(radius) * z
        axis_norm = np.sqrt(1 + t**2)
        orthogonal = z**2 * (1 - t) / axis_norm
        length = 2 * np.sqrt(np.maximum(0, 1 - orthogonal**2)) / axis_norm
        # At |z|=1.5 the orthogonal distance exceeds the disk radius.
        # Outside this range it increases up to the chart boundaries.
        assert np.max(np.abs(t)) < 0.25
        scaled = float(6 * np.sum(weights * length))
        assert abs(scaled / limit - 1) < 0.01
        print(f"{radius:.6g} {scaled:.9g} {limit:.9g}")

    cosine = np.cos(pi / 4 * (nodes + 1))
    print("radius indefinite_probability_quadrature indefinite_probability_exact")
    for radius in (0.1, 0.01, 0.001):
        integrated = float(radius**2 * pi / 4 * np.sum(weights * cosine**2 * (1 - np.log(radius * cosine))))
        exact = pi / 4 * radius**2 * (log(2 / radius) + 0.5)
        assert abs(integrated / exact - 1) < 1e-11
        print(f"{radius:.6g} {integrated:.9g} {exact:.9g}")


if __name__ == "__main__":
    main()
