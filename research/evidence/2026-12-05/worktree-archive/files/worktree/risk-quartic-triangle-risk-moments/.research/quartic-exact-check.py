from fractions import Fraction
from math import factorial
from sympy import Matrix, symbols

a, b, vi, vj = symbols("a b vi vj")
transform = Matrix([-a - b * vi, vi, -a - b * vj, vj])
assert transform.jacobian([a, b, vi, vj]).det() ** 2 == (vi - vj).expand() ** 2 or (
    transform.jacobian([a, b, vi, vj]).det() ** 2 - (vi - vj) ** 2
).expand() == 0

def integral(powers):
    numerator = 2
    for power in powers:
        numerator *= factorial(power)
    return Fraction(numerator, factorial(sum(powers) + 2))

diag = integral((4, 2, 2))
offdiag = integral((3, 3, 2))
assert (diag, offdiag) == (Fraction(1, 18900), Fraction(1, 25200))
assert diag - offdiag > 0
assert diag + 2 * offdiag > 0

p = Fraction(3, 4)
same_scale = Fraction(7, 3) - 3 * p
assert same_scale == Fraction(1, 12)
assert Fraction(5, 3) - 2 * p > 0
assert 1 - p > 0
assert 3 * p / 2 > 1
print("Exact Gram entries, pair Jacobian, dyadic exponents and tail integration checked.")
