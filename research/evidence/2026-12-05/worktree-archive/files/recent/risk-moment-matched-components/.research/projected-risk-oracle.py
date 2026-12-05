import math
import numpy as np

WINDOWS = ((-1.0, -0.35), (0.2, 0.85))
MASS = (0.55, 0.45)
TRUTH = np.array([0.2, 0.3, 0.2, -0.1, 0.2, -0.15])
Y_SD = 0.15
K = 8
nodes, node_weights = np.polynomial.legendre.leggauss(24)

def oracle(x_sd):
    design = np.zeros((K, 6))
    eval_gram = np.zeros((6, 6))
    product = np.zeros((K, K))
    for i, ((a, b), mass) in enumerate(zip(WINDOWS, MASS)):
        x = (a+b)/2 + (b-a)/2*nodes
        w = mass * node_weights/2
        local = np.column_stack([x**j for j in range(3)])
        global_test = np.column_stack([x**k for k in range(K)])
        y = local @ TRUTH[3*i:3*i+3]
        design[:,3*i:3*i+3] = global_test.T @ (w[:,None]*local)
        eval_gram[3*i:3*i+3,3*i:3*i+3] = local.T @ (w[:,None]*local)
        for k in range(K):
            for l in range(K):
                conditional_product = sum(
                    math.comb(k,j)*math.comb(l,j)*math.factorial(j)*x_sd**(2*j)*x**(k+l-2*j)
                    for j in range(1+min(k,l))
                )
                product[k,l] += w @ ((y*y+Y_SD**2)*conditional_product)
    mean = design @ TRUTH
    covariance = product - np.outer(mean,mean)
    chol = np.linalg.cholesky(covariance)
    operators = {
        "square": np.column_stack((np.linalg.inv(design[:6]),np.zeros((6,K-6)))),
        "overspecified_equal": np.linalg.pinv(design),
        "overspecified_gls": np.linalg.pinv(np.linalg.solve(chol,design)) @ np.linalg.inv(chol),
    }
    values = {name:float(np.trace(eval_gram @ a @ covariance @ a.T)) for name,a in operators.items()}
    assert all(np.allclose(a@design,np.eye(6),rtol=1e-8,atol=1e-8) for a in operators.values())
    assert values["overspecified_gls"]<=min(values["square"],values["overspecified_equal"])
    return values

for sx in (0.,.05,.12):
    print(sx,oracle(sx))

