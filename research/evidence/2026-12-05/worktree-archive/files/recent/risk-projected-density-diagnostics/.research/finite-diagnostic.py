import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import numpy as np
from scipy.optimize import root
from sympy import Matrix
from tools.risk_research.projected_chart_pipeline_benchmark import R,covariance,uniform_moment
from tools.risk_research.projected_chart_inverse_experiment import INITIAL,marginal_equations
from tools.risk_research.projected_density_diagnostic import marginal_jacobian, tilt_derivative
from tools.risk_research.projected_moment_pilots import draw_statistics

orders=tuple(range(1,10))
funcs=[marginal_equations()]
means,jac=funcs[0]
J=np.array(marginal_jacobian(orders),float)
derivative=np.array(tilt_derivative(orders),float)[:len(orders),0]
S=np.array(covariance(R(3,25),orders,()),float)
contrasts={}
for top in (6,7,9):
    Q=np.column_stack([-J[5:top]@np.linalg.inv(J[:5]),np.eye(top-5)])
    g=Q@derivative[:top]
    omega=Q@S[:top,:top]@Q.T
    nom=np.linalg.solve(omega,g)
    contrasts[top]=nom/np.sqrt(g@nom)

def moments(theta):
    a,b,c,d,w=theta
    powers=np.arange(6,10)
    return w*(b**(powers+1)-a**(powers+1))/((b-a)*(powers+1))+(1-w)*(d**(powers+1)-c**(powers+1))/((d-c)*(powers+1))

def experiment(N,tilt,seed,reps):
    rng=np.random.default_rng(seed)
    scores=[]
    for start in range(0,reps,24):
        p,_=draw_statistics(rng,N,min(24,reps-start),tilt)
        h8=p[:,:,1]*p[:,:,7]-7*.12**2*p[:,:,6]
        h9=p[:,:,1]*h8-8*.12**2*p[:,:,7]
        combined=np.column_stack([p[:,:,1:].mean(1),h8.mean(1),h9.mean(1)])
        for row in combined:
            theta=root(lambda theta:means(*theta)[:,0]-row[:5],INITIAL,jac=lambda theta:jac(*theta))
            if not theta.success or np.max(abs(theta.fun))>=1e-8 or np.min(np.diff(theta.x[:4]))<.08:
                continue
            residual=row[5:]-moments(theta.x)
            scores.append([residual[:top-5]@v*np.sqrt(N) for top,v in contrasts.items()])
    scores=np.array(scores)
    return len(scores),np.mean(abs(scores)>1.9599639845,0),scores.mean(0),scores.std(0)

for N in (2048,8192,32768):
    for tilt in (0,.15):
        count,rates,mu,sd=experiment(N,tilt,161803,512)
        print(N,tilt,count,rates,mu,sd,flush=True)
