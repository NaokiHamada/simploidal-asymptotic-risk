import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
import numpy as np
from scipy.optimize import root
from tools.risk_research.projected_moment_pilots import (
    CHART_PARAMETERS,
    draw_moments,
    uniform_design,
)
from tools.risk_research.projected_moment_benchmark import TRANSVERSE_SD
from sympy import Matrix, symbols, lambdify
from tools.risk_research.projected_chart_pipeline_benchmark import uniform_moment

SD=.12
INITIAL=np.array([-.96,-.32,.17,.89,.51])
actual=CHART_PARAMETERS[:, :2].ravel()
truth=CHART_PARAMETERS[:,3:].ravel()
_, gram=uniform_design()
a,b,c,d,p=params=symbols("a b c d p")
expression=Matrix([p*uniform_moment(a,b,k)+(1-p)*uniform_moment(c,d,k) for k in range(1,6)])
func=lambdify(params,expression,"numpy",cse=True)
diff=lambdify(params,expression.jacobian(params),"numpy",cse=True)

def moments(theta):
    return func(*theta)[:,0]

def jacobian(theta):
    return diff(*theta)

def matrix(theta):
    import numpy as np
    a,b,c,d,w=theta
    exp=np.arange(6)[:,None]+np.arange(3)+1
    return np.column_stack([w*(b**exp-a**exp)/((b-a)*exp), (1-w)*(d**exp-c**exp)/((d-c)*exp)])

def fit(u,v):
    result=root(lambda theta:moments(theta)-u,INITIAL,jac=jacobian)
    theta=result.x
    good=(result.success and np.max(abs(result.fun))<1e-8 and np.all(np.diff(theta[:4])>=.08)
          and np.max(abs(theta[:4]))<=1.15 and .1<=theta[4]<=.9
          and np.max(abs(theta-INITIAL))<.3)
    predicted=np.linalg.solve(matrix(theta if good else INITIAL),v)
    error=predicted-truth
    return good, error@gram@error, np.max(abs(theta[:4]-actual)) if good else np.nan

def data(rng,reps,n,tilt):
    q=rng.random((reps,n))
    position=2*q/(1-tilt+np.sqrt((1-tilt)**2+4*tilt*q))
    chart=CHART_PARAMETERS[(rng.random((reps,n))>CHART_PARAMETERS[0,2]).astype(int)]
    lo,hi,_,c0,c1,c2=np.moveaxis(chart,-1,0)
    x=lo+(hi-lo)*position
    wy=c0+x*(c1+x*c2)+float(TRANSVERSE_SD)*rng.standard_normal(x.shape)
    wx=x+SD*rng.standard_normal(x.shape)
    h=[np.ones_like(wx),wx]
    for k in range(1,5):
        h.append(wx*h[-1]-k*SD**2*h[-2])
    z=np.stack(h,axis=-1)
    return z[:,:,1:],z*wy[:,:,None]

for n in (512,2048,8192,32768):
    for tilt in (0,.15):
        rng=np.random.default_rng(164023)
        whole=[]
        for _ in range(16):
            u,v=data(rng,32,n,tilt)
            frac=round(n*.34)
            all_fit=[fit(x,y) for x,y in zip(u.mean(1),v.mean(1))]
            split=[fit(x,y) for x,y in zip(u[:,:frac].mean(1),v[:,frac:].mean(1))]
            whole.append(np.stack((all_fit,split),axis=1))
        whole=np.concatenate(whole,axis=0)
        rates=whole[:,:,0].mean(0)
        risks=whole[:,:,1].mean(0)*n
        error=np.nanmedian(whole[:,:,2],axis=0)
        print(n,tilt,*np.round(rates,4),*np.round(risks,4),*np.round(error,4),flush=True)
