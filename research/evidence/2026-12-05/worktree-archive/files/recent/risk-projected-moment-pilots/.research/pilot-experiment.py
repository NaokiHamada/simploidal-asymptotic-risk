import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
import numpy as np
from tools.risk_research.projected_moment_benchmark import CHARTS, ORDERS, TRANSVERSE_SD

p=6
sd=.12
u=np.array([(float(a),float(b),float(m),*[float(v) for v in row]) for a,b,m,row in CHARTS])
design=np.zeros((ORDERS,p))
gram=np.zeros((p,p))
for i,(lo,hi,mass,*_) in enumerate(u):
    for k in range(ORDERS):
        for j in range(3):
            design[k,3*i+j]=mass*(hi**(k+j+1)-lo**(k+j+1))/((hi-lo)*(k+j+1))
    gram[3*i:3*i+3,3*i:3*i+3]=np.array([[design[k,3*i+j] for j in range(3)] for k in range(3)])
inverse=np.linalg.inv(design[:p])
truth=u[:,3:].ravel()
mean_shape=np.linalg.solve(gram, gram@truth)

def simulate(rng, reps, n, tilt):
    sample=rng.random((reps,n))
    t=2*sample/(1-tilt+np.sqrt((1-tilt)**2+4*tilt*sample))
    chart=u[(rng.random((reps,n)) > u[0,2]).astype(int)]
    x=chart[:,:,0]+t*(chart[:,:,1]-chart[:,:,0])
    wy=chart[:,:,3]+x*(chart[:,:,4]+x*chart[:,:,5])+float(TRANSVERSE_SD)*rng.standard_normal((reps,n))
    wx=x+sd*rng.standard_normal((reps,n))
    h=[np.ones_like(wx),wx]
    for k in range(1, ORDERS-1):
        h.append(wx*h[-1]-k*sd**2*h[-2])
    moments=np.stack(h,axis=-1)*wy[...,None]
    base=moments[:,:,:p]@inverse.T
    controls=moments[:,:,p:]-base@design[p:].T
    return base,controls

def weights(b,r):
    rc=r-r.mean(axis=1,keepdims=True)
    bc=b-b.mean(axis=1,keepdims=True)
    rt=rc.transpose(0,2,1)
    return np.linalg.solve(rt@rc,rt@bc)

def predict(b,r,w):
    return b.mean(axis=1)-(r.mean(axis=1)[:,None,:]@w)[:,0,:]

def risk(b):
    z=b-truth
    return np.einsum('ri,ij,rj->r',z,gram,z)

for n in (128,512,2048):
    for tilt in (0.,.05,.15):
        rng=np.random.default_rng(101032)
        results=[]
        for _ in range(40):
            b,r=simulate(rng,64,n,tilt)
            half=n//2
            p0=max(3,round(2+math.sqrt(2*(n-2))))
            basic=b.mean(axis=1)
            single=predict(b[:,p0:],r[:,p0:],weights(b[:,:p0],r[:,:p0]))
            cross=(predict(b[:,:half],r[:,:half],weights(b[:,half:],r[:,half:]))+
                   predict(b[:,half:],r[:,half:],weights(b[:,:half],r[:,:half])))/2
            results.append(np.stack([risk(v) for v in (basic,single,cross)],axis=1))
        out=np.concatenate(results,axis=0)*n
        delta=out[:,2]-out[:,0]
        print(n,tilt,*np.round(out.mean(0),6),round(delta.std(ddof=1)/len(delta)**.5,6),flush=True)
