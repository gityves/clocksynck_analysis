"""Post hoc (E): A503 F0 miscalibration. Is it the statistic M or the Gaussian bootstrap null?"""
import sys; import numpy as np
sys.path.insert(0,'paper/exploratory/A503_shape_tolerance/scripts')
import a503
from a500 import log_fractions
from clocksync import simulate as sim
from clocksync.waveform import gtex
ref=gtex()
def data(window, n, rng, depth_var=True, amp=1.0):
    win={'day':None,'hospital':(8.,18.)}[window]
    t,_=sim.simulate(ref,{'k':sim.Compartment()},n=n,window_h=win or (0.,24.),jitter_h=1. if win else 0.,amplitude=amp,
                     depth=a503.DEPTH,tau=a503.TAU_GENE,shift_sd=0.,seed=int(rng.integers(2**31)))
    if depth_var:
        f=np.minimum(np.exp(rng.normal(-0.6,0.5,len(t))),1.); g=list(ref.genes)
        t[g]=rng.binomial(t[g].to_numpy(np.int64),f[:,None]); t['depth']=t.depth*f
    return log_fractions(t,ref.genes)
for window in ('hospital','day'):
    rng=np.random.default_rng(1)
    Ms=[]; Mb=[]
    for r in range(60):
        x,q=data(window,70,rng)
        m,f=a503.misfit(a503._centre(x,q),q,ref.X); Ms.append(m)
        L=np.linalg.cholesky(f['Phi']+1e-12*np.eye(2))
        z=rng.standard_normal((70,2))@L.T@ref.X.T+rng.standard_normal((70,14))*np.sqrt(f['r0'])
        Mb.append(a503.misfit(a503._centre(z,q),q,ref.X)[0])
    print(window,'n70 amp1: M on simulated data median %.3f | M on its Gaussian bootstrap median %.3f'%(np.median(Ms),np.median(Mb)))
    # what differs: state distribution (ring/arc) or noise model?
    rng=np.random.default_rng(2); Mg=[]
    for r in range(60):
        x,q=data(window,70,rng)
        m,f=a503.misfit(a503._centre(x,q),q,ref.X)
        # Gaussian state but noise resampled from the data's own residual rows (keeps heteroscedastic noise)
        s=a503._centre(x,q)@np.linalg.solve((ref.X-ref.X.mean(0)).T@(ref.X-ref.X.mean(0)),(ref.X-ref.X.mean(0)).T).T
        res=a503._centre(x,q)-s@(ref.X-ref.X.mean(0)).T
        L=np.linalg.cholesky(f['Phi']+1e-12*np.eye(2))
        z=rng.standard_normal((70,2))@L.T@ref.X.T+res[rng.integers(70,size=70)]
        Mg.append(a503.misfit(a503._centre(z,q),q,ref.X)[0])
    print('   bootstrap with Gaussian state + resampled residual rows: median %.3f'%np.median(Mg))
