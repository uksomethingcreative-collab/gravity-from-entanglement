# Re-run D(T) with a dense linear omega grid (resolving the 2pi/(T+2r) oscillations of |s~|^2),
# larger omega cutoff, and several ramp lengths; compare with the repo's grid.
import numpy as np, sys
sys.path.insert(0,'/home/claude/gravity-from-entanglement/v11/horizons')
import importlib.util
spec=importlib.util.spec_from_file_location('hs','/home/claude/gravity-from-entanglement/v11/horizons/horizon_split.py')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    hs=importlib.util.module_from_spec(spec); spec.loader.exec_module(hs)
def stilde_exact(om,T,r):
    # analytic FT of plateau with sin^2 ramps: s = 1 - cos^2 ... use ds/dt: s~ = (i/om) * FT(ds/dt)
    t=np.linspace(0,r,4001); ds=(np.pi/(2*r))*np.sin(np.pi*t/r)
    up=np.trapezoid(ds[None,:]*np.exp(1j*om[:,None]*t[None,:]),t,axis=1)
    # down ramp is mirror: ds_down(t') = -ds(r - t') placed at T+r
    dn=-np.trapezoid(ds[None,:]*np.exp(1j*om[:,None]*(T+2*r-t[None,:])),t,axis=1)
    return (up+dn)/(-1j*om)
def D_fine(T,a,d,r,wmax=60.0):
    L=T+2*r; dw=2*np.pi/L/40
    om=np.arange(dw/2,wmax,dw); om=np.concatenate([-om[::-1],om])
    out=np.empty(len(om),complex)
    for i in range(0,len(om),2000): out[i:i+2000]=stilde_exact(om[i:i+2000],T,r)
    f=np.abs(out)**2*hs.Sp(om,a,d)
    return hs.g2/2*np.trapezoid(np.nan_to_num(f),om)/(2*np.pi)
d=0.2; Gam=hs.g2/2*hs.Sp0(1.0,d)
print("Gamma=",Gam)
print("T  | repo inertial | fine inertial | repo accel | fine accel | fine accel - Gamma*T")
for T in (5,10,20,40,80,160):
    ri=hs.D(T,0,d) if T<=80 else np.nan; ra=hs.D(T,1.0,d) if T<=80 else np.nan
    fi=D_fine(T,0,d,2.0); fa=D_fine(T,1.0,d,2.0)
    print(T,"%.4e %.4e %.4e %.4e %.4e"%(ri,fi,ra,fa,fa-Gam*T),flush=True)
print("ramp dependence, T=40:")
for r in (0.5,2,8,32):
    print(" r=",r,"inertial %.4e  accel-Gamma*T %.4e"%(D_fine(40,0,d,r),D_fine(40,1.0,d,r)-Gam*40),flush=True)
