"""Matched-reference version of sigma.py (deviation from the pre-registered plan, recorded in NOTES.md, 22 Dec 2026):
the free reference is kicked at eps = v(Delta), matching the TEBD kick's injected energy (referee/step2_umklapp_prediction).
dR_m = R_TEBD - R_free(eps = v). The window is still the eps = 1 free series' window, as pre-registered.
Usage: python3 sigma_matched.py DELTA W"""
import sys, os, numpy as np, common as C
D=float(sys.argv[1]); w=int(sys.argv[2]); TH=(0.2,0.3,0.5); DEF=('e','j','mix')
cache={}
def dR(tag,th):
    f='raw_%s.npz'%tag
    if not os.path.exists(f): return None
    d=np.load(f); v=float(d['v']); Win=0.5*(d['fTe']+d['fTj'])
    if (v,w) not in cache: cache[(v,w)]=C.free_series(v,w,eps=v)
    gS,gTe,gTj=cache[(v,w)]
    Rt=C.R_est(d['S'],d['Te'],d['Tj'],v,Win,th); Rf=C.R_est(gS,gTe,gTj,v,Win,th)
    return {k:Rt[k]-Rf[k] for k in DEF}
base='D%+.2f_w%d_chi192_dt0.20_per4'%(D,w)
var={'chi256':'D%+.2f_w%d_chi256_dt0.20_per4'%(D,w),'dt/2':'D%+.2f_w%d_chi192_dt0.10_per8'%(D,w)}
null='D+0.00_w%d_chi192_dt0.20_per4'%w
for th in TH:
    b=dR(base,th); n=dR(null,th)
    if b is None: print('missing base',base); sys.exit()
    print('th=%.1f'%th)
    for k in DEF:
        parts={'null':abs(n[k]) if n else None}
        for nm,t in var.items():
            x=dR(t,th); parts[nm]=abs(x[k]-b[k]) if x else None
        got=[p for p in parts.values() if p is not None]; s=max(got) if got else float('nan')
        miss=[nm for nm,p in parts.items() if p is None]
        print('  %-3s dR_m %+.5f | null %s chi %s dt %s | sigma %.5f | %.1f sigma%s'%(k,b[k],
              *('%.5f'%parts[x] if parts[x] is not None else '  -   ' for x in ('null','chi256','dt/2')),s,abs(b[k])/s,
              '  (MISSING: %s)'%','.join(miss) if miss else ''))
