"""Run one TEBD point and its matched free reference; save raw series and print dR. Usage: run_point.py Delta w chi [dt]"""
import numpy as np, sys, time, warnings
warnings.filterwarnings('ignore')
import common as C
import tebd_kick as TK
D=float(sys.argv[1]); w=int(sys.argv[2]); chi=int(sys.argv[3]); tdt=float(sys.argv[4]) if len(sys.argv)>4 else 0.2
dtper=int(sys.argv[5]) if len(sys.argv)>5 else 4
import os
v=C.vel(D); t0,nst,x0,N=C.geometry(v,w); t=time.time()
tag="D%+.2f_w%d_chi%d_dt%.2f_per%d"%(D,w,chi,tdt,dtper)
os.makedirs("ckpt",exist_ok=True); ck="ckpt/%s.pkl"%tag   # resumable after a workspace restart: just rerun the same command
S,Te,Tj,v2,chis=TK.run(N,D,w,chi=chi,x0=x0,return_raw=True,tebd_dt=tdt,dt_per=dtper,ckpt=ck)
fS,fTe,fTj=C.free_series(v,w)
np.savez("raw_%s.npz"%tag,S=S,Te=Te,Tj=Tj,fS=fS,fTe=fTe,fTj=fTj,v=v,N=N,x0=x0)
with open("results.txt","a") as out:
    for th in (0.02,0.05,0.1):
        Win=0.5*(fTe+fTj); Rt=C.R_est(S,Te,Tj,v,Win,th); Rf=C.R_est(fS,fTe,fTj,v,Win,th)
        out.write("%s th=%.2f | R_TEBD e/j/mix %.5f %.5f %.5f | R_free %.5f %.5f %.5f | dR %+.5f %+.5f %+.5f | maxchi %d time %.0fs\n"%(
            tag,th,Rt['e'],Rt['j'],Rt['mix'],Rf['e'],Rf['j'],Rf['mix'],Rt['e']-Rf['e'],Rt['j']-Rf['j'],Rt['mix']-Rf['mix'],max(chis),time.time()-t))
print("DONE",tag,"%.0f s"%(time.time()-t))
if os.path.exists(ck): os.remove(ck)
