"""Is the estimator with tail cut th still smooth on a unit-step w grid (exact free, v=1, scan geometry, single offset as in step 2)?"""
import numpy as np, sys, common as C
th=float(sys.argv[1]); ws=[int(a) for a in sys.argv[2:]]
for w in ws:
    rs=[]
    for off in (0.,):
        dS,Te,Tj=C.free_series(1.0,w,offset=off); rs.append(C.R_est(dS,Te,Tj,1.0,0.5*(Te+Tj),th)['mix'])
    print("th=%.2f w=%2d |R-1| %.5f"%(th,w,abs(1-np.mean(rs))),flush=True)
