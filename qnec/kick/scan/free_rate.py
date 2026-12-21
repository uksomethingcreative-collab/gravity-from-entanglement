"""Exact free-chain |R-1| vs w in the TEBD scan geometry (v=1): is p ~ 1.2 at w=8-12 pre-asymptotic, heading to 2?"""
import numpy as np, sys, os
sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import free_open as FO
for w in (8,12,16,20,24):
    t0=3*w+10; nst=10*w//2+4; x0=int(3*w+(t0+nst)+10); N=int(x0+(t0+nst)+8*w+10); N+=N%2; xc0=int(x0+t0+5*w)
    o,_=FO.run(N,1.0,w,x0,t0,xc0,nst,2); print("w=%2d N=%d  R(e) %.5f R(j) %.5f R(mix) %.5f  |R-1|mix %.5f"%(w,N,o['e'],o['j'],o['mix'],abs(1-o['mix'])),flush=True)
