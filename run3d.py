import numpy as np, sys, time
from emergent import *
L=int(sys.argv[1]) if len(sys.argv)>1 else 16; dim=3; w0=0.0
c=L//2; t=time.time()
X0,P0,idx=profile(L,dim,w0,[],0.0)
R=list(range(1,L//2-2))
def radial(X,P): return np.array([MI(X,P,idx[c+r,c,c],idx[c+r+1,c,c]) for r in R])
I0=radial(X0,P0); rs=np.array(R)+0.5
print("L=%d (%d oscillators), massless field, fixed edges; baseline bond MI %.4f (%.0fs)"%(L,L**3,I0[0],time.time()-t))
res={}
for dw2 in (0.05,0.1,0.2):
    X,P,_=profile(L,dim,w0,[(c,c,c)],dw2); I=radial(X,P); dd=-np.log(I/I0); res[dw2]=dd
    sl=np.polyfit(np.log(rs),np.log(np.abs(dd)),1)[0]
    print("defect %.2f: bond stretch %s | log-log slope %.2f"%(dw2,np.array2string(dd,formatter={'float_kind':lambda v:'%.2e'%v}),sl))
print("linearity (stretch ratio 0.2/0.1 and 0.1/0.05 at r=1.5): %.2f %.2f (gravity: 2.00)"%(res[0.2][0]/res[0.1][0],res[0.1][0]/res[0.05][0]))
# two defects: additivity at a bond between them? use defects at c-3 and c+3 along y, measure bond along +x at (c, c) column? simpler: compare stretch of a bond with A, B, A+B
A=(c,c-3,c); B=(c,c+3,c)
def bond(X,P,r): return MI(X,P,idx[c+r,c,c],idx[c+r+1,c,c])
for r in (1,2,3):
    i0=bond(X0,P0,r)
    dA=-np.log(bond(*profile(L,dim,w0,[A],0.1)[:2],r)/i0); dB=-np.log(bond(*profile(L,dim,w0,[B],0.1)[:2],r)/i0)
    dAB=-np.log(bond(*profile(L,dim,w0,[A,B],0.1)[:2],r)/i0)
    print("additivity at bond r=%d: A %.3e + B %.3e = %.3e vs both %.3e (ratio %.3f)"%(r,dA,dB,dA+dB,dAB,dAB/(dA+dB)))
