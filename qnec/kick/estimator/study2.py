import numpy as np
from study import series
def intall(w,offs):
    vals=[]
    for dl in offs:
        L,T=series(w,dl); a=T>0.05*T.max(); vals.append(L[a].sum()/(2*np.pi*T[a].sum()))
    return np.mean(vals), np.std(vals)
ws=list(range(8,25)); g=[]
offs=np.arange(8)/8
for w in ws:
    m,s=intall(w,offs); g.append(abs(1-m)); print("w=%2d  |R-1| %.5f   (spread over offsets %.4f)"%(w,abs(1-m),s),flush=True)
g=np.array(g); W=np.array(ws,float)
print("local p:"," ".join("%.2f"%(np.log(g[i]/g[i+1])/np.log(W[i+1]/W[i])) for i in range(len(g)-1)))
for lo in (8,12,16):
    m=W>=lo; print("fit p (w>=%d): %.2f"%(lo,-np.polyfit(np.log(W[m]),np.log(g[m]),1)[0]))
