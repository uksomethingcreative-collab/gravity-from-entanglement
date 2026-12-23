"""Extra outputs for the note (referee/note_draft1/REPORT.md R1, R12, O1 and the free-chain table request).
For each w and eps, th = 0.5, primary estimator, 4 offsets: R - 1 full; without the 6 dS'^2 term (cross term kept);
weak form (dS'' only: no 6 dS'^2, no cross term); per-definition sigma components; and the weighted fits."""
import numpy as np, glob, os, sys
sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/freechain'); os.chdir('/home/claude/gravity-from-entanglement/qnec/kick/freechain')
from est import derivs
from cft_control import ctrl
v=1.0; DEF=('e','j','mix')
def R_variant(dS,Sv,Te,Tj,W,th,mode,h=2,order=5):
    Sp,Spp,c=derivs(dS,h,order); Svp,_,_=derivs(Sv,h,order)
    L={'full':Spp+6*Sp**2+12*Svp*Sp,'no6':Spp+12*Svp*Sp,'weak':Spp}[mode]
    sl=slice(c,len(dS)-c); E=Te[sl]; J=Tj[sl]; Wc=W[sl]; a=Wc>th*Wc.max()
    return {k:v*L[a].sum()/(2*np.pi*T[a].sum()) for k,T in (('e',E),('j',J),('mix',.5*(E+J)))}
def R_rich(dS,Sv,Te,Tj,W,th,mode):
    pa=lambda x:0.5*(x[1:]+x[:-1])
    def both(h):
        o1=R_variant(dS,Sv,Te,Tj,W,th,mode,h); o2=R_variant(pa(dS),pa(Sv),pa(Te),pa(Tj),pa(W),th,mode,h)
        return {k:0.5*(o1[k]+o2[k]) for k in o1}
    r2=both(2); r4=both(4); return {k:(16*r2[k]-r4[k])/15 for k in r2}
def run(w,eps,mode):
    d=np.load('raw_w%d_eps%+.2f.npz'%(w,eps)); Sv=np.load('svac_w%d.npz'%w)['Sv']; rs=[]
    for i in range(4):
        dS,Te,Tj=d['dS%d'%i],d['Te%d'%i],d['Tj%d'%i]; rs.append(R_rich(dS,Sv,Te,Tj,0.5*(Te+Tj),0.5,mode))
    return {k:np.mean([r[k] for r in rs])-1 for k in DEF}
ws=[8,12,16,24,32,48]
print('== R - 1 by variant (th 0.5, primary estimator, mean of 4 offsets) ==')
for w in ws:
    for eps in (1.0,-1.0,0.25,-0.25):
        if not os.path.exists('raw_w%d_eps%+.2f.npz'%(w,eps)): continue
        F=run(w,eps,'full'); N=run(w,eps,'no6'); K=run(w,eps,'weak')
        print('w=%-2d eps=%+.2f | full e %+.5f j %+.5f mix %+.5f | no 6dS^2 mix %+.5f (shift %.5f) | weak form (dS\'\' only) e %+.5f j %+.5f mix %+.5f'%(
            w,eps,F['e'],F['j'],F['mix'],N['mix'],F['mix']-N['mix'],K['e'],K['j'],K['mix']),flush=True)
# fits from rows.npy (analyse.py): eps-even parts, sigma-weighted
R=np.load('rows.npy'); print('\n== free-chain table: eps-even R-1 and sigma (sigma = largest systematic), and fits ==')
for k in range(3):
    W=[];E=[];S=[]
    for w in ws:
        p=R[(R[:,0]==w)&(R[:,1]==1)&(R[:,2]==k)]; m=R[(R[:,0]==w)&(R[:,1]==-1)&(R[:,2]==k)]
        if len(p) and len(m): W.append(w); E.append((p[0,3]+m[0,3])/2); S.append(max(p[0,4],m[0,4]))
    W=np.array(W,float); E=np.array(E); S=np.array(S)
    print(DEF[k]+': '+' | '.join('w%d %.5f +- %.5f (w^2: %.3f +- %.3f)'%(w,e,s,w*w*e,w*w*s) for w,e,s in zip(W,E,S)))
    u=W>=16
    for name,cols in (('a/w^2+b/w^3+c/w^4',(2,3,4)),('a/w+b/w^2+c/w^3',(1,2,3))):
        A=np.vstack([W**-p for p in cols]).T[u]/S[u,None]; b=E[u]/S[u]
        c,_,_,_=np.linalg.lstsq(A,b,rcond=None); cov=np.linalg.inv(A.T@A)
        print('   %-18s (w>=16, sigma-weighted): '%name+', '.join('%.4f +- %.4f'%(c[i],np.sqrt(cov[i,i])) for i in range(3)))
