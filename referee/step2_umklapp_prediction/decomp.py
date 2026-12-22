import numpy as np,sys,glob
def parts(S,E,J,W,v,th):
    d=2; Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d); L=Spp+6*Sp**2
    E=E[d:-d]; J=J[d:-d]; W=W[d:-d]; a=W>th*W.max()
    return v*L[a].sum(), 2*np.pi*E[a].sum(), 2*np.pi*J[a].sum()
pa=lambda x:0.5*(x[1:]+x[:-1])
for f in sorted(glob.glob('raw_D*chi192_dt0.20*.npz')):
    d=np.load(f); v=float(d['v']); W=0.5*(d['fTe']+d['fTj'])
    for th in (0.3,):
        out=[]
        for S,E,J in ((d['S'],d['Te'],d['Tj']),(d['fS'],d['fTe'],d['fTj'])):
            p1=parts(S,E,J,W,v,th); p2=parts(pa(S),pa(E),pa(J),pa(W),v,th); out.append([(a+b)/2 for a,b in zip(p1,p2)])
        (Nt,Et,Jt),(Nf,Ef,Jf)=out
        print(f[4:28],'th',th,'num rel diff %+.5f  e-den rel %+.5f  j-den rel %+.5f'%(Nt/Nf-1,Et/Ef-1,Jt/Jf-1))
