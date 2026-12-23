"""Revised estimator for the free-chain large-w study (PLAN.md, revision 1 after the pre-referee, referee/plan_freechain).
Changes from step2/common.R_est:
 - cross term: numerator uses the FULL entropy, minus the vacuum's own expression:
   L = (Sv+dS)'' + 6 (Sv+dS)'^2 - [Sv'' + 6 Sv'^2] = dS'' + 6 dS'^2 + 12 Sv' dS'
 - derivatives: 5-point (4th-order) stencils on the same-parity sub-grid (step h = 2 samples), or the old 3-point stencil,
   or Richardson in stride (4 R(h=2) - R(h=4))/3 as a cross-check.
 - window from the free mix series, threshold th (primary 0.5).
 Same pair-averaging as before (plain + pair-averaged samples, mean).
"""
import numpy as np
def derivs(S,h,order):
    if order==3:
        Sp=(S[2*h:]-S[:-2*h])/(4*h); Spp=(S[2*h:]-2*S[h:-h]+S[:-2*h])/(4*h*h); c=h
    else:  # 5-point, spacing h samples; u-step per sample is 2 (cut moves 1, packet moves 1), so du = 2h
        du=2*h; a=S[4*h:]; b=S[3*h:-h]; m=S[2*h:-2*h]; c_=S[h:-3*h]; d=S[:-4*h]
        Sp=(-a+8*b-8*c_+d)/(12*du); Spp=(-a+16*b-30*m+16*c_-d)/(12*du*du); c=2*h
    return Sp,Spp,c
def R_one(dS,Sv,Te,Tj,W,v,th,h=2,order=5,cross=True):
    Sp,Spp,c=derivs(dS,h,order); L=Spp+6*Sp**2
    if cross:
        Svp,_,_=derivs(Sv,h,order); L=L+12*Svp*Sp
    sl=slice(c,len(dS)-c); E=Te[sl]; J=Tj[sl]; Wc=W[sl]; a=Wc>th*Wc.max(); out={}
    for k,T in (('e',E),('j',J),('mix',.5*(E+J))): out[k]=v*L[a].sum()/(2*np.pi*T[a].sum())
    return out
def R_est(dS,Sv,Te,Tj,W,v,th=0.5,order=5,cross=True,richardson=False):
    pa=lambda x:0.5*(x[1:]+x[:-1])
    def both(h):
        o1=R_one(dS,Sv,Te,Tj,W,v,th,h,order,cross); o2=R_one(pa(dS),pa(Sv),pa(Te),pa(Tj),pa(W),v,th,h,order,cross)
        return {k:0.5*(o1[k]+o2[k]) for k in o1}
    if not richardson: return both(2)
    r2=both(2); r4=both(4); p=4 if order==5 else 2; f=2**p
    return {k:(f*r2[k]-r4[k])/(f-1) for k in r2}
