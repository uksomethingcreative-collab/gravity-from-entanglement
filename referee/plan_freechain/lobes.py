import numpy as np,sys
from scipy.signal import find_peaks
w=sys.argv[1]
for eps in ('1.0','-1.0','0.5'):
    dS,Te,Tj=np.load(f'/tmp/s_{w}_{eps}.npy'); M=.5*(Te+Tj)
    pk,_=find_peaks(M); nk,_=find_peaks(-M)
    print(eps,'pos peaks/max',np.round(M[pk]/M.max(),3),'neg/max',np.round(M[nk]/M.max(),3))
