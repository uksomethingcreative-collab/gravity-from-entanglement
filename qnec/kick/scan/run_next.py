"""Scheduled scan runner: takes the first item of scan/QUEUE.txt not listed in scan/DONE.txt, runs it, appends to scan/results.txt
and scan/DONE.txt. Geometry is chosen so neither half of the kick reaches a wall during the sweep:
  t0 = 3w+10, nst = 5w+4, x0 = 3w + v(t0+nst) + 10, N = x0 + v(t0+nst) + 5w + 3w + 10 (even).
Item 'RING' runs the free control on a 3202-site ring (w = 8..32) to fit the approach rate of R -> 1.
Item 'REFEREE' is handled by the scheduled session itself (see its prompt), not by this script."""
import os, sys, time, numpy as np
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(here))
queue=[l.split() for l in open(os.path.join(here,'QUEUE.txt')) if l.strip() and not l.startswith('#')]
done={l.split()[0] for l in open(os.path.join(here,'DONE.txt')) if l.strip()}
todo=[q for q in queue if q[0] not in done]
if len(sys.argv)>1: todo=[q for q in queue if q[0]==sys.argv[1]]   # explicit item (for parallel runs)
if not todo: print("QUEUE EMPTY"); sys.exit(0)
iid,D,w,chi=todo[0][0],float(todo[0][1]),int(todo[0][2]),int(todo[0][3])
print("ITEM",iid,flush=True); t=time.time(); out=open(os.path.join(here,'results.txt'),'a')
if iid=='REFEREE': print("REFEREE item: handled by the session"); sys.exit(0)
if iid=='RING':
    os.environ['NRING']='3202'; import free_kick as F
    for ww in (8,12,16,24,32):
        o,_,_=F.run(1.0,ww,diffstep=2)
        out.write("RING N=3202 w=%d diffstep2 R(e) %.5f R(j) %.5f R(mix) %.5f\n"%(ww,o['e'][0],o['j'][0],o['mix'][0])); out.flush()
else:
    import tebd_kick as TK, free_open as FO
    v=TK.vel(D); t0=3*w+10; nst=10*w//2+4; x0=int(3*w+v*(t0+nst)+10); N=int(x0+v*(t0+nst)+8*w+10); N+=N%2
    res,chis,te=TK.run(N,D,w,chi=chi,x0=x0)
    for d,r in res.items():
        out.write("%s vR N=%d Delta=%+.2f w=%d chi=%d diffstep%d R(e) %.5f R(j) %.5f R(mix) %.5f trunc %.1e maxchi %d time %.0fs\n"%(iid,N,D,w,chi,d,r['e'],r['j'],r['mix'],te,max(chis),time.time()-t))
    if D==0.0:
        xc0=int(x0+t0+5*w)
        for d in (1,2):
            o,_=FO.run(N,1.0,w,x0,t0,xc0,nst,d)
            out.write("%s EXACT-free N=%d w=%d diffstep%d R(e) %.5f R(j) %.5f R(mix) %.5f\n"%(iid,N,w,d,o['e'],o['j'],o['mix']))
out.close()
open(os.path.join(here,'DONE.txt'),'a').write("%s %.0fs\n"%(iid,time.time()-t))
print("DONE",iid,"%.0f s"%(time.time()-t))
