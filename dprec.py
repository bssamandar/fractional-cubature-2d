# Reviewer 2, comment 5: accuracy of the closed form (3.5)-(3.7) in double precision vs 30-digit values
import numpy as np, mpmath as mp, json, fastw
from ocf import w_deriv_closed, wint
mp.mp.dps=30
res={}
for an in ['0.2','0.5','0.8']:
    a=float(an)
    for N in [16,32,64,128,256,512]:
        cw,cl=fastw.deriv(a,1.0,N); CW,CL=w_deriv_closed(mp.mpf(an),0,1,N)
        CWm=np.array([float(c) for c in CW])
        rel=float(np.max(np.abs(cw-CWm))/np.max(np.abs(CWm)))
        # effect on the rule for f=sin: double-precision rule vs exact
        t=np.arange(N+1)/N; ex=float(wint(mp.mpf(an),1,mp.sin))
        e_dbl=abs(ex-(cl@np.sin(t)+cw@np.cos(t)))
        e_mp=float(abs(wint(mp.mpf(an),1,mp.sin)-sum(CL[i]*mp.sin(mp.mpf(i)/N)+CW[i]*mp.cos(mp.mpf(i)/N) for i in range(N+1))))
        res[an+'_'+str(N)]=dict(rel=rel,e_dbl=e_dbl,e_mp=e_mp)
        print(an,N,'relCW %.1e'%rel,'err dbl %.2e  err exact-weights %.2e'%(e_dbl,e_mp),flush=True)
json.dump(res,open('results_dprec.json','w'),indent=1)
