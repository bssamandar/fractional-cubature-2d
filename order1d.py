# Reviewer 2, comment 1 (heuristic): 1D errors of OCF-D / GECF for smooth f on [0,1]; observed order vs 3+alpha
import mpmath as mp, json
from ocf import w_deriv_closed, gregory, wint
mp.mp.dps=30
fs={'sin':(mp.sin,mp.cos),'t3':(lambda t:t**3,lambda t:3*t**2)}
res={}
for an in ['0.2','0.5','0.8']:
    a=mp.mpf(an)
    for fn,(f,fp) in fs.items():
        ex=wint(a,1,f); prev=None; row=[]
        for N in [16,32,64,128]:
            CW,CL=w_deriv_closed(a,0,1,N); h=mp.mpf(1)/N; t=[i*h for i in range(N+1)]
            eD=abs(ex-sum(CL[i]*f(t[i])+CW[i]*fp(t[i]) for i in range(N+1)))
            G=gregory(CL,CW,h); eG=abs(ex-sum(G[i]*f(t[i]) for i in range(N+1)))
            row.append((N,float(eD),float(eG)))
        rD=[mp.log(row[k-1][1]/row[k][1],2) for k in range(1,4)]; rG=[mp.log(row[k-1][2]/row[k][2],2) for k in range(1,4)]
        res[an+fn]=row
        print(an,fn,['%.3e'%r[1] for r in row],'ordD',[mp.nstr(x,3) for x in rD],'ordG',[mp.nstr(x,3) for x in rG],flush=True)
json.dump(res,open('results_order1d.json','w'),indent=1)
