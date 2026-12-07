# Application: convergence in N (high precision, closed-form weights), max error over 10x10 grid
import mpmath as mp, json
from ocf import w_deriv_closed, w_ocf10, gregory, wint
mp.mp.dps=30
a1,a2=mp.mpf('0.4'),mp.mpf('0.6')
q=lambda t:(1-t)**2*mp.e**(-t); qp=lambda t:(-2*(1-t)-(1-t)**2)*mp.e**(-t)
pts=[mp.mpf(p)/10 for p in range(10)]
def one(a,x,N):
    L=1-x;h=L/N;t=[x+i*h for i in range(N+1)]
    CW,CL=w_deriv_closed(a,x,1,N); G=gregory(CL,CW,h); O=w_ocf10(a,L,N)
    return {'trap':sum(CL[i]*q(t[i]) for i in range(N+1)),'ocf10':sum(O[i]*q(t[i]) for i in range(N+1)),
            'greg':sum(G[i]*q(t[i]) for i in range(N+1)),'ocfd':sum(CL[i]*q(t[i])+CW[i]*qp(t[i]) for i in range(N+1))}
EX1=[wint(a1,1-x,lambda u:q(x+u)) for x in pts]; EX2=[wint(a2,1-x,lambda u:q(x+u)) for x in pts]
g=mp.gamma(a1)*mp.gamma(a2); res={}
for N in [8,16,32,64]:
    A=[one(a1,x,N) for x in pts]; B=[one(a2,x,N) for x in pts]
    res[N]={k:float(max(abs(EX1[p]*EX2[r]-A[p][k]*B[r][k])/g for p in range(10) for r in range(10))) for k in ['trap','ocf10','greg','ocfd']}
    print(N,{k:'%.3e'%v for k,v in res[N].items()},flush=True)
json.dump(res,open('results_app_conv.json','w'),indent=1)
