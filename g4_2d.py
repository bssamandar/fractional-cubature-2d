import mpmath as mp, json
from ocf import wint, w_deriv_closed
from greg4 import D4
mp.mp.dps=30
def w4(a,x,N):
    CW,CL=w_deriv_closed(a,x,1,N); h=(1-x)/N; D=D4(N,h)
    return [CL[j]+sum(D[i][j]*CW[i] for i in range(max(0,j-4),min(N,j+4)+1)) for j in range(N+1)]
res={}
ft=lambda t:t**2+mp.sin(t); fs=lambda s:s**2+mp.e**s; x=mp.mpf('0.2')
for (a1,a2) in [('0.5','0.5'),('0.2','0.8')]:
    A1,A2=mp.mpf(a1),mp.mpf(a2)
    Jx=wint(A1,1-x,lambda u:ft(x+u))*wint(A2,1-x,lambda u:fs(x+u)); rows=[]
    for N in [8,16,32,64]:
        h=(1-x)/N
        q1=sum(w*ft(x+i*h) for i,w in enumerate(w4(A1,x,N))); q2=sum(w*fs(x+i*h) for i,w in enumerate(w4(A2,x,N)))
        rows.append(float(abs(Jx-q1*q2)))
    res['f2_'+a1+','+a2]=rows; print('f2',a1,a2,['%.3e'%r for r in rows],flush=True)
a1,a2=mp.mpf('0.4'),mp.mpf('0.6'); q=lambda t:(1-t)**2*mp.e**(-t)
pts=[mp.mpf(p)/10 for p in range(10)]
EX1=[wint(a1,1-x,lambda u:q(x+u)) for x in pts]; EX2=[wint(a2,1-x,lambda u:q(x+u)) for x in pts]
g=mp.gamma(a1)*mp.gamma(a2); app={}
for N in [8,16,32,64]:
    one=lambda a,x: sum(w*q(x+i*(1-x)/N) for i,w in enumerate(w4(a,x,N)))
    A=[one(a1,x) for x in pts]; B=[one(a2,x) for x in pts]
    app[N]=float(max(abs(EX1[p]*EX2[r]-A[p]*B[r])/g for p in range(10) for r in range(10))); print('app',N,'%.3e'%app[N],flush=True)
res['app']=app; json.dump(res,open('results_g4.json','w'),indent=1)
