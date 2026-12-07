# 2D-FPQ (tensor product of w_pq) on f2 (Table 2) and on the application (Table 3); 30 digits
import mpmath as mp, json
from ocf import wint, w_deriv_closed, gregory
from pq import w_pq
mp.mp.dps=30
res={}
ft=lambda t:t**2+mp.sin(t); fs=lambda s:s**2+mp.e**s; x=mp.mpf('0.2')
for (a1,a2) in [('0.5','0.5'),('0.2','0.8')]:
    A1,A2=mp.mpf(a1),mp.mpf(a2)
    Jx=wint(A1,1-x,lambda u:ft(x+u))*wint(A2,1-x,lambda u:fs(x+u)); rows=[]
    for N in [8,16,32,64]:
        h=(1-x)/N; t=[x+i*h for i in range(N+1)]
        q1=sum(w*ft(ti) for w,ti in zip(w_pq(A1,1-x,N),t)); q2=sum(w*fs(ti) for w,ti in zip(w_pq(A2,1-x,N),t))
        rows.append(float(abs(Jx-q1*q2)))
    res['f2_'+a1+','+a2]=rows; print('f2',a1,a2,['%.3e'%r for r in rows],flush=True)
a1,a2=mp.mpf('0.4'),mp.mpf('0.6')
q=lambda t:(1-t)**2*mp.e**(-t)
pts=[mp.mpf(p)/10 for p in range(10)]
EX1=[wint(a1,1-x,lambda u:q(x+u)) for x in pts]; EX2=[wint(a2,1-x,lambda u:q(x+u)) for x in pts]
g=mp.gamma(a1)*mp.gamma(a2); app={}
for N in [8,16,32,64]:
    def one(a,x):
        h=(1-x)/N; return sum(w*q(x+i*h) for i,w in enumerate(w_pq(a,1-x,N)))
    A=[one(a1,x) for x in pts]; B=[one(a2,x) for x in pts]
    app[N]=float(max(abs(EX1[p]*EX2[r]-A[p]*B[r])/g for p in range(10) for r in range(10)))
    print('app',N,'%.3e'%app[N],flush=True)
res['app']=app
json.dump(res,open('results_pq.json','w'),indent=1)
