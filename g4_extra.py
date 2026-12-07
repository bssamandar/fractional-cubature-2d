import mpmath as mp, json
from ocf import wint, w_deriv_closed
from greg4 import D4
import bound as B   # reuses full_norm machinery (runs its own prints once)
mp.mp.dps=25
def w4(a,x,b,N):
    CW,CL=w_deriv_closed(a,x,b,N); h=(mp.mpf(b)-x)/N; D=D4(N,h)
    return [CL[j]+sum(D[i][j]*CW[i] for i in range(N+1)) for j in range(N+1)], CL, CW
res={}
a=mp.mpf('0.5'); g=lambda t:(1-t)**2; Jex=(mp.gamma(3)*mp.gamma(a)/mp.gamma(a+3))**2
for N in [10,20,40,80]:
    W,CL,CW=w4(a,0,1,N); q=sum(W[i]*g(mp.mpf(i)/N) for i in range(N+1)); res['f1_%d'%N]=float(abs(Jex-q**2))
    print('f1',N,'%.4e'%res['f1_%d'%N])
for x0 in [mp.mpf(0),mp.mpf('0.2')]:
    W,CL,CW=w4(a,x0,1,4); h=(1-x0)/4
    Je=wint(a,1-x0,lambda u:mp.e**(-(x0+u)))**2; q=sum(W[i]*mp.e**(-(x0+i*h)) for i in range(5))
    res['f3_%s'%x0]=float(abs(Je-q**2)/Je); print('f3',x0,'%.2e'%res['f3_%s'%x0])
for N in [10,20,40]:
    W,CL,CW=w4(a,0,1,N); t=[mp.mpf(i)/N for i in range(N+1)]
    fun=lambda f: B.Jf(f)-sum(W[i]*f(t[i]) for i in range(N+1))
    n=B.full_norm(N,W,[0]*(N+1),fun); bd=(2*n*B.nJ+n**2)*B.fnorm
    res['bound4_%d'%N]=dict(n=float(n),bound=float(bd)); print('bound GECF4',N,'%.4e %.4e'%(n,bd))
json.dump(res,open('results_g4_extra.json','w'),indent=1)
