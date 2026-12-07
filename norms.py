import mpmath as mp
from ocf import *
mp.mp.dps=25
G2 = lambda t: mp.sign(t) / 2 * (mp.sinh(t) - t)
def norm2(a,L,CL,CW):
    N=len(CL)-1; h=mp.mpf(L)/N
    # (w, w*G2) = int int u^(a-1) v^(a-1) G2(u-v) via substitution
    ww = wint(a,L,lambda u: wint(a,L,lambda v: G2(u-v),[u]))
    s=ww
    for i in range(N+1):
        s += -2*CL[i]*wint(a,L,lambda u:G2(i*h-u),[i*h]) - 2*CW[i]*wint(a,L,lambda u:G2p(i*h-u),[i*h])
        for j in range(N+1):
            d=h*(i-j); s += CL[i]*CL[j]*G2(d) - 2*CL[i]*CW[j]*G2p(d) - CW[i]*CW[j]*G1(d)
    return s
for a in ['0.2','0.5','0.8']:
    a=mp.mpf(a); prev=None
    for N in [4,8,16,32]:
        CW,CL=w_deriv_closed(a,0,1,N)
        n=mp.sqrt(norm2(a,1,CL,CW))
        # also with CW=0 perturbation check of minimality: random direction in constraint
        print(a,N,mp.nstr(n,6), '' if prev is None else 'rate %.3f'%float(mp.log(prev/n,2)))
        prev=n
