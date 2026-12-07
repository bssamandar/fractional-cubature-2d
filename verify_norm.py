# independent check of Table (norms): ||l||^2 = int_x^b (psi''+psi')^2, psi = l*G2, psi''+psi' = l*k, k=sgn/2 (e^t-1)
import mpmath as mp
from ocf import w_deriv_closed
mp.mp.dps=30
def norm(a,N):
    a=mp.mpf(a); L=mp.mpf(1); h=L/N
    CW,CL=w_deriv_closed(a,0,1,N)
    M=lambda z: mp.hyp1f1(a,a+1,z)
    P=lambda t,c: c**a/a*(mp.e**t*M(-c))   # int_0^c u^(a-1) e^(t-u) du
    def wk(t):  # int_0^L u^(a-1) k(t-u) du
        A=P(t,t)-t**a/a; B=(P(t,L)-P(t,t))-(L**a-t**a)/a
        return (A-B)/2
    k=lambda z: mp.sign(z)/2*(mp.e**z-1); kp=lambda z: mp.sign(z)/2*mp.e**z
    def lk(t): return wk(t)-sum(CL[i]*k(t-i*h) for i in range(N+1))+sum(CW[i]*kp(t-i*h) for i in range(N+1))
    return mp.sqrt(mp.quad(lambda t: lk(t)**2,[i*h for i in range(N+1)]))
for a in ['0.2','0.5','0.8']:
    print(a,[mp.nstr(norm(a,N),4) for N in [4,8,16,32]])
