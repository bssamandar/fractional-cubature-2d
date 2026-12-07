# independent lower-bound check of ||J||_{H_2^*} via Rayleigh quotient over polynomials of degree <= n
import mpmath as mp
from ocf import wint
mp.mp.dps=30
a=mp.mpf('0.5')
for n in [4,8,12,16]:
    B=[(lambda k: (lambda t: t**k))(k) for k in range(n+1)]
    D1=lambda k,t: k*t**(k-1) if k>=1 else 0
    D2=lambda k,t: k*(k-1)*t**(k-2) if k>=2 else 0
    A=mp.matrix(n+1,n+1); b=mp.matrix(n+1,1)
    for i in range(n+1):
        b[i]=wint(a,1,B[i])
        for j in range(n+1):
            A[i,j]=B[i](mp.mpf(0))*B[j](mp.mpf(0))+B[i](mp.mpf(1))*B[j](mp.mpf(1))+mp.quad(lambda t:(D2(i,t)+D1(i,t))*(D2(j,t)+D1(j,t)),[0,1])
    x=mp.lu_solve(A,b); print(n, mp.sqrt((b.T*x)[0]))
