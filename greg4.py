import mpmath as mp
from ocf import w_deriv_closed, wint
from pq import w_pq
mp.mp.dps=30
def D4(N,h):
    # fourth-order differences: central 5-point inside, one-sided 5-point at 0,1,N-1,N
    D=[[mp.mpf(0)]*(N+1) for _ in range(N+1)]
    fw=[-25,48,-36,16,-3]; f1=[-3,-10,18,-6,1]
    for i in range(N+1):
        if i==0:
            for k,c in enumerate(fw): D[0][k]=mp.mpf(c)/(12*h)
        elif i==1:
            for k,c in enumerate(f1): D[1][k]=mp.mpf(c)/(12*h)
        elif i==N:
            for k,c in enumerate(fw): D[N][N-k]=-mp.mpf(c)/(12*h)
        elif i==N-1:
            for k,c in enumerate(f1): D[N-1][N-k]=-mp.mpf(c)/(12*h)
        else:
            for k,c in zip([-2,-1,1,2],[1,-8,8,-1]): D[i][i+k]=mp.mpf(c)/(12*h)
    return D
if __name__=="__main__":
    for an in ['0.2','0.5','0.8']:
        a=mp.mpf(an); f=mp.sin; ex=wint(a,1,f); out=[]
        for N in [16,32,64]:
            CW,CL=w_deriv_closed(a,0,1,N); h=mp.mpf(1)/N; D=D4(N,h)
            w=[CL[j]+sum(D[i][j]*CW[i] for i in range(N+1)) for j in range(N+1)]
            e4=abs(ex-sum(w[j]*f(j*h) for j in range(N+1)))
            ed=abs(ex-sum(CL[i]*f(i*h)+CW[i]*mp.cos(i*h) for i in range(N+1)))
            ep=abs(ex-sum(c*f(i*h) for i,c in enumerate(w_pq(a,1,N))))
            out.append((N,mp.nstr(e4,3),mp.nstr(ed,3),mp.nstr(ep,3)))
        print(an,out)
