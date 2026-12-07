"""Second, independent check of every table number.
- weights: trap/rect by direct quadrature of hat/indicator functions; OCF10 and OCF-D by solving the
  Lagrange systems (no closed forms); second-order Gregory weights by the componentwise formulas (ocf.gregory_paper).
- exact values: scipy.integrate.quad with weight='alg' (double precision, independent of mpmath)."""
import mpmath as mp, json, numpy as np
from scipy.integrate import quad
from ocf import w_ocf10, w_deriv, gregory_paper, wint
mp.mp.dps = 30
def hatw(a, L, N, kind):
    h = mp.mpf(L)/N; c=[]
    for i in range(N+1):
        if kind=='trap':
            g=lambda u,i=i: max(0, 1-abs(u-i*h)/h)
            c.append(wint(a,L,g,[max(i-1,0)*h,i*h,min(i+1,N)*h]))
        else:
            c.append(wint(a,L,lambda u,i=i: 1 if i*h<=u<(i+1)*h else 0,[i*h,(i+1)*h]) if i<N else mp.mpf(0))
    return c
def ex_scipy(a,x,f):
    return quad(lambda t: f(t), x, 1, weight='alg', wvar=(a-1,0), epsabs=1e-15, epsrel=1e-14, limit=200)[0]
def rules(a,x,N):
    L=1-x; h=mp.mpf(L)/N
    CW,CL=w_deriv(a,L,N,hatw(a,L,N,'trap'))
    return dict(h=h,rect=hatw(a,L,N,'rect'),trap=CL,ocf10=w_ocf10(a,L,N),CL=CL,CW=CW,greg=gregory_paper(CL,CW,h))
def Q(R,x,f,fp):
    N=len(R['CL'])-1;t=[x+i*R['h'] for i in range(N+1)];o={}
    for k in ['rect','trap','ocf10','greg']: o[k]=sum(R[k][i]*f(t[i]) for i in range(N+1))
    o['ocfd']=sum(R['CL'][i]*f(t[i])+R['CW'][i]*fp(t[i]) for i in range(N+1)); return o
K=['rect','trap','ocf10','greg','ocfd']; out={}
a=mp.mpf('0.5'); f=lambda t:(1-t)**2; fp=lambda t:-2*(1-t)
E=ex_scipy(0.5,0,lambda t:(1-t)**2)**2; print('T1 exact scipy',repr(E), 'vs (16/15)^2',(16/15)**2)
out['t1']=[]
for N in [10,20,40,80]:
    q=Q(rules(a,mp.mpf(0),N),mp.mpf(0),f,fp); out['t1'].append({k:float(abs(mp.mpf(16)**2/225-q[k]**2)) for k in K})
ft=lambda t:t**2+mp.sin(t); ftp=lambda t:2*t+mp.cos(t); fs=lambda s:s**2+mp.e**s; fsp=lambda s:2*s+mp.e**s
x=mp.mpf('0.2'); out['t2']={}
for a1,a2 in [(0.5,0.5),(0.2,0.8)]:
    Ex=ex_scipy(a1,0.2,lambda t:t**2+np.sin(t))*ex_scipy(a2,0.2,lambda s:s**2+np.exp(s)); print('T2 exact scipy',a1,a2,repr(Ex))
    Em=wint(mp.mpf(a1),1-x,lambda u:ft(x+u))*wint(mp.mpf(a2),1-x,lambda u:fs(x+u))
    rows=[]
    for N in [8,16,32,64]:
        q1=Q(rules(mp.mpf(a1),x,N),x,ft,ftp); q2=Q(rules(mp.mpf(a2),x,N),x,fs,fsp)
        rows.append({k:float(abs(Em-q1[k]*q2[k])) for k in K})
    out['t2'][f'{a1},{a2}']=rows
json.dump(out,open('verify.json','w'),indent=1)
old=json.load(open('results_tables.json'))
worst=0
for i,r in enumerate(out['t1']):
    for k in K: worst=max(worst,abs(r[k]/old['t1'][i][k]-1))
for key,rows in out['t2'].items():
    ok=[kk for kk in old['t2'] if abs(float(kk.split(',')[0])-float(key.split(',')[0]))<1e-9][0]
    for i,r in enumerate(rows):
        for k in K: worst=max(worst,abs(r[k]/old['t2'][ok]['rows'][i][k]-1))
print('max relative difference between the two independent computations:',worst)
