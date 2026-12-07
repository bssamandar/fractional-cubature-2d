import mpmath as mp, json, sys
from ocf import *
mp.mp.dps = 30

def rules(a, x, b, N):
    L = mp.mpf(b) - x; h = L / N
    CW, CL = w_deriv_closed(a, x, b, N)
    return dict(h=h, rect=w_rect(a, L, N), trap=CL, ocf10=w_ocf10(a, L, N), CL=CL, CW=CW, greg=gregory(CL, CW, h))

def apply(R, x, f, fp):
    N = len(R['CL']) - 1; h = R['h']; t = [x + i * h for i in range(N + 1)]
    out = {}
    for k in ['rect', 'trap', 'ocf10', 'greg']:
        out[k] = sum(R[k][i] * f(t[i]) for i in range(N + 1))
    out['ocfd'] = sum(R['CL'][i] * f(t[i]) + R['CW'][i] * fp(t[i]) for i in range(N + 1))
    return out

def exact1(a, x, b, f):
    return wint(a, mp.mpf(b) - x, lambda u: f(x + u))

KEYS = ['rect', 'trap', 'ocf10', 'greg', 'ocfd']
res = {}

# ---- Test 1
a = mp.mpf('0.5'); f = lambda t: (1 - t) ** 2; fp = lambda t: -2 * (1 - t)
J = mp.gamma(3) * mp.gamma(a) / mp.gamma(a + 3); J2 = J * J
print("T1 exact", mp.nstr(J2, 12), "normalised", mp.nstr(J2 / mp.pi, 10))
t1 = []
for N in [10, 20, 40, 80]:
    R = rules(a, 0, 1, N); q = apply(R, 0, f, fp)
    row = {k: float(abs(J2 - q[k] ** 2)) for k in KEYS}; row['N'] = N; t1.append(row)
    print(N, {k: '%.4e' % row[k] for k in KEYS})
res['t1'] = t1

# ---- Test 2
ft = lambda t: t ** 2 + mp.sin(t); ftp = lambda t: 2 * t + mp.cos(t)
fs = lambda s: s ** 2 + mp.e ** s; fsp = lambda s: 2 * s + mp.e ** s
x = mp.mpf('0.2')
t2 = {}
for (a1, a2) in [('0.5', '0.5'), ('0.2', '0.8')]:
    a1 = mp.mpf(a1); a2 = mp.mpf(a2)
    Jx = exact1(a1, x, 1, ft) * exact1(a2, x, 1, fs)
    print("T2", a1, a2, "exact J", mp.nstr(Jx, 15))
    rows = []
    for N in [8, 16, 32, 64]:
        q1 = apply(rules(a1, x, 1, N), x, ft, ftp); q2 = apply(rules(a2, x, 1, N), x, fs, fsp)
        row = {k: float(abs(Jx - q1[k] * q2[k])) for k in KEYS}; row['N'] = N; rows.append(row)
        print(N, {k: '%.4e' % row[k] for k in KEYS})
    t2['%s,%s' % (a1, a2)] = dict(exact=float(Jx), rows=rows)
res['t2'] = t2

# ---- Test 3: e^{-t-s}, N=M=4, at (0,0) and (0.2,0.2), alpha=(0.5,0.5)
t3 = {}
for x0 in [mp.mpf(0), mp.mpf('0.2')]:
    a = mp.mpf('0.5'); f = lambda t: mp.e ** (-t); fp = lambda t: -mp.e ** (-t)
    Je = exact1(a, x0, 1, f) ** 2
    q = apply(rules(a, x0, 1, 4), x0, f, fp)
    t3[str(x0)] = {k: float(abs(Je - q[k] ** 2) / Je) for k in KEYS}
    print("T3 rel err x=", x0, {k: '%.2e' % v for k, v in t3[str(x0)].items()})
res['t3'] = t3
json.dump(res, open('results_tables.json', 'w'), indent=1)
