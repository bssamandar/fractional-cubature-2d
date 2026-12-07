# Revised Table 4: N=M=32 in double precision, CPU time; QMC applied after the substitution t-x = L v^(1/alpha)
import numpy as np, mpmath as mp, time, json, platform
from scipy.special import gamma
from scipy.stats import qmc
import fastw, ocf
a1, a2 = 0.4, 0.6; N = 32
pts = np.round(np.arange(10) * 0.1, 10)
q1 = lambda t: (1 - t) ** 2 * np.exp(-t)
q1p = lambda t: (-2 * (1 - t) - (1 - t) ** 2) * np.exp(-t)
mp.mp.dps = 30
def ex1(a, x):
    return float(ocf.wint(mp.mpf(a), 1 - mp.mpf(x), lambda u: (1 - mp.mpf(x) - u) ** 2 * mp.e ** (-(mp.mpf(x) + u))))
E1 = np.array([ex1(a1, x) for x in pts]); E2 = np.array([ex1(a2, y) for y in pts])
U = np.outer(E1, E2) / (gamma(a1) * gamma(a2))

def pq(a, L, N):
    h = L / N; w = np.zeros(N + 1)
    for k in range(N // 2):
        u = (2 * k + np.arange(3)) * h
        m = np.array([(u[2] ** (a + p) - u[0] ** (a + p)) / (a + p) for p in range(3)])
        for j in range(3):
            o = np.delete(u, j); den = (u[j] - o[0]) * (u[j] - o[1])
            w[2 * k + j] += (m[2] - (o[0] + o[1]) * m[1] + o[0] * o[1] * m[0]) / den
    return w

def D4T(cw, h):
    """D_h^T cw for the fourth-order difference matrix (5-point stencils)."""
    N = len(cw) - 1; w = np.zeros(N + 1); c = cw / (12 * h)
    fw = np.array([-25, 48, -36, 16, -3.]); f1 = np.array([-3, -10, 18, -6, 1.]); ce = np.array([1, -8, 0, 8, -1.])
    w[0:5] += c[0] * fw; w[0:5] += c[1] * f1
    w[N - 4:N + 1] += -c[N] * fw[::-1]; w[N - 4:N + 1] += -c[N - 1] * f1[::-1]
    for i in range(2, N - 1):
        w[i - 2:i + 3] += c[i] * ce
    return w

def weights(method, a, x):
    L = 1 - x; h = L / N
    if method == 'trap': return fastw.trap(a, L, N), None
    if method == 'ocf10': return fastw.ocf10(a, L, N), None
    if method == 'pq': return pq(a, L, N), None
    cw, cl = fastw.deriv(a, L, N)
    if method == 'greg2': return fastw.gregory(cl, cw, h), None
    if method == 'greg4': return cl + D4T(cw, h), None
    return cl, cw

F = lambda T, S: q1(T) * q1(S)          # integrand evaluated on the full 2D grid (separability not used)
Ft = lambda T, S: q1p(T) * q1(S); Fs = lambda T, S: q1(T) * q1p(S); Fts = lambda T, S: q1p(T) * q1p(S)

def run(method):
    WA = [weights(method, a1, x) for x in pts]; WB = [weights(method, a2, y) for y in pts]
    out = np.empty((10, 10))
    for p, x in enumerate(pts):
        A, Aw = WA[p]; t = x + (1 - x) / N * np.arange(N + 1)
        for r, y in enumerate(pts):
            B, Bw = WB[r]; s = y + (1 - y) / N * np.arange(N + 1)
            T, S = np.meshgrid(t, s, indexing='ij')
            v = A @ F(T, S) @ B
            if Aw is not None:
                v += Aw @ Ft(T, S) @ B + A @ Fs(T, S) @ Bw + Aw @ Fts(T, S) @ Bw
            out[p, r] = v
    return out / (gamma(a1) * gamma(a2))

def qmc_run(m=17, seed=0):
    P = qmc.Sobol(2, scramble=True, seed=seed).random_base2(m)
    out = np.empty((10, 10))
    for p, x in enumerate(pts):
        for r, y in enumerate(pts):
            L1, L2 = 1 - x, 1 - y
            t = x + L1 * P[:, 0] ** (1 / a1); s = y + L2 * P[:, 1] ** (1 / a2)
            out[p, r] = L1 ** a1 / a1 * L2 ** a2 / a2 * (q1(t) * q1(s)).mean()
    return out / (gamma(a1) * gamma(a2))

def timeit(fn, rep):
    ts = []
    for _ in range(rep):
        t0 = time.perf_counter(); r = fn(); ts.append(time.perf_counter() - t0)
    return r, float(np.median(ts))

res = {}
for m in ['trap', 'ocf10', 'pq', 'greg2', 'greg4', 'ocfd']:
    r, t = timeit(lambda: run(m), 20)
    res[m] = dict(err=float(np.max(abs(r - U))), time=t)
for mm in [10, 13, 17]:
    r, t = timeit(lambda: qmc_run(mm), 3)
    errs = [float(np.max(abs(qmc_run(mm, seed=s) - U))) for s in range(5)]
    res['qmc%d' % mm] = dict(err=float(np.max(abs(r - U))), time=t, seeds=errs)
import subprocess
res['cpu'] = subprocess.run("lscpu | grep 'Model name'", shell=True, capture_output=True, text=True).stdout.strip()
print(json.dumps(res, indent=1))
json.dump(res, open('results_app2.json', 'w'), indent=1)
