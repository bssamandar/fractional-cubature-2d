# Reviewer 2, comment 1: value of bound (4.3) vs actual error, f1=(1-t)^2(1-s)^2 on [0,1]^2, alpha1=alpha2=0.5, (x,y)=(0,0)
import mpmath as mp, json
from ocf import G1, G2p, wint, w_deriv_closed, gregory
mp.mp.dps = 25
G2 = lambda t: mp.sign(t) / 2 * (mp.sinh(t) - t)
a = mp.mpf('0.5'); L = mp.mpf(1)
ww = wint(a, L, lambda u: wint(a, L, lambda v: G2(u - v), [u]))
def nsq(N, c, d):
    """(lam, lam*G2) for lam = w - sum c_i delta_{t_i} + sum d_i delta'_{t_i}, t_i = i h  (lam must vanish on P2)."""
    h = L / N; s = ww
    for i in range(N + 1):
        if c[i]: s -= 2 * c[i] * wint(a, L, lambda u: G2(i * h - u), [i * h])
        if d[i]: s -= 2 * d[i] * wint(a, L, lambda u: G2p(i * h - u), [i * h])
        for j in range(N + 1):
            dd = h * (i - j); s += c[i] * c[j] * G2(dd) - 2 * c[i] * d[j] * G2p(dd) - d[i] * d[j] * G1(dd)
    return s
# Lagrange basis of P2=span{1,e^-t} on T2={0,L}
l0 = lambda t: (mp.e ** (-t) - mp.e ** (-L)) / (1 - mp.e ** (-L))
lL = lambda t: (1 - mp.e ** (-t)) / (1 - mp.e ** (-L))
def full_norm(N, c, d, fun_on):
    """full H_2^* norm of ell = J - sum c delta + sum d delta' (general ell, not nec. vanishing on P2)."""
    p0 = fun_on(l0); pL = fun_on(lL)        # ell(l0), ell(lL)
    c2 = list(c); c2[0] += p0; c2[N] += pL  # lam = ell - ell(l0) delta_0 - ell(lL) delta_L
    return mp.sqrt(p0 ** 2 + pL ** 2 + nsq(N, c2, d))
Jf = lambda f: wint(a, L, f)
nJ = full_norm(1, [0, 0], [0, 0], Jf)        # ||J||_*  (N irrelevant)
g = lambda t: (1 - t) ** 2
fnorm = (g(0) ** 2 + g(1) ** 2 + mp.quad(lambda t: (2 + (-2 * (1 - t))) ** 2, [0, 1]))  # ||g||^2_{H2}; ||f1||=||g||^2
Jex = (mp.gamma(3) * mp.gamma(a) / mp.gamma(a + 3)) ** 2
res = {'normJ': float(nJ), 'normf': float(fnorm)}
for N in [10, 20, 40]:
    CW, CL = w_deriv_closed(a, 0, 1, N); h = L / N; t = [i * h for i in range(N + 1)]
    # OCF-D: ell = J - sum CL delta - sum CW delta'  ->  d = -CW in the convention (ell,phi)=int w phi - sum c phi - sum d' ...
    funD = lambda f: Jf(f) - sum(CL[i] * f(t[i]) + CW[i] * mp.diff(f, t[i]) for i in range(N + 1))
    nD = full_norm(N, CL, CW, funD)
    G = gregory(CL, CW, h)
    funG = lambda f: Jf(f) - sum(G[i] * f(t[i]) for i in range(N + 1))
    nG = full_norm(N, G, [0] * (N + 1), funG)
    qD = sum(CL[i] * g(t[i]) - CW[i] * 2 * (1 - t[i]) for i in range(N + 1)); qG = sum(G[i] * g(t[i]) for i in range(N + 1))
    bD = (2 * nD * nJ + nD ** 2) * fnorm; bG = (2 * nG * nJ + nG ** 2) * fnorm
    res[N] = dict(nD=float(nD), nG=float(nG), boundD=float(bD), boundG=float(bG), errD=float(abs(Jex - qD ** 2)), errG=float(abs(Jex - qG ** 2)))
    print(N, {k: '%.4e' % v for k, v in res[N].items()}, flush=True)
print('normJ', nJ, 'normf', fnorm)
json.dump(res, open('results_bound.json', 'w'), indent=1)
