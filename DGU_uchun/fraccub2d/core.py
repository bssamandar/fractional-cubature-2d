"""Hisoblash yadrosi (FracCub2D).

O'ng tomonli aralash Riman-Liuvill kasr integrali
    I f(x,y) = 1/(G(a1) G(a2)) * int_x^b1 int_y^b2 (t-x)^(a1-1) (s-y)^(a2-1) f(t,s) ds dt
tenzor ko'paytma kubatura formulalari bilan hisoblanadi.

1D vaznlar [x, x+L] oraliqda, tugunlar t_i = x + i*h, h = L/N:
  rect  - kasr to'g'ri to'rtburchak formula (chap nuqta)
  trap  - kasr trapetsiya formula
  ocf   - W2^(1,0) fazodagi optimal formula
  pq    - bo'lakli kvadratik interpolyatsiyali product-integration (N juft)
  gecf  - Gregori tipidagi formula (hosilalar 2-tartibli ayirmalar bilan)
  ocfd  - W2^(2,1) fazodagi hosilali optimal formula (vaznlar Kummer funksiyasi orqali)
"""
import time
import numpy as np
from scipy.special import hyp1f1, gamma
from scipy import integrate

METHODS = {
    "rect": "2D-FRect (kasr to'g'ri to'rtburchak)",
    "trap": "2D-FTrap (kasr trapetsiya)",
    "ocf": "2D-OCF (W2^(1,0) optimal)",
    "pq": "2D-FPQ (kvadratik product-integration)",
    "gecf": "2D-GECF (Gregori tipidagi)",
    "ocfd": "2D-OCF-D (hosilali optimal)",
}
DERIV_METHODS = {"ocfd"}


# ---------------------------------------------------------------- 1D vaznlar
def w_rect(a, L, N):
    h = L / N
    i = np.arange(N, dtype=float)
    return np.append(h ** a / a * ((i + 1) ** a - i ** a), 0.0)


def w_trap(a, L, N):
    h = L / N
    i = np.arange(N + 1, dtype=float)
    k = h ** a / (a * (a + 1))
    c = np.empty(N + 1)
    c[0] = k
    ii = i[1:N]
    c[1:N] = k * ((ii + 1) ** (a + 1) - 2 * ii ** (a + 1) + (ii - 1) ** (a + 1))
    c[N] = k * ((N - 1) ** (a + 1) + N ** a * (a + 1 - N))
    return c


def _d1(F, g, h):
    """Diskret D1 operatorining qo'llanilishi."""
    N = len(F) - 1
    E = np.exp(2 * h)
    eh = np.exp(h)
    k = 2 / (1 - E)
    c = np.empty(N + 1)
    c[0] = k * (F[0] - eh * F[1] + g * (1 - E) / 4)
    c[1:N] = k * ((1 + E) * F[1:N] - eh * (F[0:N - 1] + F[2:N + 1]))
    c[N] = k * (eh * (eh * F[N] - F[N - 1]) + g * np.exp(N * h) * (1 - E) / 4)
    return c


def _phi(a, z):
    """Kummer funksiyasi Phi(z) = M(a, a+1, z)."""
    return hyp1f1(a, a + 1, z)


def w_ocf(a, L, N):
    h = L / N
    tau = h * np.arange(N + 1)
    S = lambda t, c: c ** a / (2 * a) * (np.exp(t) * _phi(a, -c) - np.exp(-t) * _phi(a, c))
    F = S(tau, tau) - S(tau, L) / 2
    g = L ** a / a * _phi(a, -L)
    return _d1(F, g, h)


def w_ocfd(a, L, N):
    """Hosilali optimal formula: (tugun vaznlari C^L, hosila vaznlari C^W)."""
    h = L / N
    tau = h * np.arange(N + 1)
    CL = w_trap(a, L, N)
    K = lambda t, c: c ** a / (2 * a) * (np.exp(t) * _phi(a, -c) + np.exp(-t) * _phi(a, c))
    I = K(tau, tau) - K(tau, L) / 2 - tau ** a / a + L ** a / (2 * a)
    d = tau[:, None] - tau[None, :]
    G2p = np.sign(d) / 2 * (np.cosh(d) - 1)
    F = G2p @ CL - I
    g = CL @ np.exp(-tau) - L ** a / a * _phi(a, -L)
    return CL, _d1(F, g, h)


def w_gecf(a, L, N):
    CL, CW = w_ocfd(a, L, N)
    h = L / N
    w = CL.copy()
    c = CW / (2 * h)
    w[0] += -3 * c[0]; w[1] += 4 * c[0]; w[2] += -c[0]
    w[2:N + 1] += c[1:N]; w[0:N - 1] -= c[1:N]
    w[N] += 3 * c[N]; w[N - 1] += -4 * c[N]; w[N - 2] += c[N]
    return w


def w_pq(a, L, N):
    if N % 2:
        raise ValueError("2D-FPQ uchun N juft bo'lishi kerak")
    h = L / N
    w = np.zeros(N + 1)
    for k in range(N // 2):
        u = (2 * k + np.arange(3)) * h
        m = np.array([(u[2] ** (a + p) - u[0] ** (a + p)) / (a + p) for p in range(3)])
        for j in range(3):
            o = np.delete(u, j)
            den = (u[j] - o[0]) * (u[j] - o[1])
            w[2 * k + j] += (m[2] - (o[0] + o[1]) * m[1] + o[0] * o[1] * m[0]) / den
    return w


def weights_1d(method, a, L, N):
    """(tugun vaznlari, hosila vaznlari yoki None)."""
    if method == "rect": return w_rect(a, L, N), None
    if method == "trap": return w_trap(a, L, N), None
    if method == "ocf": return w_ocf(a, L, N), None
    if method == "pq": return w_pq(a, L, N), None
    if method == "gecf": return w_gecf(a, L, N), None
    if method == "ocfd": return w_ocfd(a, L, N)
    raise ValueError(method)


# ---------------------------------------------------------------- tekshiruvlar
def check_params(p, method=None):
    if not (0 < p["a1"] < 1 and 0 < p["a2"] < 1):
        raise ValueError("Kasr tartiblari 0 < alpha < 1 oraliqda bo'lishi kerak")
    if not (p["b1"] > p["x"] and p["b2"] > p["y"]):
        raise ValueError("b1 > x va b2 > y bo'lishi kerak")
    if p["N"] < 4 or p["M"] < 4:
        raise ValueError("N va M kamida 4 bo'lishi kerak")
    if method == "pq" and (p["N"] % 2 or p["M"] % 2):
        raise ValueError("2D-FPQ uchun N va M juft bo'lishi kerak")


def warnings_for(p):
    w = []
    if max(p["N"], p["M"]) > 256:
        w.append("N > 256: ikkilik aniqlikda 2D-OCF-D va 2D-GECF hosila vaznlarida "
                 "yaxlitlash xatosi sezilarli bo'lishi mumkin (maqoladagi Remark 3.2).")
    return w


# ---------------------------------------------------------------- 2D kubatura
def cubature(method, f, p, fd=None):
    """f(T,S) massivlar uchun vektorlashgan funksiya; fd = (ft, fs, fts) hosilalar.
    Natija: (qiymat, ishlatilgan qiymatlar soni, vaqt [s])."""
    check_params(p, method)
    t0 = time.perf_counter()
    L1, L2, N, M = p["b1"] - p["x"], p["b2"] - p["y"], p["N"], p["M"]
    A, Aw = weights_1d(method, p["a1"], L1, N)
    B, Bw = weights_1d(method, p["a2"], L2, M)
    t = p["x"] + L1 / N * np.arange(N + 1)
    s = p["y"] + L2 / M * np.arange(M + 1)
    T, S = np.meshgrid(t, s, indexing="ij")
    v = A @ _grid(f, T, S) @ B
    count = (N + 1) * (M + 1)
    if method in DERIV_METHODS:
        if fd is None:
            raise ValueError("2D-OCF-D uchun xususiy hosilalar kerak")
        ft, fs, fts = fd
        v += Aw @ _grid(ft, T, S) @ B + A @ _grid(fs, T, S) @ Bw + Aw @ _grid(fts, T, S) @ Bw
        count *= 4
    v /= gamma(p["a1"]) * gamma(p["a2"])
    return float(v), count, time.perf_counter() - t0


def _grid(g, T, S):
    r = np.asarray(g(T, S), dtype=float)
    return np.broadcast_to(r, T.shape) if r.shape != T.shape else r


def reference(f, p, tol=1e-13):
    """Etalon qiymat: t-x = L1 v^(1/a1), s-y = L2 w^(1/a2) almashtirish maxsuslikni yo'qotadi,
    keyin adaptiv kvadratura (scipy.integrate.dblquad)."""
    check_params(p)
    a1, a2 = p["a1"], p["a2"]
    L1, L2 = p["b1"] - p["x"], p["b2"] - p["y"]
    g = lambda w, v: float(f(p["x"] + L1 * v ** (1 / a1), p["y"] + L2 * w ** (1 / a2)))
    val, err = integrate.dblquad(g, 0, 1, 0, 1, epsabs=tol, epsrel=tol)
    c = L1 ** a1 * L2 ** a2 / (gamma(a1 + 1) * gamma(a2 + 1))
    return c * val, c * err


def convergence(method, f, p, Ns, exact, fd=None):
    """Ns dagi har bir N=M uchun xatolik va kuzatilgan tartib log2(e_prev/e)."""
    rows = []
    for n in Ns:
        q = dict(p, N=n, M=n)
        v, cnt, tm = cubature(method, f, q, fd)
        e = abs(v - exact)
        order = None
        if rows and rows[-1]["err"] > 0 and e > 0:
            order = float(np.log(rows[-1]["err"] / e) / np.log(n / rows[-1]["N"]))
        rows.append(dict(N=n, value=v, err=e, order=order, count=cnt, time=tm))
    return rows
