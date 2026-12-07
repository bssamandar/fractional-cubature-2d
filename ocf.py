"""Independent re-implementation of the 1D weights used in the paper.

All 2D rules in the paper are tensor products, so 1D weights are enough.
Interval [x, b], weight w(t) = (t-x)^(alpha-1), nodes t_i = x + i h, h = (b-x)/N.
Weights are computed in high precision with mpmath by solving the
Lagrange (discrete Wiener-Hopf) systems directly, NOT from closed forms.
"""
import mpmath as mp

mp.mp.dps = 40


def G1(t):
    return mp.sign(t) / 2 * mp.sinh(t)


def G2p(t):  # G_2'(t)
    return mp.sign(t) / 2 * (mp.cosh(t) - 1)


def wint(alpha, L, g, pts=()):
    """int_0^L u^(alpha-1) g(u) du (u = t - x), via u = v^(1/alpha) to remove the singularity."""
    a = mp.mpf(alpha)
    L = mp.mpf(L)
    nodes = [mp.mpf(0)] + sorted(mp.mpf(p) ** a for p in pts if 0 < p < L) + [L ** a]
    return mp.quad(lambda v: g(v ** (1 / a)), nodes) / a


def w_rect(alpha, L, N):
    """Fractional left-rectangle product rule: f(t_i) on [t_i, t_{i+1}]."""
    h = mp.mpf(L) / N
    c = [h ** alpha / alpha * ((i + 1) ** alpha - i ** alpha) for i in range(N)]
    return c + [mp.mpf(0)]


def w_trap(alpha, L, N):
    """Fractional trapezoidal product rule = optimal weights in L_2^(1)."""
    h = mp.mpf(L) / N
    k = h ** alpha / (alpha * (alpha + 1))
    c = [k]
    for i in range(1, N):
        c.append(k * ((i + 1) ** (alpha + 1) - 2 * mp.mpf(i) ** (alpha + 1) + (i - 1) ** (alpha + 1)))
    c.append(k * ((N - 1) ** (alpha + 1) + mp.mpf(N) ** alpha * (alpha + 1 - N)))
    return c


def w_trap_paper_CN(alpha, x, b, N):
    """C_N exactly as printed in eq. (3.5) of the submitted paper."""
    h = mp.mpf(b - x) / N
    return ((b - x) ** alpha * (alpha * h + x - b) + h ** alpha * (N - 1) ** (alpha + 1)) / (alpha * (alpha + 1))


def w_ocf10(alpha, L, N):
    """Optimal weights in W_2^(1,0)[x,b] (Hayotov-Babaev LJM 2023), by direct solve.
    min -(l, l*G1) s.t. (l, e^{-t}) = 0  ->
      sum_j C_j G1(h(i-j)) + a e^{-ih} = int w(u) G1(ih - u) du,  sum_j C_j e^{-jh} = int w e^{-u}.
    (x is shifted to 0; e^{-x} factors cancel.)"""
    h = mp.mpf(L) / N
    A = mp.zeros(N + 2, N + 2)
    rhs = mp.zeros(N + 2, 1)
    for i in range(N + 1):
        for j in range(N + 1):
            A[i, j] = G1(h * (i - j))
        A[i, N + 1] = mp.e ** (-i * h)
        A[N + 1, i] = mp.e ** (-i * h)
        rhs[i] = wint(alpha, L, lambda u: G1(i * h - u), [i * h])
    rhs[N + 1] = wint(alpha, L, lambda u: mp.e ** (-u))
    sol = mp.lu_solve(A, rhs)
    return [sol[i] for i in range(N + 1)]


def w_deriv(alpha, L, N, CL=None):
    """Optimal derivative weights C^(W) in W_2^(2,1)[x,b] with C^(L) fixed (sequential optimisation).
    Quadrature:  int w f ~ sum C^L_i f(t_i) + sum C^W_i f'(t_i).
    ||l||^2 = (l, l*G2);  stationarity:
      sum_j C^W_j G1(h(i-j)) + a e^{-ih} = sum_j C^L_j G2'(h(i-j)) - int w(u) G2'(ih - u) du
      sum_j C^W_j e^{-jh} = sum_j C^L_j e^{-jh} - int w e^{-u} du."""
    h = mp.mpf(L) / N
    if CL is None:
        CL = w_trap(alpha, L, N)
    A = mp.zeros(N + 2, N + 2)
    rhs = mp.zeros(N + 2, 1)
    for i in range(N + 1):
        for j in range(N + 1):
            A[i, j] = G1(h * (i - j))
        A[i, N + 1] = mp.e ** (-i * h)
        A[N + 1, i] = mp.e ** (-i * h)
        rhs[i] = sum(CL[j] * G2p(h * (i - j)) for j in range(N + 1)) - wint(alpha, L, lambda u: G2p(i * h - u), [i * h])
    rhs[N + 1] = sum(CL[j] * mp.e ** (-j * h) for j in range(N + 1)) - wint(alpha, L, lambda u: mp.e ** (-u))
    sol = mp.lu_solve(A, rhs)
    return [sol[i] for i in range(N + 1)], CL


def w_deriv_paper(alpha, x, b, N):
    """C^(W) exactly as printed in (3.11)-(3.13) of the submitted paper."""
    h = mp.mpf(b - x) / N
    M = lambda z: mp.hyp1f1(alpha, alpha + 1, z)
    E = mp.e ** (2 * h)
    pre = h ** alpha / (1 - E)
    a = alpha
    c = [pre * ((h * (E + 1) + E - 1) / (a * (a + 1)) + (M(-h) - E * M(h)) / a)]
    for be in range(1, N):
        t1 = (h * mp.e ** h * (be - 1) ** (a + 1) - 2 * h * (1 + E) * mp.mpf(be) ** (a + 1) + h * mp.e ** h * (be + 1) ** (a + 1)) / (a * (a + 1))
        br = ((be + 1) ** a * (M(-h * (be + 1)) + M(h * (be + 1)))
              - mp.e ** h * mp.mpf(be) ** a * (M(-h * be) + mp.e ** (-2 * h) * M(h * be))
              + (be - 1) ** a * (M(-h * (be - 1)) + M(h * (be - 1)))
              - mp.mpf(be) ** a * (1 + E) * M(-h * be))
        c.append(pre * (t1 + mp.e ** h / a * br))
    t1 = (h * mp.e ** h * ((1 - mp.e ** h) * mp.mpf(N) ** (a + 1) + (N - 1) ** (a + 1)) - (1 - E) * mp.mpf(N) ** a * (a * h + x - b)) / (a * (a + 1))
    br = (mp.e ** (-b + x + 2 * h) * ((N - 1) ** a * M(-h * (N - 1)) - mp.mpf(N) ** a * M(-h * N))
          + (N - 1) ** a * M(h * (N - 1)) - mp.mpf(N) ** a * M(h * N))
    c.append(pre * (t1 + mp.e ** (b - x) / a * br))
    return c


def gregory(CL, CW, h):
    """Effective (derivative-free) weights obtained by inserting the finite differences
    (4.1)-(4.3) into the Hermite rule; built generically so it is valid for every N >= 2."""
    N = len(CL) - 1
    w = list(CL)
    for i in range(N + 1):
        c = CW[i] / (2 * h)
        if i == 0:
            st = {0: -3, 1: 4, 2: -1}
        elif i == N:
            st = {N: 3, N - 1: -4, N - 2: 1}
        else:
            st = {i + 1: 1, i - 1: -1}
        for k, v in st.items():
            w[k] += c * v
    return w


def gregory_paper(CL, CW, h):
    """Weights exactly as printed in (4.6) (valid for N >= 5)."""
    N = len(CL) - 1
    t = 2 * h
    w = [None] * (N + 1)
    w[0] = CL[0] - (3 * CW[0] + CW[1]) / t
    w[1] = CL[1] + (4 * CW[0] - CW[2]) / t
    w[2] = CL[2] - (CW[0] - CW[1] + CW[3]) / t
    for b in range(3, N - 2):
        w[b] = CL[b] + (CW[b - 1] - CW[b + 1]) / t
    w[N - 2] = CL[N - 2] + (CW[N] + CW[N - 3] - CW[N - 1]) / t
    w[N - 1] = CL[N - 1] - (4 * CW[N] - CW[N - 2]) / t
    w[N] = CL[N] + (3 * CW[N] + CW[N - 1]) / t
    return w


def norm2_deriv(alpha, L, CL, CW):
    """Squared dual norm (l, l*G2) of the 1D error functional in W_2^(2,1) (for checking optimality)."""
    N = len(CL) - 1
    h = mp.mpf(L) / N
    G2 = lambda t: mp.sign(t) / 2 * (mp.sinh(t) - t)
    ww = mp.quad(lambda u: u ** (alpha - 1) * mp.quad(lambda v: v ** (alpha - 1) * G2(u - v), [0, u, L]), [0, L])
    wd = [wint(alpha, L, lambda u: G2(i * h - u), [i * h]) for i in range(N + 1)]
    wdp = [wint(alpha, L, lambda u: G2p(i * h - u), [i * h]) for i in range(N + 1)]
    s = ww
    for i in range(N + 1):
        s += -2 * CL[i] * wd[i] - 2 * CW[i] * wdp[i]
        for j in range(N + 1):
            d = h * (i - j)
            s += CL[i] * CL[j] * G2(d) - 2 * CL[i] * CW[j] * G2p(d) - CW[i] * CW[j] * G1(d)
    return s


def w_deriv_closed(alpha, x, b, N):
    """Corrected closed form: C^W = D_1 * u_2 with F_2 and g written via Kummer's M(alpha, alpha+1, z)."""
    a = mp.mpf(alpha)
    L = mp.mpf(b - x)
    h = L / N
    E = mp.e ** (2 * h)
    M = lambda z: mp.hyp1f1(a, a + 1, z)
    CL = w_trap(a, L, N)
    K = lambda tau, c: c ** a / (2 * a) * (mp.e ** tau * M(-c) + mp.e ** (-tau) * M(c))

    def I(be):
        tau = be * h
        return K(tau, tau) - K(tau, L) / 2 - tau ** a / a + L ** a / (2 * a)

    F = [sum(CL[j] * G2p(h * (be - j)) for j in range(N + 1)) - I(be) for be in range(N + 1)]
    g = sum(CL[j] * mp.e ** (-j * h) for j in range(N + 1)) - L ** a / a * M(-L)
    c = [2 / (1 - E) * (F[0] - mp.e ** h * F[1] + g * (1 - E) / 4)]
    for be in range(1, N):
        c.append(2 / (1 - E) * ((1 + E) * F[be] - mp.e ** h * (F[be - 1] + F[be + 1])))
    c.append(2 / (1 - E) * (mp.e ** h * (mp.e ** h * F[N] - F[N - 1]) + g * mp.e ** (N * h) * (1 - E) / 4))
    return c, CL
