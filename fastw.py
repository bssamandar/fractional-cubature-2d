"""float64 / numpy versions of the 1D weights (closed forms), used for timing."""
import numpy as np
from scipy.special import hyp1f1, gamma

def trap(a, L, N):
    h = L / N; i = np.arange(N + 1, dtype=float); k = h ** a / (a * (a + 1))
    c = np.empty(N + 1); c[0] = k
    ii = i[1:N]
    c[1:N] = k * ((ii + 1) ** (a + 1) - 2 * ii ** (a + 1) + (ii - 1) ** (a + 1))
    c[N] = k * ((N - 1) ** (a + 1) + N ** a * (a + 1 - N))
    return c

def rect(a, L, N):
    h = L / N; i = np.arange(N, dtype=float)
    return np.append(h ** a / a * ((i + 1) ** a - i ** a), 0.0)

def _d1(F, g, h):
    N = len(F) - 1; E = np.exp(2 * h); eh = np.exp(h); k = 2 / (1 - E)
    c = np.empty(N + 1)
    c[0] = k * (F[0] - eh * F[1] + g * (1 - E) / 4)
    c[1:N] = k * ((1 + E) * F[1:N] - eh * (F[0:N - 1] + F[2:N + 1]))
    c[N] = k * (eh * (eh * F[N] - F[N - 1]) + g * np.exp(N * h) * (1 - E) / 4)
    return c

def ocf10(a, L, N):
    h = L / N; tau = h * np.arange(N + 1)
    M = lambda z: hyp1f1(a, a + 1, z)
    S = lambda t, c: c ** a / (2 * a) * (np.exp(t) * M(-c) - np.exp(-t) * M(c))
    F = S(tau, tau) - S(tau, L) / 2
    g = L ** a / a * M(-L)
    return _d1(F, g, h)

def deriv(a, L, N, CL=None):
    h = L / N; tau = h * np.arange(N + 1)
    if CL is None: CL = trap(a, L, N)
    M = lambda z: hyp1f1(a, a + 1, z)
    K = lambda t, c: c ** a / (2 * a) * (np.exp(t) * M(-c) + np.exp(-t) * M(c))
    I = K(tau, tau) - K(tau, L) / 2 - tau ** a / a + L ** a / (2 * a)
    d = tau[:, None] - tau[None, :]
    G2p = np.sign(d) / 2 * (np.cosh(d) - 1)
    F = G2p @ CL - I
    g = CL @ np.exp(-tau) - L ** a / a * M(-L)
    return _d1(F, g, h), CL

def gregory(CL, CW, h):
    N = len(CL) - 1; w = CL.copy(); c = CW / (2 * h)
    w[0] += -3 * c[0]; w[1] += 4 * c[0]; w[2] += -c[0]
    w[2:N + 1] += c[1:N]; w[0:N - 1] -= c[1:N]
    w[N] += 3 * c[N]; w[N - 1] += -4 * c[N]; w[N - 2] += c[N]
    return w
