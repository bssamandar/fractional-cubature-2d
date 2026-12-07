# Nodal comparison method (Reviewer 2, comment 2): fractional product integration with piecewise
# quadratic interpolation on pairs of cells (fractional product Simpson-type rule), N even.
import mpmath as mp
def w_pq(a, L, N):
    assert N % 2 == 0
    a = mp.mpf(a); h = mp.mpf(L) / N; w = [mp.mpf(0)] * (N + 1)
    for k in range(N // 2):
        u = [(2 * k + j) * h for j in range(3)]
        m = [(u[2] ** (a + p) - u[0] ** (a + p)) / (a + p) for p in range(3)]  # int_{u0}^{u2} u^(a-1) u^p du
        for j in range(3):
            o = [u[i] for i in range(3) if i != j]; den = (u[j] - o[0]) * (u[j] - o[1])
            # l_j(u) = (u^2 - (o0+o1) u + o0 o1)/den
            w[2 * k + j] += (m[2] - (o[0] + o[1]) * m[1] + o[0] * o[1] * m[0]) / den
    return w
if __name__ == '__main__':
    from ocf import wint
    mp.mp.dps = 30
    for an in ['0.2', '0.5', '0.8']:
        a = mp.mpf(an); W = w_pq(a, 1, 8); t = [mp.mpf(i) / 8 for i in range(9)]
        print(an, [mp.nstr(abs(sum(W[i] * t[i] ** p for i in range(9)) - wint(a, 1, lambda s: s ** p)), 3) for p in range(4)])
        for fn, f in [('sin', mp.sin), ('t3', lambda s: s ** 3)]:
            ex = wint(a, 1, f); e = []
            for N in [16, 32, 64, 128]:
                W = w_pq(a, 1, N); e.append(abs(ex - sum(W[i] * f(mp.mpf(i) / N) for i in range(N + 1))))
            print('  ', fn, [mp.nstr(x, 3) for x in e], [mp.nstr(mp.log(e[k - 1] / e[k], 2), 3) for k in range(1, 4)])
