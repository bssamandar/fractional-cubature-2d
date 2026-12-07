# Remark 3.2: accuracy of the double-precision closed form on [0,1] and on the short interval [0.9,1].
# Measure (same as dprec.py): max|cw_double - cw_exact| / max|cw_exact|; also the component-wise maximum.
import numpy as np, mpmath as mp, json, fastw
from ocf import w_deriv_closed
mp.mp.dps = 30
res = {}
for name, L in [('[0,1]', 1.0), ('[0.9,1]', 0.1)]:
    for an in ['0.2', '0.5', '0.8']:
        for N in [32, 256]:
            cw, cl = fastw.deriv(float(an), L, N)
            # the weights depend only on the length b - x, so the interval [0, L] is used for the reference
            CW, CL = w_deriv_closed(mp.mpf(an), mp.mpf(0), mp.mpf(L), N)
            CWm = np.array([float(c) for c in CW])
            d = np.array([float(mp.mpf(float(cw[i])) - CW[i]) for i in range(N + 1)])
            rel = float(np.max(np.abs(d)) / np.max(np.abs(CWm)))
            comp = float(np.max(np.abs(d) / np.abs(CWm)))
            res['%s_%s_%d' % (name, an, N)] = dict(rel=rel, componentwise=comp)
            print(name, an, N, 'rel. to largest weight %.1e' % rel, ' component-wise max %.1e' % comp, flush=True)
json.dump(res, open('results_dprec_interval.json', 'w'), indent=1)
