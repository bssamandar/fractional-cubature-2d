# Tensor-product optimal and Gregory-type cubature for 2D mixed Riemann–Liouville integrals

Python code for all numerical results in

> S.S. Babaev, U.N. Khayriev, G.Sh. Choriyeva, O.B. Farmonov,
> *High-order tensor-product optimal and Gregory-type cubature formulas for two-dimensional
> right-sided mixed Riemann–Liouville fractional integrals*, Results in Applied Mathematics (submitted).

All 2D rules are tensor products of 1D rules, so the code computes 1D weights and combines them.
High-precision computations use `mpmath` (30–40 digits); timings use `numpy`/`scipy` in double precision.

## Install

```
pip install -r requirements.txt
```

Tested with Python 3.13, mpmath 1.4, numpy 2.5, scipy 1.18.

## Files

| File | Purpose | Paper |
|---|---|---|
| `ocf.py` | All 1D weights in high precision: fractional rectangle/trapezoid, W2^(1,0)-optimal (direct solve), optimal derivative weights (direct solve of the Lagrange system and closed form (3.6)–(3.9)), second-order Gregory weights | Theorem 3.1 |
| `fastw.py` | Double-precision closed forms (for timing) | Table 4 |
| `pq.py` | Product integration with piecewise quadratic interpolation (FPQ) | Tables 2–4 |
| `greg4.py` | Fourth-order difference matrix and 2D-GECF weights | (4.2) |
| `exp.py` | Test functions f1, f2, f3 | Tables 1–2 |
| `pq2d.py`, `g4_2d.py`, `g4_extra.py` | FPQ and GECF on f1, f2, f3 and the model problem | Tables 1–3 |
| `app_conv.py` | Model problem (5.1), N = 8,…,64 | Table 3 |
| `app2.py` | Model problem at N = 32 in double precision, CPU time, QMC after the substitution | Table 4 |
| `bound.py`, `chk_normJ.py` | Value of the error bound (4.4) vs. actual error; independent check of the dual norm of J | Remark 4.4 |
| `order1d.py` | 1D observed orders | Remark 4.4 |
| `norms.py`, `verify_norm.py` | Minimized 1D error norms (two independent formulas) | Remark 3.2 |
| `dprec.py` | Accuracy of the closed form in double precision vs N | Remark 3.2 |
| `verify.py`, `verify_app_conv.py` | Independent recomputation of Tables 1–3 | checks |
| `results/` | JSON output of the runs used in the paper | |

Run any script from this folder, e.g. `python exp.py`. Each script prints its results and writes a `results_*.json` file.
CPU times depend on the machine; QMC results depend on the scrambling seed.

## License

MIT (see `LICENSE`).
