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
| `greg4.py` | Fourth-order difference matrix; 2D-GECF weights (4.2) | (4.2) |
| `exp.py` | f1, f2, f3 for FRect, FTrap, OCF, OCF-D and the second-order Gregory variant | Tables 1–2 |
| `pq2d.py`, `g4_2d.py`, `g4_extra.py` | FPQ and 2D-GECF (fourth-order) on f1, f2, f3 and the model problem; bound (4.4) for 2D-GECF | Tables 1–3, Remark 4.4 |
| `app_conv.py` | Model problem (5.1), N = 8,…,64 (FTrap, OCF, OCF-D, second-order Gregory variant) | Table 3 |
| `app2.py` | Model problem at N = 32 in double precision, CPU time, QMC after the substitution | Table 4 |
| `bound.py`, `chk_normJ.py` | Value of the error bound (4.4) vs. actual error; independent check of the dual norm of J | Remark 4.4 |
| `order1d.py` | 1D observed orders | Remark 4.4 |
| `norms.py`, `verify_norm.py` | Minimized 1D error norms (two independent formulas) | Remark 3.2 |
| `dprec.py`, `dprec_interval.py` | Accuracy of the closed form in double precision vs N, on [0,1] and on the short interval [0.9,1] | Remark 3.2 |
| `verify.py`, `verify_app_conv.py` | Independent recomputation of Tables 1–3 (second route: direct solves, direct quadrature, `scipy` exact values) | checks |
| `results/` | JSON output of the runs used in the paper | |

In `exp.py`, `app_conv.py` and the `verify*.py` scripts, the key `greg` is the second-order Gregory variant of the first version (Remark 4.2 of the paper). The 2D-GECF columns of the paper (fourth-order differences) come from `g4_2d.py` and `g4_extra.py`.

## How to run

Run the scripts from this folder. Each script prints its results and writes a `results_*.json` file into the current folder (copies of these files from our runs are in `results/`).

```
python exp.py              # Tables 1-2  -> results_tables.json
python verify.py           # needs results_tables.json from exp.py
python pq2d.py             # FPQ columns
python g4_2d.py            # 2D-GECF columns (f2, model problem)
python g4_extra.py         # 2D-GECF on f1, f3, bound (4.4)
python app_conv.py         # Table 3 -> results_app_conv.json
python verify_app_conv.py  # independent check of Table 3
python app2.py             # Table 4 (double precision, timing, QMC)
python bound.py            # Remark 4.4
python order1d.py          # Remark 4.4
python norms.py            # Remark 3.2
python dprec.py            # Remark 3.2
python dprec_interval.py   # Remark 3.2
```

CPU times depend on the machine; QMC results depend on the scrambling seed.

## License

MIT (see `LICENSE`).
