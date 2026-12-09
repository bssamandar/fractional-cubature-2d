"""Dastur natijalarini maqoladagi qiymatlar bilan solishtirish: python test_fraccub2d.py"""
import numpy as np
from scipy.special import gamma
from fraccub2d import core, expr

def check(name, got, want, rtol=2e-3):
    ok = abs(got - want) <= rtol * abs(want)
    print(f"{'OK ' if ok else 'XATO'} {name}: {got:.4e} (maqolada {want:.4e})")
    return ok

ok = True
# 1-jadval: f1, [0,1]^2, alpha=0.5, N=M=10 (xatolar J uchun, ya'ni Gamma ga ko'paytirilgan)
f, fd, _ = expr.build("(1-t)^2*(1-s)^2")
p = dict(x=0, y=0, b1=1, b2=1, a1=0.5, a2=0.5, N=10, M=10)
g = gamma(0.5) ** 2
ex = (16 / 15) ** 2
for m, want in [("rect", 2.534e-1), ("trap", 6.663e-3), ("ocf", 4.999e-3), ("gecf", 3.816e-6), ("ocfd", 3.816e-6)]:
    ok &= check("1-jadval " + m, abs(core.cubature(m, f, p, fd)[0] * g - ex), want)
ok &= check("etalon qiymat f1", core.reference(f, p)[0] * g, ex, 1e-12)
# 2-jadval: f2, [0.2,1]^2, alpha=(0.5,0.5), N=M=16
f, fd, _ = expr.build("(t^2+sin(t))*(s^2+exp(s))")
p = dict(x=0.2, y=0.2, b1=1, b2=1, a1=0.5, a2=0.5, N=16, M=16)
ex = 4.36045095842819
for m, want in [("trap", 3.530e-3), ("ocf", 1.756e-3), ("pq", 2.160e-6), ("gecf", 4.308e-6), ("ocfd", 1.159e-6)]:
    ok &= check("2-jadval " + m, abs(core.cubature(m, f, p, fd)[0] * g - ex), want)
ok &= check("etalon qiymat f2", core.reference(f, p)[0] * g, ex, 1e-12)
print("\nHammasi to'g'ri" if ok else "\nFarq topildi")
raise SystemExit(0 if ok else 1)
