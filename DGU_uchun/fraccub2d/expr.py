"""Foydalanuvchi kiritgan f(t,s) ifodasini xavfsiz o'qish va hosilalarini sympy bilan olish."""
import sympy as sp
from sympy.parsing.sympy_parser import (parse_expr, standard_transformations,
                                        implicit_multiplication_application, convert_xor)

t, s = sp.symbols("t s", real=True)
_ALLOWED = {name: getattr(sp, name) for name in
            ["sin", "cos", "tan", "exp", "log", "sqrt", "sinh", "cosh", "tanh",
             "atan", "asin", "acos", "pi", "E", "Abs"]}
_ALLOWED.update(t=t, s=s, e=sp.E, ln=sp.log, abs=sp.Abs)
_TR = standard_transformations + (implicit_multiplication_application, convert_xor)


def parse(text):
    """Matnni sympy ifodasiga aylantiradi; faqat t, s va ruxsat etilgan funksiyalar."""
    if not text.strip():
        raise ValueError("f(t,s) ifodasi bo'sh")
    if any(ch in text for ch in "_;[]{}\\'\"") or "lambda" in text:
        raise ValueError("Ifodada ruxsat etilmagan belgi bor")
    expr = parse_expr(text, local_dict=dict(_ALLOWED), global_dict={"Integer": sp.Integer,
                      "Float": sp.Float, "Rational": sp.Rational, "Symbol": sp.Symbol},
                      transformations=_TR)
    extra = expr.free_symbols - {t, s}
    if extra:
        raise ValueError("Noma'lum o'zgaruvchi: " + ", ".join(sorted(map(str, extra))))
    return expr


def build(text):
    """(f, (ft, fs, fts), sympy ifodalar) - numpy funksiyalari."""
    e = parse(text)
    es = [e, sp.diff(e, t), sp.diff(e, s), sp.diff(e, t, s)]
    fn = [sp.lambdify((t, s), q, "numpy") for q in es]
    return fn[0], tuple(fn[1:]), es
