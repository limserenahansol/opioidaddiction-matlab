r"""fmt_A.py - the ONE rounding rule of the final PI deck v2 (Part A figures, spec and checker all import this file).

Rule (ANALYSIS_RULES.md section 5 + the checker's fix of 12-09, the 30.2 vs 30.3 case): round HALF-UP on the decimal
value, after the 1e-9 tie rounding used by every test table (so 30.25 -> 30.3, 31.25 -> 31.3, +20.625 -> +20.63).
  p        2 significant digits; p < 0.001 -> mantissa with 1 decimal + 'e-NN' (4.9e-04)
  e        effect (mean difference, mean change, t): 2 decimals, with sign (+12.30, -0.02, 0.00)
  f2       2 decimals without a forced sign (CI bounds, ratios, t)
  m        medians / means / values with units: 3 significant digits
  i        integer (asserted to be whole)
  pct      percent with 0 decimals (0.43 -> 43)
"""
from __future__ import annotations

import math
from decimal import Decimal, ROUND_HALF_UP

Q9 = Decimal("1e-9")


def _d(x, pre=True):
    x = float(x)
    assert math.isfinite(x), x
    d = Decimal(repr(x))
    if pre and abs(x) >= 1e-6:
        d = d.quantize(Q9, rounding=ROUND_HALF_UP)
    return d


def _fixed(d: Decimal, ndec: int) -> str:
    q = Decimal(1).scaleb(-ndec) if ndec > 0 else Decimal(1)
    r = d.quantize(q, rounding=ROUND_HALF_UP)
    s = f"{r:f}"
    if s.startswith("-") and float(r) == 0:
        s = s[1:]
    return s


def _sig(d: Decimal, nsig: int) -> str:
    if d == 0:
        return "0"
    e = math.floor(math.log10(abs(float(d))))
    ndec = nsig - 1 - e
    s = _fixed(d, max(ndec, 0)) if ndec >= 0 else str(int(d.quantize(Decimal(1).scaleb(-ndec), rounding=ROUND_HALF_UP)))
    # rounding up can add a digit (0.0995 -> 0.100, 9.995 -> 10.0): redo at the new magnitude
    e2 = math.floor(math.log10(abs(float(s)))) if float(s) != 0 else e
    if e2 != e:
        ndec = nsig - 1 - e2
        s = _fixed(d, max(ndec, 0))
    return s


def f_p(p) -> str:
    p = float(p)
    assert 0 <= p <= 1 + 1e-12, p
    if p >= 1 - 1e-12:
        return "1.0"
    if p < 0.001:
        d = Decimal(repr(p))
        e = math.floor(math.log10(p))
        mant = (d.scaleb(-e)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
        if mant >= 10:
            mant, e = (mant / 10).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP), e + 1
        if e >= -3:
            return _sig(Decimal(repr(p)), 2)
        return f"{mant:f}e-{abs(e):02d}"
    return _sig(_d(p), 2)


def f_e(x) -> str:
    s = _fixed(_d(x), 2)
    if float(s) == 0:
        return "0.00"
    return s if s.startswith("-") else "+" + s


def f_f2(x) -> str:
    return _fixed(_d(x), 2)


def f_m(x) -> str:
    return _sig(_d(x), 3)


def f_i(x) -> str:
    x = float(x)
    assert abs(x - round(x)) < 1e-9, x
    return str(int(round(x)))


def f_pct(x) -> str:
    return _fixed(_d(100 * float(x)), 0)


FMT = {"p": f_p, "e": f_e, "f2": f_f2, "m": f_m, "i": f_i, "pct": f_pct}


def selftest():
    assert f_m(30.25) == "30.3" and f_m(31.25) == "31.3" and f_m(30.2499999995) == "30.3"
    assert f_e(20.625) == "+20.63" and f_e(-2.625) == "-2.63" and f_e(-0.001) == "0.00"
    assert f_p(0.001953125) == "0.0020" and f_p(0.0390625) == "0.039" and f_p(0.0995) == "0.10"
    assert f_p(1.0) == "1.0" and f_p(0.00048828125) == "4.9e-04" and f_p(0.15) == "0.15"
    assert f_p(0.0009765625) == "9.8e-04" and f_p(2.5e-6) == "2.5e-06"
    assert f_m(142) == "142" and f_m(0.43333) == "0.433" and f_m(28.6666666665) == "28.7" and f_m(0) == "0"
    assert f_m(9.995) == "10.0" and f_m(-17.9) == "-17.9"
    assert f_f2(1.7373737) == "1.74" and f_f2(-0.005) == "-0.01"
    return True


selftest()
