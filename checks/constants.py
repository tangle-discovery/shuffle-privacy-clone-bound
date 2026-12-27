#!/usr/bin/env python3
"""Symbolic and numeric checks of the constants in Sections 4 and 5 of the paper.
Needs sympy and mpmath.   Run:  python3 constants.py
"""
import itertools
from fractions import Fraction as F

import mpmath as mp
import sympy as sp

th = sp.symbols("theta", positive=True)

# 1. Vertex laws on the hexagon with mean (1, 1): value of E (U0 - U1)^2  (Step 6 of the proof of Theorem 4.1)
V = {"p1": (th, 1), "p2": (1, th), "p3": (th, th), "p4": (1 / th, 1 / th), "p5": (1, 1 / th), "p6": (1 / th, 1)}
found = {}
for size in (2, 3):
    for sup in itertools.combinations(sorted(V), size):
        w = sp.symbols("w0:%d" % size)
        eqs = [sum(w) - 1] + [sum(w[i] * V[sup[i]][c] for i in range(size)) - 1 for c in (0, 1)]
        sol = sp.solve(eqs, w, dict=True)
        if len(sol) != 1:
            continue
        ws = [sp.simplify(sol[0][x]) for x in w]
        # keep supports whose weights are all positive for theta > 1 (tested at three values of theta)
        if all(all(wi.subs(th, t) > 0 for wi in ws) for t in (sp.Rational(3, 2), 2, 7)):
            val = sp.factor(sp.simplify(sum(ws[i] * (V[sup[i]][0] - V[sup[i]][1]) ** 2 for i in range(size))))
            found[sup] = val
            print("   support", sup, " weights", [sp.factor(x) for x in ws], "  E(U0-U1)^2 =", val)
expected = {("p3", "p4"): 0, ("p2", "p5"): (th - 1) ** 2 / th, ("p1", "p6"): (th - 1) ** 2 / th,
            ("p1", "p2", "p4"): 2 * (th - 1) ** 2 / (th + 2), ("p3", "p5", "p6"): 2 * (th - 1) ** 2 / (th * (2 * th + 1))}
assert set(found) == set(expected), found.keys()
assert all(sp.simplify(found[k] - expected[k]) == 0 for k in expected)
print("1. vertex laws: the five supports and their values are as stated; J* = (theta-1)^2 max{1/theta, 2/(theta+2)}")

# 2. brute-force confirmation of J* by linear programming over the six vertices, at rational theta
def jstar(t):
    return (t - 1) ** 2 * max(F(1) / t, F(2) / (t + 2))
for t in (F(11, 10), F(3, 2), F(2), F(3), F(8)):
    pts = [(t, F(1)), (F(1), t), (t, t), (1 / t, 1 / t), (F(1), 1 / t), (1 / t, F(1))]
    best = F(0)
    for size in (2, 3):
        for sup in itertools.combinations(range(6), size):
            w = sp.symbols("w0:%d" % size)
            eqs = [sum(w) - 1] + [sum(w[i] * sp.Rational(pts[sup[i]][c].numerator, pts[sup[i]][c].denominator)
                                      for i in range(size)) - 1 for c in (0, 1)]
            for sol in sp.solve(eqs, w, dict=True):
                if len(sol) == size and all(sol[x] >= 0 for x in w):
                    val = sum(sol[w[i]] * sp.Rational((pts[sup[i]][0] - pts[sup[i]][1]).numerator,
                                                      (pts[sup[i]][0] - pts[sup[i]][1]).denominator) ** 2 for i in range(size))
                    best = max(best, F(int(sp.numer(val)), int(sp.denom(val))))
    assert best == jstar(t), (t, best, jstar(t))
print("2. maximum over all vertex laws with mean (1,1) equals J*(theta) at theta = 11/10, 3/2, 2, 3, 8")

# 3. the first-order variance of the reference pair of Theorem 1.1: Var(nu_1) = 2 (theta-1)^2/(theta+1)
var_nu = ((th - 1) ** 2 + (1 - th) ** 2) / (th + 1)
assert sp.simplify(var_nu - 2 * (th - 1) ** 2 / (th + 1)) == 0
assert sp.simplify(var_nu / ((th - 1) ** 2 / th) - 2 * th / (th + 1)) == 0
assert sp.simplify(var_nu / (2 * (th - 1) ** 2 / (th + 2)) - (th + 2) / (th + 1)) == 0
print("3. Var(nu_1)/J* = 2 theta/(theta+1) for theta <= 2 and (theta+2)/(theta+1) for theta >= 2; both are 4/3 at theta = 2")

# 4. arithmetic in the proof of Theorem 5.1 (a)
kap = 12 * th ** 2 * (th ** 2 - 1) * (th - 1)
assert sp.simplify(3 * th * (th ** 2 - 1) * (2 * th * (th - 1)) / kap - sp.Rational(1, 2)) == 0
assert sp.simplify(2 * th * (th - 1) ** 2 / kap - (th - 1) / (6 * th * (th ** 2 - 1))) == 0
print("4. 3 theta (theta^2-1) b n / kappa = 1/2 at b = 2 theta (theta-1)/n;  sqrt(2) exp(5/6) =",
      mp.nstr(mp.sqrt(2) * mp.e ** (mp.mpf(5) / 6), 6), "< 3.26;  exp(1/4) =", mp.nstr(mp.e ** 0.25, 6), "< 1.29")
assert mp.sqrt(2) * mp.e ** (mp.mpf(5) / 6) < 3.26 and mp.e ** 0.25 < 1.29
assert mp.log(2) / 2 - mp.mpf(1) / 2 < -mp.mpf(1) / 8      # Chernoff: P(B <= mean/2) <= exp(-mean/8)

# 5. Corollary 5.2 (ii): the Gaussian-profile inverse at delta = c/sqrt(n)
def prof(t):
    return mp.npdf(t) - t * mp.ncdf(-t)
J = jstar(F(2))
sqJ = mp.sqrt(mp.mpf(J.numerator) / J.denominator)
c = mp.mpf("0.01")
tc = mp.findroot(lambda t: sqJ * prof(t) - c, 1.5)
print("5. theta = 2: J* =", J, "; sqrt(J*/(2 pi)) =", mp.nstr(sqJ / mp.sqrt(2 * mp.pi), 6),
      "; c = 0.01: t_c =", mp.nstr(tc, 6), ", t_c sqrt(J*) =", mp.nstr(tc * sqJ, 5),
      "; logarithmic form sqrt(2 J* ln(1/c)) =", mp.nstr(mp.sqrt(2 * sqJ ** 2 * mp.log(1 / c)), 5))
assert abs(tc * sqJ - mp.mpf("1.2754")) < 1e-4 and abs(mp.sqrt(2 * sqJ ** 2 * mp.log(1 / c)) - mp.mpf("2.1460")) < 1e-4
assert abs(sqJ / mp.sqrt(2 * mp.pi) - mp.mpf("0.282095")) < 1e-6

# 6. constants quoted in Section 5 at theta = 2
t2 = 2
kap2 = 12 * t2 ** 2 * (t2 ** 2 - 1) * (t2 - 1)
Jf = 0.5
c2 = 2 * t2 * (t2 - 1) / (3 * Jf)
print("6. theta = 2: kappa =", kap2, "; c'' =", round(c2, 4), "; c' = kappa/J* + c'' =", round(kap2 / Jf + c2, 2),
      "; c(theta) = 2(theta-1)sqrt(theta J*) + 2 theta(theta-1) =", 2 * (t2 - 1) * (t2 * Jf) ** 0.5 + 2 * t2 * (t2 - 1))
print("RESULT ok")
