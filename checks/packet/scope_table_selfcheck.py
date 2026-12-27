# Self-check of scope_table.py's two float routines against exact fractions at small n.
# Run: python3 -I scope_table_selfcheck.py
from fractions import Fraction as F
import math, numpy as np, importlib.util, sys, io, contextlib, json, os
pos = lambda t: t if t > 0 else F(0)
def ref_exact(n, e, q, a):
    tot = F(0)
    for c in range(n):
        pc = F(math.comb(n - 1, c)) * q ** c * (1 - q) ** (n - 1 - c)
        for a0 in range(c + 2):
            b = lambda j: F(math.comb(c, j), 2 ** c) if 0 <= j <= c else F(0)
            tot += pc * pos((e * b(a0 - 1) + b(a0)) / (e + 1) - a * (b(a0 - 1) + e * b(a0)) / (e + 1))
    return tot
def rr2_exact(n, e, a):
    p = 1 / (e + 1); bn = lambda N, j: F(math.comb(N, j)) * p ** j * (1 - p) ** (N - j) if 0 <= j <= N else F(0)
    s0 = [bn(n, j) for j in range(n + 1)]; s1 = [(1 - e * p) * bn(n - 1, j) + e * p * bn(n - 1, j - 1) for j in range(n + 1)]
    return max(sum(pos(x - a * y) for x, y in zip(s0, s1)), sum(pos(y - a * x) for x, y in zip(s0, s1)))
# float versions, copied in formula from scope_table.py
def make(n):
    lf = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n + 1, dtype=np.float64)))))
    def H(e, q, a):
        s = (e - 1.0) * (a + 1.0); c = a * e - 1.0; tot = 0.0; ms = np.arange(0, n + 1)
        logpm = lf[n] - lf[ms] - lf[n - ms] + ms * math.log(q) + (n - ms) * math.log1p(-q)
        for m in ms[logpm > math.log(1e-60)]:
            j0 = int(math.floor(c * m / s)) + 1
            if j0 > m: continue
            js = np.arange(j0, m + 1); logb = lf[m] - lf[js] - lf[m - js] - m * math.log(2.0)
            tot += math.exp(logpm[m]) * float(np.sum(np.exp(logb) * (s * js - c * m)))
        return 2.0 * tot / ((e + 1.0) * q * n)
    return H
worst = 0.0; pts = 0
for n in (2, 5, 12, 30):
    H = make(n)
    for e in (F(3, 2), F(2), F(5)):
        for q in (1 / e, F(2) / (e + 1)):
            for a in (F(1), F(11, 10), (e + 1) / 2, e - F(1, 10)):
                ex = ref_exact(n, e, q, a); fl = H(float(e), float(q), float(a)); worst = max(worst, abs(float(ex) - fl)); pts += 1
print("reference pair, multinomial float formula vs exact count pair:", pts, "points, largest abs difference", worst)
worst = 0.0; pts = 0
for n in (2, 5, 12, 30):
    lf = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n + 1, dtype=np.float64)))))
    for e in (F(3, 2), F(2), F(5)):
        p = 1.0 / (float(e) + 1.0); j = np.arange(0, n + 1)
        def binpmf(N, jj):
            out = np.zeros(len(jj)); ok = (jj >= 0) & (jj <= N); x = jj[ok]
            out[ok] = np.exp(lf[N] - lf[x] - lf[N - x] + x * math.log(p) + (N - x) * math.log1p(-p)); return out
        s0 = binpmf(n, j); s1 = (1 - float(e) * p) * binpmf(n - 1, j) + float(e) * p * binpmf(n - 1, j - 1)
        for a in (F(1), F(11, 10), (e + 1) / 2, e - F(1, 10)):
            fl = max(float(np.maximum(s0 - float(a) * s1, 0).sum()), float(np.maximum(s1 - float(a) * s0, 0).sum()))
            worst = max(worst, abs(float(rr2_exact(n, e, a)) - fl)); pts += 1
print("binary RR lower-bound pair, float vs exact:", pts, "points, largest abs difference", worst)
