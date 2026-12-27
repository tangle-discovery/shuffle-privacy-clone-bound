# How much does the theorem change the privacy number? Central epsilon at delta=1e-6 from the two reference pairs:
#   old (FOCS 2021, proved for every randomizer):  clones ~ Bin(n-1, e^-eps0)
#   new (SODA 2023 Theorem 3.1, now proved for every randomizer): clones ~ Bin(n-1, 2/(e^eps0+1))
import numpy as np, math, json
from math import lgamma, log, exp
def logbinom_pmf(n, k, p): return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + k * log(p) + (n - k) * log1p(-p)
from math import log1p
def delta(n, eps0, q, eps):
    e = math.exp(eps0); a = math.exp(eps); mu = (n - 1) * q; sd = math.sqrt((n - 1) * q * (1 - q)) + 1
    lo = max(0, int(mu - 12 * sd)); hi = min(n - 1, int(mu + 12 * sd)); tot = 0.0
    for c in range(lo, hi + 1):
        pc = math.exp(logbinom_pmf(n - 1, c, q))
        if pc < 1e-18: continue
        s = math.sqrt(c) / 2 + 1; a_lo = max(0, int(c / 2 - 12 * s)); a_hi = min(c + 1, int(c / 2 + 12 * s) + 1)
        k = np.arange(a_lo, a_hi + 1)
        def b(j):  # Bin(c, 1/2) pmf at j (vector), zero outside 0..c
            out = np.zeros(len(j)); ok = (j >= 0) & (j <= c); jj = j[ok]
            out[ok] = np.exp(np.vectorize(lgamma)(c + 1) - np.vectorize(lgamma)(jj + 1) - np.vectorize(lgamma)(c - jj + 1) - c * math.log(2)); return out
        b1 = b(k - 1); b0 = b(k); p0 = (e * b1 + b0) / (e + 1); p1 = (b1 + e * b0) / (e + 1)
        tot += pc * np.maximum(p0 - a * p1, 0).sum()
    return tot
def eps_at(n, eps0, q, target=1e-6):
    lo, hi = 0.0, eps0
    if delta(n, eps0, q, hi) > target: return eps0
    for _ in range(34):
        mid = (lo + hi) / 2
        if delta(n, eps0, q, mid) > target: lo = mid
        else: hi = mid
    return hi
rows = []
for n in (1000, 10000):
    for eps0 in (0.5, 1, 2, 3, 4, 5):
        e = math.exp(eps0); old = eps_at(n, eps0, 1 / e); new = eps_at(n, eps0, 2 / (e + 1))
        rows.append(dict(n=n, eps0=eps0, old=round(old, 4), new=round(new, 4), ratio=round(old / new, 3), clones_old=round((n - 1) / e), clones_new=round(2 * (n - 1) / (e + 1))))
        print(rows[-1], flush=True)
json.dump(rows, open("gain.json", "w"))
