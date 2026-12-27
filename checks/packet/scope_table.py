# Scope-audit stage: independent recomputation of draft v1 Table 1 (central eps at delta = 1e-6).
# Different formula from checks/gain.py. gain.py sums the (C, A, Delta) count pair over c in a 12-sd window.
# Here: the reference pair with clone probability q is the shuffle of one report from (e,1,0)/(e+1) or (1,e,0)/(e+1)
# and n-1 reports from omega = (q/2, q/2, 1-q); as in Lemma 3 of the draft (which is the case q = 2/(e+1)),
#     H_a = (2 / ((e+1) q n)) * E[ ((e-a) J - (a e - 1) L)_+ ],   (J, L, n-J-L) ~ Multinomial(n; q/2, q/2, 1-q).
# Sums: every j for each m = J+L; m over all values with Bin(n,q) mass above 1e-60 (the dropped mass changes H_a by < 1e-50).
# Floats (numpy float64). Run: python3 -I scope_table.py
import numpy as np, math, json, sys

def make(n):
    lf = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n + 1, dtype=np.float64)))))  # log factorials
    def H(e, q, a):
        s = (e - 1.0) * (a + 1.0); c = a * e - 1.0; tot = 0.0
        ms = np.arange(0, n + 1)
        logpm = lf[n] - lf[ms] - lf[n - ms] + ms * math.log(q) + (n - ms) * math.log1p(-q)
        for m in ms[logpm > math.log(1e-60)]:
            j0 = int(math.floor(c * m / s)) + 1          # positive part needs s*j - c*m > 0
            if j0 > m: continue
            js = np.arange(j0, m + 1)
            logb = lf[m] - lf[js] - lf[m - js] - m * math.log(2.0)
            tot += math.exp(logpm[m]) * float(np.sum(np.exp(logb) * (s * js - c * m)))
        return 2.0 * tot / ((e + 1.0) * q * n)
    return H

def eps_at(Hfun, eps0, target=1e-6):
    lo, hi = 0.0, eps0
    if Hfun(math.exp(hi)) > target: return eps0
    for _ in range(46):
        mid = (lo + hi) / 2
        if Hfun(math.exp(mid)) > target: lo = mid
        else: hi = mid
    return hi

def rr2_eps(n, eps0, target=1e-6):
    """Binary randomized response, X0 = (0,..,0), X1 = (1,0,..,0): the number of ones is Bin(n, 1/(e+1)) under X0 and
    Bin(n-1, 1/(e+1)) + Bern(e/(e+1)) under X1. Smallest eps with max(H(S0||S1), H(S1||S0)) <= target: a LOWER bound on
    what any bound valid for every eps0-DP randomizer can give at this (n, eps0, delta)."""
    e = math.exp(eps0); p = 1.0 / (e + 1.0)
    lf = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n + 1, dtype=np.float64)))))
    j = np.arange(0, n + 1)
    def binpmf(N, jj):
        out = np.zeros(len(jj)); ok = (jj >= 0) & (jj <= N); x = jj[ok]
        out[ok] = np.exp(lf[N] - lf[x] - lf[N - x] + x * math.log(p) + (N - x) * math.log1p(-p)); return out
    s0 = binpmf(n, j); s1 = (1 - e * p) * binpmf(n - 1, j) + e * p * binpmf(n - 1, j - 1)
    d = lambda eps: max(float(np.maximum(s0 - math.exp(eps) * s1, 0).sum()), float(np.maximum(s1 - math.exp(eps) * s0, 0).sum()))
    lo, hi = 0.0, eps0
    if d(hi) > target: return eps0
    for _ in range(46):
        mid = (lo + hi) / 2
        if d(mid) > target: lo = mid
        else: hi = mid
    return hi

packet = {(r["n"], r["eps0"]): r for r in json.load(open(sys.argv[1]))}
rows = []
for n in (1000, 10000):
    H = make(n)
    for eps0 in (0.5, 1, 2, 3, 4, 5):
        e = math.exp(eps0)
        old = eps_at(lambda a: H(e, 1 / e, a), eps0); new = eps_at(lambda a: H(e, 2 / (e + 1), a), eps0); low = rr2_eps(n, eps0)
        pk = packet[(n, eps0)]
        row = dict(n=n, eps0=eps0, old=round(old, 6), new=round(new, 6), ratio=round(old / new, 4), rr2_lower=round(low, 6),
                   asymptotic_ratio=round(math.sqrt(2 * e / (e + 1)), 4),
                   matches_packet=(round(old, 4) == pk["old"] and round(new, 4) == pk["new"] and abs(round(old / new, 3) - pk["ratio"]) < 1.5e-3))
        rows.append(row); print(row, flush=True)
json.dump(rows, open("scope_table.json", "w"), indent=1)
print("all 12 rows match checks/gain.json to the printed digits:", all(r["matches_packet"] for r in rows))
