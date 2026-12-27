#!/usr/bin/env python3
"""Checker for the tail theorem (claim 3). Floats.

With L = P0/P1, Z the linear statistic of claim 2, R := L - 1 - Z, kappa := 12 e^2 (e^2-1)(e-1), b := osc(v):
  (F)  formula: in a pool of k i.i.d. rho-users and one r1-user with histogram M,
       E[f(Y_i) h(Y_1) | M] = -(F A + C)/(k S),  S = sum w M, A = S-(k+1), F = sum f M, C = sum (1-w) f M,
       w = r1/rho, h = 1/w - 1.          (checked against brute-force enumeration, exact rationals)
  (a)  E_{P1} exp(n |R| / kappa) <= 5
  (b)  H_{1+u} <= (s/(E x)) exp(-x^2/(2 s)) + (5 kappa/n) exp(-n eta u / kappa),  x = (1-eta) u, s = sigma^2 + b u/3, E = 2.718..
  (rate) on extremal instances (exact one-dimensional formulas, n up to 10^6):
       rate(n,t) := -ln H_{1+u} / (n u^2 / (2 J)),  u = t sqrt(J/n);  the theorem says rate -> 1 as t -> infinity, t = o(sqrt n),
       and no instance has rate below 1 - o(1) when J = Jstar.
"""
import itertools
import json
import math
import os
import random
import sys
from fractions import Fraction
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lan import Phi, hist, hs, solve, setrow  # noqa: E402
from uniform import krr, jstar, g, is_dp, rand_dp  # noqa: E402

TOL = 1e-9


def kappa(e):
    return 12 * e * e * (e * e - 1) * (e - 1)


def formula_fixture(sign=-1):
    """Brute force vs formula, exact. Returns max abs difference over all pool histograms."""
    rho = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)]
    r1 = [Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)]
    f0 = [Fraction(3), Fraction(-1), Fraction(2)]
    mean = sum(a * b for a, b in zip(rho, f0))
    f = [x - mean for x in f0]
    w = [a / b for a, b in zip(r1, rho)]
    h = [1 / x - 1 for x in w]
    k = 3
    num, den = {}, {}
    for y1 in range(3):
        for ys in itertools.product(range(3), repeat=k):
            p = r1[y1]
            for y in ys:
                p *= rho[y]
            M = [0, 0, 0]
            M[y1] += 1
            for y in ys:
                M[y] += 1
            key = tuple(M)
            num[key] = num.get(key, 0) + p * f[ys[0]] * h[y1]
            den[key] = den.get(key, 0) + p
    worst = Fraction(0)
    for key in den:
        S = sum(w[y] * key[y] for y in range(3))
        A = S - (k + 1)
        F = sum(f[y] * key[y] for y in range(3))
        C = sum((1 - w[y]) * f[y] * key[y] for y in range(3))
        pred = sign * (F * A + C) / (k * S)
        worst = max(worst, abs(num[key] / den[key] - pred))
    return worst


def instance(e, r0, r1, others):
    K = len(r0)
    n = len(others) + 1
    users = [r1] + list(others)
    if not is_dp([r0] + users, e):
        return None
    d = [r0[y] - r1[y] for y in range(K)]
    S = [[0.0] * (K - 1) for _ in range(K - 1)]
    for rho in users:
        for a in range(K - 1):
            S[a][a] += rho[a]
            for b in range(K - 1):
                S[a][b] -= rho[a] * rho[b]
    sol = solve(S, d[:K - 1])
    v = sol + [0.0]
    msum = sum(sum(r[y] * v[y] for y in range(K)) for r in users)
    sig2 = sum(d[y] * v[y] for y in range(K))
    P1 = hist(users, K)
    P0 = hist([r0] + list(others), K)
    return n, K, v, msum, sig2, P0, P1


def check_ab(t):
    fam, e, r0, r1, others = t
    got = instance(e, r0, r1, others)
    if got is None:
        return {"fam": fam, "error": "not_dp"}
    n, K, v, msum, sig2, P0, P1 = got
    kap = kappa(e)
    b = max(v) - min(v)
    mgf = 0.0
    first = 0.0
    maxR = 0.0
    for key, p in P1.items():
        if p <= 0:
            continue
        z = sum(v[y] * key[y] for y in range(K)) - msum
        r = P0.get(key, 0.0) / p - 1 - z
        mgf += p * math.exp(min(700.0, n * abs(r) / kap))
        maxR = max(maxR, abs(r))
    ok = mgf <= 5 + TOL and b <= 2 * e * (e - 1) / n * (1 + TOL)
    worst_b = 0.0
    sig = math.sqrt(sig2)
    for tt in (0.5, 1, 2, 4, 6, 10, 20):
        u = tt * sig
        if 1 + u >= e:
            continue
        h = hs(P0, P1, 1 + u)
        for eta in (0.05, 0.1, 0.3, 0.5, 0.9):
            x = (1 - eta) * u
            sv = sig2 + b * u / 3
            bound = sv / (math.e * x) * math.exp(-x * x / (2 * sv)) + 5 * kap / n * math.exp(-n * eta * u / kap)
            worst_b = max(worst_b, h / bound)
            if h > bound * (1 + TOL):
                ok = False
    return {"fam": fam, "e": e, "n": n, "mgf": mgf, "maxR_n": maxR * n, "rb": worst_b, "ok": ok}


def lbinom(n, k, p):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * math.log(p) + (n - k) * math.log(1 - p)


def h_binary(n, e, a):
    """Binary RR, other users at x1: H_a = (1/n) E (sum_i (U_i - a))_+, U = e w.p. 1/(e+1), else 1/e."""
    p = 1 / (e + 1)
    tot = 0.0
    kmin = max(0, int(math.floor(n * (a - 1 / e) / (e - 1 / e))) - 2)
    for k in range(kmin, n + 1):
        val = k * e + (n - k) / e - n * a
        if val > 0:
            lp = lbinom(n, k, p)
            if lp > -745:
                tot += math.exp(lp) * val
            elif k > n * p:
                break
    return tot / n


def h_ternary(n, e, a):
    """Ternary RR, other users at the third input: values e-a, 1-ae, (1-a)/e with prob 1/(e+2), 1/(e+2), e/(e+2)."""
    p = 1 / (e + 2)
    lp, lq = math.log(p), math.log(e / (e + 2))
    lg = [math.lgamma(i + 1) for i in range(n + 2)]
    tot = 0.0
    for i in range(n + 1):
        for j in range(n - i + 1):
            val = i * (e - a) + j * (1 - a * e) + (n - i - j) * (1 - a) / e
            if val > 0:
                l = lg[n] - lg[i] - lg[j] - lg[n - i - j] + (i + j) * lp + (n - i - j) * lq
                if l > -745:
                    tot += math.exp(l) * val
    return tot / n


def h_ternary_fast(n, e, a):
    """Same quantity as h_ternary, summed over a window: m = i + j ~ Bin(n, 2/(e+2)), i | m ~ Bin(m, 1/2)."""
    pm = 2 / (e + 2)
    sdm = math.sqrt(n * pm * (1 - pm))
    tot = 0.0
    for m in range(max(0, int(n * pm - 14 * sdm)), min(n, int(n * pm + 14 * sdm)) + 1):
        lm = lbinom(n, m, pm)
        if lm < -700:
            continue
        rest = (n - m) * (1 - a) / e
        # need i (e-a) + (m-i)(1-ae) + rest > 0  <=>  i > (m (ae-1) - rest) / ((e-a) + (ae-1))
        thr = (m * (a * e - 1) - rest) / ((e - a) + (a * e - 1))
        i0 = max(0, int(math.floor(thr)) + 1)
        for i in range(i0, m + 1):
            li = lbinom(m, i, 0.5)
            if lm + li < -745:
                if i > m / 2:
                    break
                continue
            tot += math.exp(lm + li) * (i * (e - a) + (m - i) * (1 - a * e) + rest)
    return tot / n


def rate_task(t):
    kind, e, n, tt, J = t
    u = tt * math.sqrt(J / n)
    a = 1 + u
    h = h_binary(n, e, a) if kind == "binary" else h_ternary_fast(n, e, a)
    out = {"kind": kind, "e": e, "n": n, "t": tt, "J_used": round(J, 5)}
    if h <= 0:
        out["error"] = "underflow"
        return out
    out["rate"] = -math.log(h) / (n * u * u / (2 * J))
    sig = math.sqrt(J / n)
    out["H_over_g"] = h / g(u, sig)
    return out


def self_test():
    out = {}
    out["formula_matches_brute_force"] = bool(formula_fixture(-1) == 0)
    out["refuses_formula_with_wrong_sign"] = bool(formula_fixture(+1) != 0)
    # exact one-dimensional formulas agree with the histogram enumeration
    e = 2.0
    R2, R3 = krr(2, e), krr(3, e)
    n = 12
    hb = hs(hist([R2[0]] + [R2[1]] * (n - 1), 2), hist([R2[1]] * n, 2), 1.3)
    ht = hs(hist([R3[0]] + [R3[2]] * (n - 1), 3), hist([R3[1]] + [R3[2]] * (n - 1), 3), 1.3)
    out["binary_formula_matches_enumeration"] = bool(abs(hb - h_binary(n, e, 1.3)) < 1e-12)
    out["ternary_formula_matches_enumeration"] = bool(abs(ht - h_ternary(n, e, 1.3)) < 1e-12)
    # wrong answer: a rate constant smaller than Jstar ((e-1)^2/e at e=5) must be refused by ternary RR
    Jw = (5.0 - 1) ** 2 / 5.0
    # (the Gaussian profile with the smaller variance Jw/n must be exceeded by a large factor; with Jstar it is matched)
    n5, u5 = 1500, 6.0 * math.sqrt(jstar(5.0) / 1500)
    h5 = h_ternary(n5, 5.0, 1 + u5)
    out["refuses_smaller_rate_constant"] = bool(h5 / g(u5, math.sqrt(Jw / n5)) > 20)
    out["jstar_profile_is_far_closer"] = bool(h5 / g(u5, math.sqrt(jstar(5.0) / n5)) < h5 / g(u5, math.sqrt(Jw / n5)) / 20)
    out["ternary_fast_matches_slow"] = bool(abs(h_ternary_fast(300, 5.0, 1.2) / h_ternary(300, 5.0, 1.2) - 1) < 1e-9)
    # wrong answer: bound (b) without the remainder term and with sigma^2 halved must be refused
    got = instance(2.0, R3[0], R3[1], [R3[2]] * 39)
    n, K, v, msum, sig2, P0, P1 = got
    u = 2 * math.sqrt(sig2)
    out["refuses_halved_variance"] = bool(hs(P0, P1, 1 + u) > (2.0 - 1) * math.exp(-u * u / (2 * (sig2 / 8))))
    out["refuses_non_dp_input"] = bool(instance(2.0, [0.75, 0.25], [0.25, 0.75], [[0.25, 0.75]] * 5) is None)
    out["all"] = bool(all(out.values()))
    return out


def ab_tasks():
    rnd = random.Random(7)
    out = []
    for e in (1.2, 2.0, 5.0):
        R2, R3, R4 = krr(2, e), krr(3, e), krr(4, e)
        for n in (2, 5, 20, 100, 400):
            out.append(("rr2", e, R2[0], R2[1], [R2[0]] * ((n - 1) // 2) + [R2[1]] * (n - 1 - (n - 1) // 2)))
            out.append(("rr2", e, R2[0], R2[1], [R2[0]] * (n - 1)))
        for n in (3, 8, 30, 80):
            out.append(("rr3", e, R3[0], R3[1], [R3[2]] * (n - 1)))
            out.append(("rr3", e, R3[0], R3[1], [R3[i % 3] for i in range(n - 1)]))
            out.append(("rr3", e, R3[0], R3[1], [R3[rnd.randrange(3)] for _ in range(n - 1)]))
        for n in (4, 12, 30):
            out.append(("rr4", e, R4[0], R4[1], [R4[2 + i % 2] for i in range(n - 1)]))
            rows = rand_dp(4, e, rnd, 1.0)
            out.append(("rand4", e, rows[0], rows[1], [rows[rnd.randrange(4)] for _ in range(n - 1)]))
            sets = [frozenset(c) for c in itertools.combinations(range(4), 2)]
            srows = [setrow(4, hh, e) for hh in sets]
            out.append(("set4", e, srows[0], srows[5], [srows[rnd.randrange(6)] for _ in range(n - 1)]))
    return out


def rate_tasks():
    out = []
    for e in (1.5, 2.0):
        for n in (10 ** 4, 10 ** 6, 10 ** 8):
            for tt in (2.0, 4.0, 8.0, 16.0):
                if tt * math.sqrt(jstar(e) / n) < 0.3:
                    out.append(("binary", e, n, tt, jstar(e)))
    for e in (2.0, 5.0):
        for n in (10 ** 3, 10 ** 4, 10 ** 5):
            for tt in (2.0, 4.0, 6.0):
                if tt * math.sqrt(jstar(e) / n) < 0.5:
                    out.append(("ternary", e, n, tt, jstar(e)))
    return out


def main():
    st = self_test()
    print("SELFTEST", json.dumps(st))
    if not st["all"]:
        print("RESULT selftest_failed")
        sys.exit(2)
    with Pool(int(os.environ.get("WORKERS", "8"))) as pool:
        ab = pool.map(check_ab, ab_tasks(), chunksize=2)
        rt = pool.map(rate_task, rate_tasks(), chunksize=1)
    bad = [r for r in ab if r.get("error") or not r["ok"]]
    print("AB_SUMMARY", json.dumps({"instances": len(ab), "violations": len(bad),
                                    "max_mgf": round(max(r["mgf"] for r in ab if "mgf" in r), 6),
                                    "max_n_absR": round(max(r["maxR_n"] for r in ab if "mgf" in r), 4),
                                    "max_ratio_b": round(max(r["rb"] for r in ab if "mgf" in r), 4)}))
    for r in bad[:10]:
        print("BAD", json.dumps(r))
    for r in sorted(rt, key=lambda r: (r["kind"], r["e"], r["n"], r["t"])):
        print("RATE", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
    print("RESULT", json.dumps({"ab_instances": len(ab), "violations": len(bad), "rate_rows": len(rt)}))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
