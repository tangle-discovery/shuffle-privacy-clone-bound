#!/usr/bin/env python3
"""Checker for the uniform first-order theorem (claim 2). Floats, direct enumeration of histogram laws.

Statement checked, for an e-DP randomizer (rows pairwise within factor e), user 1 holding x0 or x1 (laws r0, r1),
other users' laws rho_2..rho_n, P_b the law of the shuffled histogram:
  v solves  sum_{i=1..n} rho_i (v - rho_i.v) = Delta = r0 - r1   with rho_1 := r1,
  Z(N) = v.N - sum_i rho_i.v,   sigma^2 = Delta.v = Var_{P1}(Z).
  (I)   P0 - P1 = P1 Z + D  with  ||D||_1 <= 2 (e-1) sqrt(e) sigma / sqrt(n+1)
  (II)  |E_{P1}(Z-u)_+ - g(u, sigma)| <= sum_i E|zeta_i|^3 / sigma^2 <= max|zeta| <= 2 e (e-1) / n
  (III) sigma^2 <= 1 / sum_i (1/J_i) <= Jstar(e) / n,  J_i = sum_y Delta^2/rho_i
  (IV)  |H_a(P0||P1) - g(a-1, sigma)| <= bound(I) + bound(II)   for every a = 1 + t sigma.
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

TS = (-1.0, 0.0, 0.5, 1.0, 2.0, 3.0)
TOL = 1e-9


def krr(K, e):
    return [[(e if y == x else 1.0) / (e + K - 1) for y in range(K)] for x in range(K)]


def jstar(e):
    return (e - 1) ** 2 * max(1 / e, 2 / (e + 2))


def g(u, s):
    if s <= 0:
        return max(0.0, -u)
    return s * math.exp(-0.5 * (u / s) ** 2) / math.sqrt(2 * math.pi) - u * Phi(-u / s)


def is_dp(rows, e, tol=1e-9):
    K = len(rows[0])
    for a in rows:
        if abs(sum(a) - 1) > 1e-9 or min(a) <= 0:
            return False
        for b in rows:
            for y in range(K):
                if a[y] > e * b[y] * (1 + tol):
                    return False
    return True


def analyse(e, r0, r1, others, jcap=None, dpow=0.5):
    """Return the metrics of one instance; jcap overrides Jstar, dpow the power of (n+1) in bound (I)."""
    K = len(r0)
    n = len(others) + 1
    users = [r1] + list(others)
    if not is_dp([r0] + users, e):
        return {"error": "not_dp"}
    d = [r0[y] - r1[y] for y in range(K)]
    S = [[0.0] * (K - 1) for _ in range(K - 1)]
    for rho in users:
        for a in range(K - 1):
            S[a][a] += rho[a]
            for b in range(K - 1):
                S[a][b] -= rho[a] * rho[b]
    sol = solve(S, d[:K - 1])
    if sol is None:
        return {"error": "singular"}
    v = sol + [0.0]
    m = [sum(r[y] * v[y] for y in range(K)) for r in users]
    msum = sum(m)
    sig2 = sum(d[y] * v[y] for y in range(K))
    var_check = sum(sum(r[y] * (v[y] - mi) ** 2 for y in range(K)) for r, mi in zip(users, m))
    sig = math.sqrt(max(sig2, 0.0))
    P1 = hist(users, K)
    P0 = hist([r0] + list(others), K)
    zs = {}
    d1 = 0.0
    for key in set(P0) | set(P1):
        z = sum(v[y] * key[y] for y in range(K)) - msum
        zs[key] = z
        d1 += abs(P0.get(key, 0.0) - P1.get(key, 0.0) * (1 + z))
    third = sum(sum(r[y] * abs(v[y] - mi) ** 3 for y in range(K)) for r, mi in zip(users, m))
    maxz = max(abs(v[y] - mi) for mi in m for y in range(K))
    js = [sum(d[y] ** 2 / r[y] for y in range(K)) for r in users]
    harm = 1.0 / sum(1.0 / j for j in js) if min(js) > 0 else 0.0
    jc = jstar(e) if jcap is None else jcap
    bI = 2 * (e - 1) * math.sqrt(e) * sig / (n + 1) ** dpow
    bII = 2 * e * (e - 1) / n
    worst_iv = 0.0
    worst_ii = 0.0
    worst_abs = 0.0
    ok = True
    for t in TS:
        u = t * sig
        a = 1 + u
        if a <= 0:
            continue
        h = hs(P0, P1, a)
        em = sum(p * (zs[k] - u) for k, p in P1.items() if zs[k] > u)
        gg = g(u, sig)
        if abs(h - em) > d1 + TOL:
            ok = False
        lim_ii = third / sig2 if sig2 > 0 else 0.0
        if abs(em - gg) > lim_ii + TOL:
            ok = False
        worst_ii = max(worst_ii, abs(em - gg) / lim_ii if lim_ii > 0 else 0.0)
        worst_iv = max(worst_iv, abs(h - gg) / (bI + bII))
        worst_abs = max(worst_abs, abs(h - gg) * n)
    res = {
        "n": n, "K": K, "sig2n": sig2 * n,
        "rI": d1 / bI if bI > 0 else 0.0,
        "rII": worst_ii,
        "rzeta": maxz / bII,
        "rIII": sig2 * n / jc,
        "rharm": sig2 / harm if harm > 0 else 0.0,
        "rIV": worst_iv,
        "n_abs_err": worst_abs,
        "d1": d1,
    }
    if abs(var_check - sig2) > 1e-9 * max(1.0, sig2):
        ok = False
    if res["rI"] > 1 + TOL or res["rzeta"] > 1 + TOL or res["rIII"] > 1 + TOL or res["rharm"] > 1 + TOL or res["rIV"] > 1 + TOL:
        ok = False
    if max(js) > jc * (1 + TOL):
        ok = False
    res["ok"] = ok
    return res


def exact_tv(rows0, rows1, K):
    """Exact total variation between two histogram laws, with Fractions (fixture only)."""
    def fh(rows):
        cur = {(0,) * K: Fraction(1)}
        for r in rows:
            nxt = {}
            for st, p in cur.items():
                for y in range(K):
                    if r[y]:
                        key = st[:y] + (st[y] + 1,) + st[y + 1:]
                        nxt[key] = nxt.get(key, 0) + p * r[y]
            cur = nxt
        return cur
    A, B = fh(rows0), fh(rows1)
    return sum(abs(A.get(k, 0) - B.get(k, 0)) for k in set(A) | set(B)) / 2


def self_test():
    out = {}
    e = 2.0
    R2 = krr(2, e)
    # 1 known-good: identical others equal to r1 -> D = 0 exactly, all bounds hold
    r = analyse(e, R2[0], R2[1], [R2[1]] * 49)
    out["good_identical_D_zero"] = bool(r["ok"] and r["d1"] < 1e-12)
    # 2 known value from the literature: 3-RR, e=2, datasets (1,1,3) vs (2,1,3): TV = 5/32; binary RR n=3: 4/27
    F = [[Fraction(2 if y == x else 1, 4) for y in range(3)] for x in range(3)]
    tv_het = exact_tv([F[0], F[0], F[2]], [F[1], F[0], F[2]], 3)
    B = [[Fraction(2, 3), Fraction(1, 3)], [Fraction(1, 3), Fraction(2, 3)]]
    tv_brr = exact_tv([B[0], B[0], B[0]], [B[1], B[0], B[0]], 2)
    out["known_values_5_32_and_4_27"] = bool(tv_het == Fraction(5, 32) and tv_brr == Fraction(4, 27))
    # wrong answer A: "identical others are worst at finite n" -> must be refused
    out["refuses_identical_worst_at_finite_n"] = bool(tv_het > tv_brr)
    # wrong answer B: a smaller constant than Jstar ((e-1)^2/e at e=5) -> ternary RR must break it
    R3 = krr(3, 5.0)
    r = analyse(5.0, R3[0], R3[1], [R3[2]] * 29, jcap=(5.0 - 1) ** 2 / 5.0)
    out["refuses_smaller_constant"] = bool((not r["ok"]) and r["rIII"] > 1.0)
    r = analyse(5.0, R3[0], R3[1], [R3[2]] * 29)
    out["accepts_jstar_on_same_instance"] = bool(r["ok"])
    # wrong answer C: bound (I) with one more factor (n+1)^(-1/2) -> must be refused at some n
    first = None
    for n in (40, 80, 160, 320):
        r = analyse(5.0, R3[0], R3[1], [R3[2]] * (n - 1), dpow=1.0)
        if r["rI"] > 1.0:
            first = n
            break
    out["refuses_extra_root_n_in_remainder"] = bool(first is not None)
    out["extra_root_n_first_refused_at_n"] = first
    # wrong answer D: a randomizer that is not e-DP must be rejected as input
    bad = [[0.75, 0.25], [0.25, 0.75]]
    out["refuses_non_dp_input"] = bool(analyse(2.0, bad[0], bad[1], [bad[1]] * 9).get("error") == "not_dp")
    out["all"] = bool(all(vv for kk, vv in out.items() if kk != "extra_root_n_first_refused_at_n"))
    return out


def rand_dp(K, e, rnd, skew):
    c = [10.0 ** (-skew * y) for y in range(K)]
    rows = []
    for _ in range(4):
        w = [c[y] * rnd.uniform(1.0, math.sqrt(e)) for y in range(K)]
        z = sum(w)
        rows.append([x / z for x in w])
    return rows


def with_rare_block(rows, e, eta):
    R2 = krr(2, e)
    out = []
    for i, r in enumerate(rows):
        out.append([(1 - eta) * x for x in r] + [eta * x for x in R2[i % 2]])
    return out


def tasks():
    out = []
    rnd = random.Random(20261214)
    for e in (1.2, 1.5, 2.0, 3.0, 5.0, 8.0):
        R2 = krr(2, e)
        for n in (2, 3, 5, 10, 30, 100, 300, 1000):
            for frac in (0.0, 0.3, 0.5, 1.0):
                j = int(round((n - 1) * frac))
                out.append(("rr2", e, R2[0], R2[1], [R2[0]] * j + [R2[1]] * (n - 1 - j)))
        for K, ns in ((3, (2, 3, 6, 12, 30, 60, 120)), (4, (3, 6, 12, 24, 40)), (5, (4, 8, 16, 24))):
            RK = krr(K, e)
            for n in ns:
                mixes = [[RK[2]] * (n - 1), [RK[1]] * (n - 1), [RK[i % K] for i in range(n - 1)],
                         [RK[2 + (i % (K - 2))] for i in range(n - 1)]]
                for _ in range(3):
                    mixes.append([RK[rnd.randrange(K)] for _ in range(n - 1)])
                for oth in mixes:
                    out.append(("rr%d" % K, e, RK[0], RK[1], oth))
        for K, s, ns in ((4, 2, (4, 8, 16, 32)), (5, 2, (5, 10, 20)), (6, 3, (4, 8, 14)), (6, 2, (4, 8, 14))):
            sets = [frozenset(c) for c in itertools.combinations(range(K), s)]
            rows = [setrow(K, h, e) for h in sets]
            for n in ns:
                for _ in range(8):
                    i0, i1 = rnd.sample(range(len(rows)), 2)
                    pool = rnd.sample(range(len(rows)), rnd.choice((1, 2, 3, len(rows))))
                    oth = [rows[rnd.choice(pool)] for _ in range(n - 1)]
                    out.append(("set%d_%d" % (K, s), e, rows[i0], rows[i1], oth))
        for K, skew, ns in ((3, 0.0, (5, 20, 60)), (4, 0.0, (5, 12, 30)), (4, 1.0, (5, 12, 30)), (5, 0.7, (6, 16)), (3, 2.0, (10, 40, 100))):
            for n in ns:
                for _ in range(8):
                    rows = rand_dp(K, e, rnd, skew)
                    oth = [rows[rnd.randrange(4)] for _ in range(n - 1)]
                    out.append(("rand%d_skew%g" % (K, skew), e, rows[0], rows[1], oth))
        for base, n in ((3, 10), (3, 30), (3, 60), (4, 16)):
            for eta in (0.2, 0.02, 0.002):
                rows = with_rare_block(krr(base, e), e, eta)
                for mix in (0, 1):
                    oth = [rows[2] if mix == 0 else rows[i % base] for i in range(n - 1)]
                    out.append(("rare_rr%d_eta%g" % (base, eta), e, rows[0], rows[1], oth))
        for K, n in ((8, 6), (8, 9), (10, 6), (10, 8)):
            RK = krr(K, e)
            for mix in (0, 1):
                oth = [RK[2] if mix == 0 else RK[2 + (i % (K - 2))] for i in range(n - 1)]
                out.append(("big_rr%d" % K, e, RK[0], RK[1], oth))
    return out


def run(t):
    fam, e, r0, r1, oth = t
    r = analyse(e, r0, r1, oth)
    r["fam"] = fam
    r["e"] = e
    return r


def main():
    st = self_test()
    print("SELFTEST", json.dumps(st))
    if not st["all"]:
        print("RESULT selftest_failed")
        sys.exit(2)
    ts = tasks()
    with Pool(int(os.environ.get("WORKERS", "8"))) as pool:
        res = pool.map(run, ts, chunksize=4)
    bad = [r for r in res if r.get("error") or not r.get("ok")]
    fams = {}
    for r in res:
        if r.get("error"):
            continue
        f = fams.setdefault(r["fam"].split("_")[0], {"count": 0, "rI": 0.0, "rII": 0.0, "rzeta": 0.0, "rIII": 0.0, "rharm": 0.0, "rIV": 0.0, "n_abs_err": 0.0})
        f["count"] += 1
        for k in ("rI", "rII", "rzeta", "rIII", "rharm", "rIV", "n_abs_err"):
            f[k] = max(f[k], r[k])
    for name in sorted(fams):
        print("FAMILY", name, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in fams[name].items()}))
    for e in sorted({r["e"] for r in res}):
        sub = [r for r in res if r["e"] == e and not r.get("error")]
        print("BY_E", e, json.dumps({"count": len(sub), "max_rI": round(max(r["rI"] for r in sub), 4),
                                     "max_rIII": round(max(r["rIII"] for r in sub), 4),
                                     "max_rIV": round(max(r["rIV"] for r in sub), 4),
                                     "max_n_abs_err": round(max(r["n_abs_err"] for r in sub), 4)}))
    top = sorted((r for r in res if not r.get("error")), key=lambda r: -r["rIII"])[:5]
    for r in top:
        print("TOP_SIGMA", json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}))
    for r in bad[:20]:
        print("BAD", json.dumps(r))
    print("RESULT", json.dumps({"instances": len(res), "errors": sum(1 for r in res if r.get("error")), "violations": len(bad)}))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
