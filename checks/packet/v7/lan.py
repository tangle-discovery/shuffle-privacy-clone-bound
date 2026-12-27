#!/usr/bin/env python3
"""First-order (Gaussian) prediction for shuffled randomizers, tested by direct computation. Floats.

Prediction. Others' output laws rho_i, user 1's laws r0, r1, Delta = r0 - r1,
Sigma = sum_i (diag(rho_i) - rho_i rho_i^T), s^2 = Delta^T Sigma^+ Delta. Then
H_alpha(P0||P1) ~ Psi(alpha; s) = Phi(-ln(alpha)/s + s/2) - alpha Phi(-ln(alpha)/s - s/2).
Since Var is linear in the mix, s^2 for a mixed dataset is at most the largest pure-type value, and over all
eps0-DP triples the per-user constant is at most Jstar = (e-1)^2 max(1/e, 2/(e+2)).

N. Fixed mechanisms, mixed datasets, n up to 320: ratio H / Psi.
S. Search: set-system randomizers (K outputs, every user high on its own s-subset), others' subsets free
   and possibly all different, alphabets comparable to n. Hill-climb the ratio of H to the best of
   {binary RR best split, ternary RR identical} at the same n, e, alpha. A ratio that stays above 1 by a
   constant as n grows would contradict Jstar being the sharp first-order constant.
"""
import itertools
import json
import math
import os
import random
import sys
import time
from multiprocessing import Pool


def Phi(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def psi(alpha, s):
    if s <= 0:
        return max(0.0, 1.0 - alpha)
    la = math.log(alpha)
    return Phi(-la / s + s / 2) - alpha * Phi(-la / s - s / 2)


def hist(rows, K, start=None):
    cur = start if start is not None else {(0,) * K: 1.0}
    for r in rows:
        nxt = {}
        for st, p in cur.items():
            for y in range(K):
                q = r[y]
                if q:
                    key = st[:y] + (st[y] + 1,) + st[y + 1:]
                    nxt[key] = nxt.get(key, 0.0) + p * q
        cur = nxt
    return cur


def hs(P0, P1, alpha):
    tot = 0.0
    for k, p in P0.items():
        d = p - alpha * P1.get(k, 0.0)
        if d > 0:
            tot += d
    return tot


def solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(M[r][i]))
        if abs(M[piv][i]) < 1e-14:
            return None
        M[i], M[piv] = M[piv], M[i]
        inv = 1.0 / M[i][i]
        M[i] = [v * inv for v in M[i]]
        for r in range(n):
            if r != i and M[r][i]:
                f = M[r][i]
                M[r] = [vr - f * vi for vr, vi in zip(M[r], M[i])]
    return [M[i][n] for i in range(n)]


def s2(r0, r1, others, K):
    """Delta^T Sigma^+ Delta with Sigma summed over the other users (reduced to K-1 coordinates)."""
    d = [r0[y] - r1[y] for y in range(K - 1)]
    S = [[0.0] * (K - 1) for _ in range(K - 1)]
    for rho in others:
        for a in range(K - 1):
            S[a][a] += rho[a]
            for b in range(K - 1):
                S[a][b] -= rho[a] * rho[b]
    v = solve(S, d)
    if v is None:
        return float("nan")
    return sum(x * y for x, y in zip(d, v))


def setrow(K, hset, e):
    g = 1.0 / (1.0 + (e - 1.0) * len(hset) / K)
    return [g / K * (e if y in hset else 1.0) for y in range(K)]


def krr(k, e):
    return [[(e if x == y else 1.0) / (e + k - 1) for y in range(k)] for x in range(k)]


def jstar(e):
    return (e - 1) ** 2 * max(1 / e, 2 / (e + 2))


def inst_value(r0, r1, others, K, alphas):
    base = hist(others, K)
    P0 = hist([r0], K, dict(base))
    P1 = hist([r1], K, dict(base))
    return [hs(P0, P1, a) for a in alphas]


def part_n_task(args):
    name, e, n, mixname, r0, r1, others, K = args
    v2 = s2(r0, r1, others, K)
    s = math.sqrt(v2)
    ts = (0.0, 0.5, 1.0, 2.0)
    alphas = [math.exp(t * s) for t in ts]
    vals = inst_value(r0, r1, others, K, alphas)
    return {"mech": name, "e": e, "n": n, "mix": mixname, "per_user_const": v2 * (n - 1),
            "ratios_H_over_Psi": [round(v / psi(a, s), 5) for v, a in zip(vals, alphas)], "t": ts}


def part_n_tasks():
    out = []
    for e in (1.5, 2.0, 5.0):
        R2 = krr(2, e)
        for n in (20, 80, 320):
            for nm, j in (("all_x0", n - 1), ("half", (n - 1) // 2), ("quarter", (n - 1) // 4)):
                out.append(("rr2", e, n, nm, R2[0], R2[1], [R2[0]] * j + [R2[1]] * (n - 1 - j), 2))
        R3 = krr(3, e)
        for n in (20, 60, 140):
            for nm, mix in (("all_x2", (0, 0, 1)), ("x0x1x2_thirds", (1, 1, 1)), ("x0_x2_half", (1, 0, 1))):
                tot = sum(mix)
                oth = []
                for x in range(3):
                    oth += [R3[x]] * ((n - 1) * mix[x] // tot)
                oth += [R3[2]] * (n - 1 - len(oth))
                out.append(("rr3", e, n, nm, R3[0], R3[1], oth, 3))
        R4 = krr(4, e)
        for n in (16, 32, 56):
            for nm, mix in (("all_x2", (0, 0, 1, 0)), ("x2x3_half", (0, 0, 1, 1)), ("all_four", (1, 1, 1, 1))):
                tot = sum(mix)
                oth = []
                for x in range(4):
                    oth += [R4[x]] * ((n - 1) * mix[x] // tot)
                oth += [R4[2]] * (n - 1 - len(oth))
                out.append(("rr4", e, n, nm, R4[0], R4[1], oth, 4))
        # subset selection on 4 outputs, sets of size 2: users high on {0,1},{2,3},{0,2},{1,3},{0,3},{1,2}
        sets = [frozenset(c) for c in itertools.combinations(range(4), 2)]
        rows = [setrow(4, h, e) for h in sets]
        for n in (16, 32, 56):
            for nm, idx in (("others_02", [1]), ("others_02_13", [1, 4]), ("others_all6", list(range(6)))):
                oth = [rows[idx[i % len(idx)]] for i in range(n - 1)]
                out.append(("ss4_2", e, n, nm, rows[0], rows[5], oth, 4))
    return out


def best_known(e, n, alphas):
    R2 = krr(2, e)
    best = [0.0] * len(alphas)
    for j in range(n):
        v = inst_value(R2[0], R2[1], [R2[0]] * j + [R2[1]] * (n - 1 - j), 2, alphas)
        best = [max(a, b) for a, b in zip(best, v)]
    R3 = krr(3, e)
    v = inst_value(R3[0], R3[1], [R3[2]] * (n - 1), 3, alphas)
    return [max(a, b) for a, b in zip(best, v)]


def part_s_task(args):
    e, n, K, s, o, seed, iters = args
    rnd = random.Random(seed)
    subsets = [frozenset(c) for c in itertools.combinations(range(K), s)]
    rows = {h: setrow(K, h, e) for h in subsets}
    H0 = frozenset(range(s))
    H1 = frozenset(range(s - o, 2 * s - o))
    sj = math.sqrt(jstar(e) / (n - 1))
    alphas = [1.0, math.exp(sj)]
    ref = best_known(e, n, alphas)

    def score(oth):
        v = inst_value(rows[H0], rows[H1], [rows[h] for h in oth], K, alphas)
        return max(v[0] / ref[0], v[1] / ref[1]), v

    oth = [rnd.choice(subsets) for _ in range(n - 1)]
    cur, vals = score(oth)
    for _ in range(iters):
        i = rnd.randrange(n - 1)
        old = oth[i]
        oth[i] = rnd.choice(subsets)
        new, nv = score(oth)
        if new > cur:
            cur, vals = new, nv
        else:
            oth[i] = old
    v2 = s2(rows[H0], rows[H1], [rows[h] for h in oth], K) * (n - 1)
    return {"e": e, "n": n, "K": K, "s": s, "overlap": o, "ratio_to_best_known": round(cur, 5),
            "ratio_tv": round(vals[0] / ref[0], 5), "ratio_a2": round(vals[1] / ref[1], 5),
            "per_user_const": round(v2, 5), "jstar": round(jstar(e), 5),
            "distinct_other_sets": len(set(oth)), "others": sorted(sorted(h) for h in set(oth))}


def part_s_tasks(iters):
    out = []
    seed = 1
    for e in (1.5, 2.0, 5.0):
        for n in (5, 7, 9, 11):
            for K in (2, 3, 4, 5, 6):
                if K == 6 and n > 9:
                    continue
                for s in range(1, K):
                    for o in range(max(0, 2 * s - K), s):
                        out.append((e, n, K, s, o, seed, iters))
                        seed += 1
    return out


def main():
    t0 = time.time()
    workers = int(os.environ.get("WORKERS", str(os.cpu_count() or 2)))
    iters = int(os.environ.get("ITERS", "150"))
    with Pool(workers) as pool:
        res = pool.map(part_n_task, part_n_tasks(), chunksize=1)
        for r in res:
            print("N", json.dumps(r))
        print("N_DONE t=%.0f" % (time.time() - t0))
        sys.stdout.flush()
        ts = part_s_tasks(iters)
        res = []
        for r in pool.imap_unordered(part_s_task, ts, chunksize=1):
            res.append(r)
        best = {}
        for r in res:
            key = (r["e"], r["n"])
            if key not in best or r["ratio_to_best_known"] > best[key]["ratio_to_best_known"]:
                best[key] = r
        for key in sorted(best):
            print("S_BEST", json.dumps(best[key]))
        above = sorted((r for r in res if r["ratio_to_best_known"] > 1.0005), key=lambda r: -r["ratio_to_best_known"])
        print("S_SUMMARY", json.dumps({"searches": len(res), "above_best_known": len(above)}))
        for r in above[:25]:
            print("S_ABOVE", json.dumps(r))
    print("DONE t=%.0f" % (time.time() - t0))


if __name__ == "__main__":
    main()
