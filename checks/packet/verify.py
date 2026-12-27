#!/usr/bin/env python3
"""Exact-arithmetic sanity checks for the proof of Theorem 3.1 (FMT, arXiv:2208.04591).

These checks are EVIDENCE that the written proof has no slip; they are not the proof.

Part A  one-step inequality (star) of proof.md, checked exactly on hinge functions.
Part B  exhaustive optimum over ALL adaptive strategies built from extreme eps0-DP
        randomizers on a finite domain (the maximum of a convex multilinear functional
        over the eps0-DP polytopes is attained at such vertices), computed directly
        from the definition of the shuffled mechanism (sum over all permutations),
        compared with H_alpha(P_0 || P_1) at every breakpoint alpha of the bound.
Everything is in fractions.Fraction; e^{eps0} is taken rational.
"""
import itertools, sys
from fractions import Fraction as F
from math import comb, factorial


# ---------- right-hand side: H_alpha(P_0 || P_1), straight from the theorem statement ----------
def rhs_pair(n, e):
    """P_0, P_1 as dicts over (n0, n1): C~Bin(n-1, 2/(e+1)), A~Bin(C,1/2), Delta~Ber(e/(e+1))."""
    P0, P1 = {}, {}
    pc = F(2) / (e + 1)
    pd = F(e) / (e + 1)
    for c in range(n):
        wc = comb(n - 1, c) * pc ** c * (1 - pc) ** (n - 1 - c)
        for a in range(c + 1):
            wa = wc * F(comb(c, a), 2 ** c)
            for d, wd in ((1, pd), (0, 1 - pd)):
                k0 = (a + d, c - a + 1 - d)
                k1 = (a + 1 - d, c - a + d)
                P0[k0] = P0.get(k0, 0) + wa * wd
                P1[k1] = P1.get(k1, 0) + wa * wd
    return P0, P1


def hockey(P, Q, alpha):
    keys = set(P) | set(Q)
    return sum(max(F(0), P.get(k, 0) - alpha * Q.get(k, 0)) for k in keys)


def rhs_breakpoints(n, e):
    P0, P1 = rhs_pair(n, e)
    return sorted({P0[k] / P1[k] for k in P0 if P1.get(k, 0) != 0})


# ---------- extreme eps0-DP randomizers on a domain of size d ----------
def solve(cols, d):
    """Solve sum_t theta_t * cols[t] = (1,...,1) exactly; return theta or None (needs unique, >0)."""
    k = len(cols)
    M = [[F(cols[t][r]) for t in range(k)] + [F(1)] for r in range(d)]
    row = 0
    piv = []
    for c in range(k):
        p = next((r for r in range(row, d) if M[r][c] != 0), None)
        if p is None:
            return None
        M[row], M[p] = M[p], M[row]
        inv = 1 / M[row][c]
        M[row] = [v * inv for v in M[row]]
        for r in range(d):
            if r != row and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[row])]
        piv.append(c)
        row += 1
    for r in range(row, d):
        if M[r][k] != 0:
            return None
    theta = [M[i][k] for i in range(k)]
    if any(t <= 0 for t in theta):
        return None
    return theta


def vertices(d, e):
    pats = [p for p in itertools.product((F(1), F(e)), repeat=d) if p != tuple([F(e)] * d)]
    V = []
    for k in range(1, d + 1):
        for sub in itertools.combinations(range(len(pats)), k):
            th = solve([pats[i] for i in sub], d)
            if th is not None:
                V.append(list(zip(sub, th)))
    return pats, V


def check_dp(pats, V, e):
    for R in V:
        for x in range(len(pats[0])):
            assert sum(th * pats[t][x] for t, th in R) == 1
        for t, th in R:
            assert max(pats[t]) <= e * min(pats[t])


# ---------- exhaustive adaptive optimum of sum_z (M_0(z) - alpha M_1(z))_+ ----------
def best_value(n, data_others, pats, V, alpha):
    """max over adaptive strategies (one vertex randomizer per history) of H_alpha(A_s(X_0)||A_s(X_1)).
    Domain index 0 = x_1^0, 1 = x_1^1; data_others = domain indices of users 2..n.
    The density of a history is homogeneous in each column, so the value depends on the
    sequence of column patterns; memoise on it."""
    X0 = [0] + list(data_others)
    X1 = [1] + list(data_others)
    perms = list(itertools.permutations(range(n)))
    nf = factorial(n)
    memo = {}

    def term(seq):
        m0 = m1 = F(0)
        for pi in perms:
            a = b = F(1)
            for i in range(n):
                col = pats[seq[i]]
                a *= col[X0[pi[i]]]
                b *= col[X1[pi[i]]]
            m0 += a
            m1 += b
        return max(F(0), (m0 - alpha * m1) / nf)

    def rec(seq):
        if seq in memo:
            return memo[seq]
        if len(seq) == n:
            v = term(seq)
        else:
            v = max(sum(th * rec(seq + (t,)) for t, th in R) for R in V)
        memo[seq] = v
        return v

    return rec(())


def part_A():
    cnt = 0
    for e in (F(3, 2), F(2), F(3), F(7)):
        for alpha in [1 / e, F(1, 2) + 1 / (2 * e), F(1), (1 + e) / 2, e]:
            pts = [1 - alpha * e, e * (1 - alpha), F(0), e - alpha]
            cs = sorted(set(pts + [(a + b) / 2 for a in pts for b in pts]))
            for s in (F(0), F(-1), F(1, 3)):
                for c in cs:
                    for sign in (1, -1):
                        phi = lambda x: max(F(0), sign * (x - c))
                        lhs = (e + 1) / e * phi(s + e * (1 - alpha)) + (e - 1) / e * phi(s)
                        rhs = phi(s + e - alpha) + phi(s + 1 - alpha * e)
                        assert lhs <= rhs, (e, alpha, s, c, sign)
                        cnt += 1
    print(f"PART A ok: inequality (star) holds on {cnt} exact hinge instances")


def part_B(cases):
    worst = None
    for (n, d, e) in cases:
        pats, V = vertices(d, e)
        check_dp(pats, V, e)
        P0, P1 = rhs_pair(n, e)
        assert sum(P0.values()) == 1 and sum(P1.values()) == 1
        alphas = sorted(set(rhs_breakpoints(n, e)) | {F(1), (1 + e) / 2, (1 + 1 / e) / 2})
        datasets = sorted(set(tuple(sorted(c)) for c in itertools.product(range(d), repeat=n - 1)))
        for others in datasets:
            for alpha in alphas:
                lhs = best_value(n, others, pats, V, alpha)
                rhs = hockey(P0, P1, alpha)
                gap = rhs - lhs
                assert gap >= 0, ("VIOLATION", n, d, e, others, alpha, lhs, rhs)
                if worst is None or gap < worst[0]:
                    worst = (gap, n, d, e, others, alpha)
        print(f"PART B ok: n={n} domain={d} e^eps0={e} vertices={len(V)} datasets={len(datasets)} "
              f"alphas={len(alphas)}  (min slack so far {worst[0]} = {float(worst[0]):.6g})", flush=True)
    print("PART B: no violation; optimum adaptive strategy never exceeds the bound")


def ruler_selftest():
    """The checker must FAIL on a degraded claim.  Two false claims are tested:
    (i) the bound stated with a smaller eps0' (theta' = 9/10 theta) on the right-hand side;
    (ii) inequality (star) outside its range t in [1/theta, theta]."""
    n, d, e = 2, 3, F(2)
    pats, V = vertices(d, e)
    e_bad = e * F(9, 10)
    P0, P1 = rhs_pair(n, e_bad)
    found = False
    for others in [(0,), (1,), (2,)]:
        for alpha in rhs_breakpoints(n, e_bad) + [F(1)]:
            if best_value(n, others, pats, V, alpha) > hockey(P0, P1, alpha):
                found = True
    assert found, "ruler did not detect a false (too strong) bound"
    e, alpha, s = F(2), F(3), F(0)          # alpha > theta: (star) must fail for some hinge
    bad = False
    for c in (F(-2), F(-1), F(-1, 2)):
        phi = lambda x: max(F(0), x - c)
        lhs = (e + 1) / e * phi(s + e * (1 - alpha)) + (e - 1) / e * phi(s)
        rhs = phi(s + e - alpha) + phi(s + 1 - alpha * e)
        bad = bad or lhs > rhs
    assert bad, "ruler did not detect failure of (star) outside its range"
    print("RULER SELF-TEST ok: the checker rejects a too-strong bound and (star) outside [1/theta, theta]")


if __name__ == "__main__":
    ruler_selftest()
    part_A()
    quick = [(1, 2, F(2)), (2, 3, F(2)), (2, 3, F(3)), (2, 3, F(3, 2)), (3, 3, F(2)), (3, 3, F(3))]
    full = quick + [(3, 4, F(2)), (4, 3, F(2))]
    part_B(full if (len(sys.argv) > 1 and sys.argv[1] == "full") else quick)
    print("ALL CHECKS PASSED")
