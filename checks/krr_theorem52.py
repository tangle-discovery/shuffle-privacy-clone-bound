#!/usr/bin/env python3
"""Exact check of the proposition on k-ary randomized response: the original Theorem 5.2 of Feldman, McMillan and Talwar
(arXiv:2208.04591v1, k-ary randomized response) fails at theta = e^{eps0} = 2, k = 4, n = 2.

Everything is computed from the definitions in rational arithmetic (fractions.Fraction):
  * the shuffled law is a sum over all n! permutations;
  * the claimed bound P_b(eps0, p), p = 1/(theta + k - 1), is the law of the counts
    (#0, #1) among one report from (theta p, p, 1 - theta p - p) or (p, theta p, 1 - theta p - p)
    and n - 1 reports from (p, p, 1 - 2p)   [their equations (1)-(2)].
Run:  python3 krr_theorem52.py        (standard library only, a few seconds)
"""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial


def pos(t):
    return t if t > 0 else F(0)


def krr(k, theta):
    """Row x is the output law of k-ary randomized response on input x (inputs and outputs 0..k-1)."""
    return [[(theta if y == x else F(1)) / (theta + k - 1) for y in range(k)] for x in range(k)]


def shuffled(rows):
    """Law of the uniformly shuffled sequence of independent reports; rows[i] = law of user i."""
    n, k = len(rows), len(rows[0])
    law = {}
    for z in product(range(k), repeat=n):
        tot = F(0)
        for pi in permutations(range(n)):
            pr = F(1)
            for slot in range(n):
                pr *= rows[pi[slot]][z[slot]]
            tot += pr
        law[z] = tot / factorial(n)
    return law


def counts01(rows):
    """Law of (#0, #1) among independent reports on the alphabet {0, 1, 2}."""
    law = {(0, 0): F(1)}
    for r in rows:
        new = {}
        for (c0, c1), pr in law.items():
            for y, add in ((0, (1, 0)), (1, (0, 1)), (2, (0, 0))):
                if r[y]:
                    key = (c0 + add[0], c1 + add[1])
                    new[key] = new.get(key, F(0)) + pr * r[y]
        law = new
    return law


def reference_pair(n, theta, p):
    """P_0(eps0, p), P_1(eps0, p) of FMT, as laws of counts."""
    first0 = [theta * p, p, 1 - theta * p - p]
    first1 = [p, theta * p, 1 - theta * p - p]
    other = [p, p, 1 - 2 * p]
    return counts01([first0] + [other] * (n - 1)), counts01([first1] + [other] * (n - 1))


def hockey(P, Q, a):
    return sum(pos(P.get(z, F(0)) - a * Q.get(z, F(0))) for z in set(P) | set(Q))


def kinks(P, Q):
    return {P[z] / Q[z] for z in P if Q.get(z, F(0)) > 0}


def instance(k, theta, n):
    """Inputs 1, 2, 3 of the paper are 0, 1, 2 here: X0 = (1, 3, ..., 3), X1 = (2, 3, ..., 3)."""
    R = krr(k, theta)
    S0 = shuffled([R[0]] + [R[2]] * (n - 1))
    S1 = shuffled([R[1]] + [R[2]] * (n - 1))
    return S0, S1


if __name__ == "__main__":
    theta, a = F(2), F(8, 5)
    print("Instance: theta = 2, n = 2, X0 = (1,3), X1 = (2,3), hockey-stick order a = 8/5")
    for k in (3, 4):
        S0, S1 = instance(k, theta, 2)
        C0, C1 = reference_pair(2, theta, 1 / (theta + k - 1))      # bound claimed by the original Theorem 5.2
        G0, G1 = reference_pair(2, theta, 1 / (theta + 1))          # bound of the main theorem (general pair)
        print(f"  k = {k}: H_a(shuffled) = {hockey(S0, S1, a)},  claimed bound = {hockey(C0, C1, a)},"
              f"  general bound (main theorem) = {hockey(G0, G1, a)}")
    S0, S1 = instance(4, theta, 2)
    C0, C1 = reference_pair(2, theta, F(1, 5))
    assert hockey(S0, S1, a) == F(3, 125) and hockey(C0, C1, a) == F(2, 125)
    print("  ASSERTED: k = 4 gives 3/125 > 2/125.")

    print("Largest excess  max_a [H_a(shuffled) - H_a(claimed bound)]  (exact; both curves are piecewise")
    print("linear in a, so the maximum is at a kink); X0 = (1,3,..,3), X1 = (2,3,..,3):")
    print("   k  theta  n   largest excess   at a")
    ok3, ok4 = True, True
    for k in (3, 4, 5, 6):
        for theta in (F(3, 2), F(2), F(5)):
            for n in (2, 3, 4):
                S0, S1 = instance(k, theta, n)
                C0, C1 = reference_pair(n, theta, 1 / (theta + k - 1))
                best = max((hockey(S0, S1, a) - hockey(C0, C1, a), a) for a in kinks(S0, S1) | kinks(C0, C1))
                print(f"   {k}  {str(theta):>5}  {n}   {str(best[0]):>14}   {best[1]}")
                if k == 3:
                    ok3 = ok3 and best[0] == 0
                else:
                    ok4 = ok4 and best[0] > 0
    print("all k = 3 rows are 0:", ok3, "  all k >= 4 rows are positive:", ok4)
    assert ok3 and ok4
    print("RESULT ok")
