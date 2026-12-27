#!/usr/bin/env python3
"""Exact check (rational arithmetic) of the steps of the proof of the main theorem as written in the paper,
on random ADAPTIVE instances with finite output sets.  Evidence that the written proof has no slip;
not part of the proof.

For each instance (n slots, a randomizer at every history, inputs x_1^0, x_1^1, x_2..x_n) it builds the
objects of the proof section literally:
  mu_i  = average of the n+1 kernels at the current history,   f = densities with respect to mu_i,
  c = max(f_0, f_1)/theta,  lambda_j = f_j - c,  d = f_0 - a f_1,  xi = d/c,
and checks
  [L2]  the two-point inequality on hinge functions;
  [L3]  the one-step inequality at every history, for the hinge functions h(s) = (s - kink)_+
        with kinks at all atoms, and gamma <= 2/(theta+1);
  [L4]  the expansion identity  n (m_0 - a m_1) = sum_T lambda_T c_T sum_{i in T} xi_i  at every output sequence;
  [P5a] Psi_0 (backward recursion over configurations) = sum_T int lambda_T c_T (sum xi)_+ dLambda;
  [P5b] Psi_0 <= Gamma_n(0);
  [A]   H_a(M_0 || M_1) <= Psi_0 / n <= Gamma_n(0)/n = H_a(P_0 || P_1), the last computed from the
        (C, A, Delta) count pair of the theorem statement.
Run:  python3 proof_steps.py [seed] [instances]     (standard library only)
Self-test of the checker:  python3 proof_steps.py 2026 10 degrade   replaces theta by a smaller value
(the randomizers are then not theta-DP) and must report failures.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as F

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2026
n_inst = int(sys.argv[2]) if len(sys.argv) > 2 else 40
DEGRADE = len(sys.argv) > 3 and sys.argv[3] == "degrade"
rnd = random.Random(seed)
pos = lambda t: t if t > 0 else F(0)


def rand_dp_rows(k_in, k_out):
    """k_in output laws on k_out symbols; some entries are zero for all inputs (unused outputs)."""
    dead = set(rnd.sample(range(k_out), rnd.choice([0, 0, 1]))) if k_out > 2 else set()
    rows = []
    for _ in range(k_in):
        v = [F(0) if y in dead else F(rnd.randint(2, 9)) for y in range(k_out)]
        s = sum(v)
        rows.append([t / s for t in v])
    return rows


def count_pair(n, theta):
    """P_0, P_1 of the statement: (A+D, C-A+1-D), (A+1-D, C-A+D)."""
    q = F(2) / (theta + 1)
    P0, P1 = {}, {}
    for c in range(n):
        pc = math.comb(n - 1, c) * q ** c * (1 - q) ** (n - 1 - c)
        for a0 in range(c + 1):
            pa = pc * F(math.comb(c, a0), 2 ** c)
            for dl, pd in ((1, theta / (theta + 1)), (0, 1 / (theta + 1))):
                k0, k1 = (a0 + dl, c - a0 + 1 - dl), (a0 + 1 - dl, c - a0 + dl)
                P0[k0] = P0.get(k0, F(0)) + pa * pd
                P1[k1] = P1.get(k1, F(0)) + pa * pd
    return P0, P1


def hockey(P, Q, a):
    return sum(pos(P.get(z, F(0)) - a * Q.get(z, F(0))) for z in set(P) | set(Q))


def gamma_fn(theta, a):
    """Gamma_k(s) = E (s + V_1 + .. + V_k)_+ for the three-point law nu_a."""
    atoms = [(theta - a, 1 / (theta + 1)), (1 - a * theta, 1 / (theta + 1)), (F(0), (theta - 1) / (theta + 1))]
    cache = {}

    def G(k, s):
        if k == 0:
            return pos(s)
        if (k, s) not in cache:
            cache[(k, s)] = sum(p * G(k - 1, s + v) for v, p in atoms)
        return cache[(k, s)]
    return G, atoms


stats = dict(instances=0, L2=0, L3=0, L4=0, P5=0, A=0, equalities_A=0)
fails = []

# [L2] two-point inequality on hinge functions
for theta in (F(3, 2), F(2), F(3), F(7)):
    for a in (1 / theta, (1 + 1 / theta) / 2, F(1), (theta + 1) / 2, theta):
        pts = [theta - a, 1 - a * theta, theta * (1 - a), F(0)]
        for s in (F(0), F(1, 3), F(-1, 2), F(2)):
            for kink in pts + [(pts[0] + pts[2]) / 2, (pts[1] + pts[3]) / 2, F(1, 7)]:
                h = lambda x: pos(x - (s + kink))
                lhs = (theta + 1) / theta * h(s + theta * (1 - a)) + (theta - 1) / theta * h(s)
                rhs = h(s + theta - a) + h(s + 1 - a * theta)
                stats["L2"] += 1
                if lhs > rhs:
                    fails.append(("L2", theta, a, s, kink))

for inst in range(n_inst):
    n = rnd.choice([2, 2, 3, 3, 4])
    k_out = rnd.choice([2, 3]) if n < 4 else 2
    k_in = rnd.choice([2, 3, 4])
    R = {(i, hst): rand_dp_rows(k_in, k_out) for i in range(n) for hst in itertools.product(range(k_out), repeat=i)}
    theta = max(r[x][y] / r[xp][y] for r in R.values() for x in range(k_in) for xp in range(k_in)
                for y in range(k_out) if r[xp][y] > 0)
    if DEGRADE:                                                      # self-test: understate theta; checks must fail
        theta = 1 + (theta - 1) * F(4, 5)
    inputs0 = [0] + [rnd.randrange(k_in) for _ in range(n - 1)]      # user 1 holds x_1^0 = 0 ...
    inputs1 = [1] + inputs0[1:]                                      # ... or x_1^1 = 1; users 2..n as drawn
    labels = [("b0", 0), ("b1", 1)] + [(j, inputs0[j]) for j in range(1, n)]   # the n+1 kernels

    def dens(i, hst):
        """densities with respect to mu_i(hst, .) = average of the n+1 kernels; returns (mu, {label: f})."""
        rows = R[(i, hst)]
        mu = [sum(rows[x][y] for _, x in labels) / (n + 1) for y in range(k_out)]
        f = {lab: [rows[x][y] / mu[y] if mu[y] > 0 else F(1) for y in range(k_out)] for lab, x in labels}
        return mu, f

    for a in (F(1), (theta + 1) / 2, (1 + 1 / theta) / 2, 1 / theta, theta):
        G, atoms = gamma_fn(theta, a)

        def step(i, hst):
            mu, f = dens(i, hst)
            c = [max(f["b0"][y], f["b1"][y]) / theta for y in range(k_out)]
            xi = [(f["b0"][y] - a * f["b1"][y]) / c[y] if c[y] > 0 else F(0) for y in range(k_out)]
            lam = {j: [f[j][y] - c[y] for y in range(k_out)] for j in range(1, n)}
            return mu, f, c, xi, lam

        # [L3] one-step inequality at every history
        for (i, hst) in R:
            mu, f, c, xi, lam = step(i, hst)
            gam = sum(c[y] * mu[y] for y in range(k_out))
            ok = gam <= F(2) / (theta + 1) and all(v >= 0 for j in lam for v in lam[j])
            for kink in set(xi) | {v for v, _ in atoms}:
                for s in (F(0), F(1, 2), -F(1, 3)):
                    h = lambda x: pos(x - (s + kink))
                    lhs = sum(c[y] * h(s + xi[y]) * mu[y] for y in range(k_out)) + (1 - gam) * h(s)
                    ok = ok and lhs <= sum(p * h(s + v) for v, p in atoms)
            stats["L3"] += 1
            if not ok:
                fails.append(("L3", inst, i, hst, a))

        # densities m_b, the expansion [L4], and the direct value of the sum over T
        hs_true = F(0)
        direct = F(0)
        for z in itertools.product(range(k_out), repeat=n):
            St = [step(i, z[:i]) for i in range(n)]
            Lam = F(1)
            for i in range(n):
                Lam *= St[i][0][z[i]]
            if Lam == 0:
                continue
            m = []
            for b in ("b0", "b1"):
                tot = F(0)
                for pi in itertools.permutations(range(n)):
                    pr = F(1)
                    for i in range(n):
                        pr *= St[i][1][b if pi[i] == 0 else pi[i]][z[i]]
                    tot += pr
                m.append(tot / math.factorial(n))
            expansion = F(0)
            bound = F(0)
            for size in range(1, n + 1):
                for T in itertools.combinations(range(n), size):
                    rest = [l for l in range(n) if l not in T]
                    injs = list(itertools.permutations(range(1, n), len(rest)))
                    lamT = sum(math.prod((St[l][4][tau[q]][z[l]] for q, l in enumerate(rest)), start=F(1)) for tau in injs) / F(len(injs))
                    cT = math.prod((St[i][2][z[i]] for i in T), start=F(1))
                    sx = sum(St[i][3][z[i]] for i in T)
                    expansion += lamT * cT * sx
                    bound += lamT * cT * pos(sx)
            stats["L4"] += 1
            if n * (m[0] - a * m[1]) != expansion:
                fails.append(("L4", inst, z, a))
            hs_true += pos(m[0] - a * m[1]) * Lam
            direct += bound * Lam

        # [P5] backward recursion over configurations (T, tau), with memoisation on (history, T, used)
        def Psi(i, hst, s, used):
            if i == n:
                return pos(s)
            mu, f, c, xi, lam = step(i, hst)
            free = [j for j in range(1, n) if j not in used]
            val = sum(c[y] * mu[y] * Psi(i + 1, hst + (y,), s + xi[y], used) for y in range(k_out) if mu[y] > 0)
            if free:
                val += sum(lam[j][y] * mu[y] * Psi(i + 1, hst + (y,), s, used | {j})
                           for j in free for y in range(k_out) if mu[y] > 0) / len(free)
            return val
        psi0 = Psi(0, (), F(0), frozenset())
        P0, P1 = count_pair(n, theta)
        ref = hockey(P0, P1, a)
        stats["P5"] += 1
        stats["A"] += 1
        if psi0 != direct:
            fails.append(("P5a", inst, a, psi0, direct))
        if not (psi0 <= G(n, F(0))):
            fails.append(("P5b", inst, a))
        if G(n, F(0)) / n != ref and 1 / theta <= a <= theta:
            fails.append(("reference-side", inst, a))
        if not (hs_true <= psi0 / n <= ref):
            fails.append(("A", inst, a, hs_true, psi0 / n, ref))
        if hs_true == ref:
            stats["equalities_A"] += 1
    stats["instances"] += 1

# The equality example of the paper: binary randomized response, theta = 2, n = 2, a = 3/2 gives equality 1/9
rr = [[F(2, 3), F(1, 3)], [F(1, 3), F(2, 3)]]
S0 = {}
S1 = {}
for z in itertools.product(range(2), repeat=2):
    S0[z] = sum(rr[0][z[p[0]]] * rr[0][z[p[1]]] for p in ((0, 1), (1, 0))) / 2
    S1[z] = sum(rr[1][z[p[0]]] * rr[0][z[p[1]]] for p in ((0, 1), (1, 0))) / 2
P0, P1 = count_pair(2, F(2))
ex = (hockey(S0, S1, F(3, 2)), hockey(P0, P1, F(3, 2)))
print("Example (binary RR, theta=2, n=2, a=3/2): H_a(shuffled) =", ex[0], " H_a(P0||P1) =", ex[1])
if ex != (F(1, 9), F(1, 9)):
    fails.append(("example", ex))
print(stats)
print("FAILURES:", len(fails), fails[:3])
print("RESULT", "ok" if not fails else "FAILED")
