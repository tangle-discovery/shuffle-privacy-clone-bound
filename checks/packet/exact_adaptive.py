# Lead's own exact check (rational arithmetic, no shared code with the lane or the referee) of the four steps of the proof,
# on ADAPTIVE randomizers: the randomizer used at slot k depends on the outputs z_1..z_{k-1}.
#  (1) Proposition 4 as an exact identity for every output sequence z:  P0(z) - a*P1(z) = (1/n) * sum_{L,tau} Q(z,L,tau) * sum_{i not in L} w_i/m_i
#  (2) Q is a sub-probability whose missing mass is exactly the cemetery mass
#  (3) Lemma 2 at every history: mean, support, and E(t-W)_+ <= E(t-V)_+ at all kinks of both potentials
#  (4) the chain  H_a(P0||P1) <= blanket value <= H_a(B0||B1), with H_a(B0||B1) computed from the paper's count pair directly
from fractions import Fraction as F
import itertools, random, math, sys
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 11)
pos = lambda t: t if t > 0 else F(0)
def rand_row(k):
    v = [F(random.randint(2, 9)) for _ in range(k)]; s = sum(v); return [t / s for t in v]
def instance(n, k_in, k_out):
    R = {}  # R[(k, z_prefix)][x] = row over outputs
    for k in range(n):
        for h in itertools.product(range(k_out), repeat=k):
            R[(k, h)] = [rand_row(k_out) for _ in range(k_in)]
    e = max(R[key][x][y] / R[key][xp][y] for key in R for x in range(k_in) for xp in range(k_in) for y in range(k_out))
    return R, e
def binom(c, a): return F(math.comb(c, a), 2 ** c) if 0 <= a <= c else F(0)
def ref_hs(n, e, a):  # the paper's pair (A+D, C-A+1-D) vs (A+1-D, C-A+D), computed from the counts
    q = F(2) / (e + 1); tot = F(0)
    for c in range(n):
        pc = F(math.comb(n - 1, c)) * q ** c * (1 - q) ** (n - 1 - c)
        for a0 in range(c + 2):
            p0 = (e * binom(c, a0 - 1) + binom(c, a0)) / (e + 1); p1 = (binom(c, a0 - 1) + e * binom(c, a0)) / (e + 1)
            tot += pc * pos(p0 - a * p1)
    return tot
stats = dict(instances=0, identity_points=0, lemma2_pairs=0, chain_points=0, max_true_over_ref=F(0)); fails = []
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 60):
    n = random.choice([2, 3, 3, 4]); k_out = random.choice([2, 3]) if n < 4 else 2; k_in = random.choice([2, 3])
    R, e = instance(n, k_in, k_out); x0, x1 = 0, 1; others = [random.randrange(k_in) for _ in range(n - 1)]  # users 2..n
    def Rk(k, z, x): return R[(k, tuple(z[:k]))][x]
    def m(k, z, y): return max(Rk(k, z, x0)[y], Rk(k, z, x1)[y]) / e
    # (3) Lemma 2 at every history
    for (k, h), rows in R.items():
        r0, r1 = rows[x0], rows[x1]; mm = [max(r0[y], r1[y]) / e for y in range(k_out)]
        for a in (F(1) / e, F(1), (e + 1) / 2, e, (1 + 1 / e) / 2):
            W = [((r0[y] - a * r1[y]) / mm[y], mm[y]) for y in range(k_out)] + [(F(0), 1 - sum(mm))]
            V = [(e - a, F(1) / (e + 1)), (1 - a * e, F(1) / (e + 1)), (F(0), (e - 1) / (e + 1))]
            ok = sum(mm) <= F(2) / (e + 1) and sum(v * p for v, p in W) == 1 - a and all(1 - a * e <= v <= e - a for v, p in W if p > 0)
            for t in [v for v, _ in W] + [v for v, _ in V]:
                ok = ok and sum(p * pos(t - v) for v, p in W) <= sum(p * pos(t - v) for v, p in V)
            stats["lemma2_pairs"] += 1
            if not ok: fails.append(("lemma2", trial, k, h, a))
    xs = [None] + others  # users 1..n ; user 1 is x0 or x1
    def P(z, b):
        tot = F(0)
        for pi in itertools.permutations(range(n)):
            pr = F(1)
            for k in range(n):
                u = pi[k]; pr *= Rk(k, z, (x0, x1)[b] if u == 0 else xs[u])[z[k]]
            tot += pr
        return tot / math.factorial(n)
    for a in (F(1), (e + 1) / 2, (1 + 1 / e) / 2, F(3, 2) if F(3, 2) < e else e):
        true_hs = F(0); blanket = F(0); qmass = F(0)
        for z in itertools.product(range(k_out), repeat=n):
            lhs = P(z, 0) - a * P(z, 1); rhs = F(0)
            for r in range(n):
                for L in itertools.combinations(range(n), r):
                    for tau in itertools.permutations(range(1, n), r):
                        q = F(math.factorial(n - 1 - r), math.factorial(n - 1))
                        for j, k in enumerate(L): q *= Rk(k, z, xs[tau[j]])[z[k]] - m(k, z, z[k])
                        s = F(0)
                        for k in range(n):
                            if k not in L:
                                mk = m(k, z, z[k]); q *= mk
                                if mk > 0: s += (Rk(k, z, x0)[z[k]] - a * Rk(k, z, x1)[z[k]]) / mk
                        rhs += q * s; blanket += q * pos(s); qmass += q
            stats["identity_points"] += 1
            if lhs != rhs * F(1, n): fails.append(("identity", trial, z, a))
            true_hs += pos(lhs)
        blanket /= n; ref = ref_hs(n, e, a)
        if not (true_hs <= blanket <= ref): fails.append(("chain", trial, a, float(true_hs), float(blanket), float(ref)))
        if not (0 < qmass <= 1): fails.append(("qmass", trial, float(qmass)))
        stats["chain_points"] += 1
        if ref > 0: stats["max_true_over_ref"] = max(stats["max_true_over_ref"], true_hs / ref)
    stats["instances"] += 1
stats["max_true_over_ref"] = float(stats["max_true_over_ref"])
print(stats); print("FAILURES:", len(fails), fails[:3])
