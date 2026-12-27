# Scope-audit stage: own exact-fraction recomputation of every worked example in draft v1.
# Shares no code with checks/exact_adaptive.py, checks/shuffle_recheck.py or checks/gain.py.
# Run: python3 -I scope_checks.py
from fractions import Fraction as F
import itertools, math

pos = lambda t: t if t > 0 else F(0)

def hist_law(rows):
    """Law of the histogram of independent reports; rows[i][y] = Pr(user i reports y)."""
    k = len(rows[0]); dist = {tuple([0] * k): F(1)}
    for r in rows:
        nd = {}
        for h, p in dist.items():
            for y in range(k):
                if r[y] == 0: continue
                h2 = list(h); h2[y] += 1; h2 = tuple(h2)
                nd[h2] = nd.get(h2, F(0)) + p * r[y]
        dist = nd
    return dist

def seq_law(rows):
    """Law of the uniformly shuffled sequence (brute force over permutations)."""
    n = len(rows); k = len(rows[0]); out = {}
    perms = list(itertools.permutations(range(n)))
    for z in itertools.product(range(k), repeat=n):
        p = sum(math.prod(rows[pi[j]][z[j]] for j in range(n)) for pi in perms) / F(len(perms))
        if p: out[z] = p
    return out

def hs(P, Q, a):
    return sum(pos(P.get(z, F(0)) - a * Q.get(z, F(0))) for z in set(P) | set(Q))

def kinks(P, Q):
    return {P[z] / Q[z] for z in P if z in Q and Q[z] > 0}

def krr(k, e):
    return [[(e if y == x else F(1)) / (e + k - 1) for y in range(k)] for x in range(k)]

def ref_pair_counts(n, e, q):
    """The count pair (A+D, C-A+1-D), (A+1-D, C-A+D): C~Bin(n-1,q), A~Bin(C,1/2), D~Bern(e/(e+1))."""
    P0, P1 = {}, {}
    for c in range(n):
        pc = F(math.comb(n - 1, c)) * q ** c * (1 - q) ** (n - 1 - c)
        for a0 in range(c + 1):
            pa = F(math.comb(c, a0), 2 ** c)
            for d, pd in ((1, e / (e + 1)), (0, 1 / (e + 1))):
                k0 = (a0 + d, c - a0 + 1 - d); k1 = (a0 + 1 - d, c - a0 + d)
                P0[k0] = P0.get(k0, F(0)) + pc * pa * pd
                P1[k1] = P1.get(k1, F(0)) + pc * pa * pd
    return P0, P1

def ref_pair_three(n, e, p):
    """FMT23 pair P_b(eps0, p): one report from (ep, p, 1-ep-p) or (p, ep, 1-ep-p), n-1 from (p, p, 1-2p); counts (n0, n1)."""
    first = [[e * p, p, 1 - e * p - p], [p, e * p, 1 - e * p - p]]; other = [p, p, 1 - 2 * p]
    out = []
    for b in (0, 1):
        h = hist_law([first[b]] + [other] * (n - 1))
        out.append({(c[0], c[1]): v for c, v in h.items()})
    return out

def nu_side(n, e, a):
    """(1/n) E (V_1+...+V_n)_+ with V iid nu_a: mass 1/(e+1) at e-a, 1/(e+1) at 1-ae, (e-1)/(e+1) at 0."""
    tot = F(0)
    for j in range(n + 1):
        for l in range(n + 1 - j):
            pr = F(math.factorial(n), math.factorial(j) * math.factorial(l) * math.factorial(n - j - l)) * (e - 1) ** (n - j - l) / (e + 1) ** n
            tot += pr * pos(j * (e - a) + l * (1 - a * e))
    return tot / n

def max_excess(T0, T1, B0, B1):
    """max over a of H_a(T0||T1) - H_a(B0||B1), exact: both curves are piecewise linear in a, so the max is at a kink or an end."""
    best = None
    for a in sorted(kinks(T0, T1) | kinks(B0, B1) | {F(0)}):
        d = hs(T0, T1, a) - hs(B0, B1, a)
        if best is None or d > best[0]: best = (d, a)
    return best

print("== 1. Hand check (draft Remark 8): e=2, n=2, binary RR, X0=(0,0), X1=(1,0), a=3/2")
e = F(2); a = F(3, 2); R = krr(2, e)
S0 = hist_law([R[0], R[0]]); S1 = hist_law([R[1], R[0]])
ones0 = [S0.get((2 - j, j), F(0)) for j in range(3)]; ones1 = [S1.get((2 - j, j), F(0)) for j in range(3)]
print("   law of the number of ones under X0:", ones0, " under X1:", ones1)
print("   H_a(S0||S1) =", hs(S0, S1, a), "  sequences (brute force):", hs(seq_law([R[0], R[0]]), seq_law([R[1], R[0]]), a))
B0, B1 = ref_pair_counts(2, e, F(2) / (e + 1))
print("   H_a(P0||P1) from the (C,A,Delta) counts =", hs(B0, B1, a), "  from nu_a =", nu_side(2, e, a))

print("== 2. Lemma 3 identity, counts versus nu_a, exact")
pts = 0; bad = 0
for n in range(1, 7):
    for e in (F(3, 2), F(2), F(3), F(5), F(17, 4)):
        B0, B1 = ref_pair_counts(n, e, F(2) / (e + 1)); T = ref_pair_three(n, e, 1 / (e + 1))
        for a in (1 / e, F(1, 2) + 1 / (2 * e), F(1), (e + 1) / 2, F(7, 5) if F(7, 5) < e else e, e, F(0), e + 1, 1 / (2 * e)):
            v = hs(B0, B1, a); pts += 1
            if F(1) / e <= a <= e and v != nu_side(n, e, a): bad += 1
            if v != hs(T[0], T[1], a): bad += 1
print("   points:", pts, " mismatches:", bad, " (for a outside [1/e,e] only the two count constructions are compared)")

print("== 3. k-ary randomized response remark (draft Remark 11): e=2, k=4, n=2, X0=(1,3), X1=(2,3), a=8/5")
for k in (3, 4, 5):
    e = F(2); R = krr(k, e); p = 1 / (e + k - 1)
    T0 = hist_law([R[0], R[2]]); T1 = hist_law([R[1], R[2]])
    C = ref_pair_three(2, e, p); G = ref_pair_three(2, e, 1 / (e + 1))
    d, a_star = max_excess(T0, T1, C[0], C[1])
    print(f"   k={k}: at a=8/5 true={hs(T0, T1, F(8, 5))} claimed={hs(C[0], C[1], F(8, 5))} general={hs(G[0], G[1], F(8, 5))};"
          f" largest excess over a = {d} at a={a_star}; true<=general for all a: {max_excess(T0, T1, G[0], G[1])[0] <= 0}")
    if k == 4:
        print("        brute-force over sequences, k=4:", hs(seq_law([R[0], R[2]]), seq_law([R[1], R[2]]), F(8, 5)))
    if k == 3:
        vals = {str(a): str(hs(T0, T1, a)) for a in sorted(kinks(T0, T1))}
        print("        k=3 values of H_a at its kinks:", vals)

print("== 4. Where the original Theorem 5.2 fails: Theorem 5.3 instance X0=(1,3,..,3), X1=(2,3,..,3)")
print("   k   e     n   largest excess (exact)        at a      a-range with excess>0 (kinks only)   fails in other direction too")
rows = []
for k in (3, 4, 5, 6, 8):
    for e in (F(3, 2), F(2), F(5)):
        for n in (2, 3, 4, 6, 8):
            p = 1 / (e + k - 1)
            # symbols 4..k are exchangeable under all three laws, so lump them into one symbol (exact; cross-checked below)
            lump = lambda x: [(e if x == y else F(1)) * p for y in range(3)] + ([(k - 3) * p] if k > 3 else [])
            T0 = hist_law([lump(0)] + [lump(2)] * (n - 1)); T1 = hist_law([lump(1)] + [lump(2)] * (n - 1))
            C = ref_pair_three(n, e, p)
            ks = sorted(kinks(T0, T1) | kinks(C[0], C[1]))
            ex = [(hs(T0, T1, a) - hs(C[0], C[1], a), a) for a in ks]
            d, a_star = max(ex); posr = [a for dd, a in ex if dd > 0]
            rev = max_excess(T1, T0, C[1], C[0])[0]
            rows.append((k, e, n, d, a_star))
            print(f"   {k}  {str(e):>4}  {n}   {str(d):>28}  {str(a_star):>8}   "
                  f"{('[' + str(min(posr)) + ', ' + str(max(posr)) + ']') if posr else 'none':>30}   {rev > 0}")
print("   all k=3 rows zero:", all(d == 0 for k, e, n, d, a in rows if k == 3), "  all k>=4 rows positive:", all(d > 0 for k, e, n, d, a in rows if k >= 4))
# cross-check of the lumping on full alphabets
okl = True
for k, e, n in ((4, F(2), 2), (4, F(2), 3), (5, F(3, 2), 3), (6, F(5), 2), (5, F(2), 4)):
    R = krr(k, e); p = 1 / (e + k - 1)
    T0 = hist_law([R[0]] + [R[2]] * (n - 1)); T1 = hist_law([R[1]] + [R[2]] * (n - 1)); C = ref_pair_three(n, e, p)
    full = max_excess(T0, T1, C[0], C[1])
    lumped = [r for r in rows if r[0] == k and r[1] == e and r[2] == n]
    if lumped and (lumped[0][3], lumped[0][4]) != full: okl = False
print("   lumped alphabet agrees with the full alphabet on the cross-check rows:", okl)

print("== 5. Is the original Theorem 5.2 bound respected at k=3 on EVERY dataset (non-adaptive 3RR)?")
worst = None; cnt = 0
for e in (F(3, 2), F(2), F(5)):
    R = krr(3, e); p = 1 / (e + 2)
    for n in (2, 3, 4, 5):
        C = ref_pair_three(n, e, p)
        for others in itertools.combinations_with_replacement(range(3), n - 1):
            for x0, x1 in ((0, 1),):
                T0 = hist_law([R[x0]] + [R[x] for x in others]); T1 = hist_law([R[x1]] + [R[x] for x in others])
                for (U, V, c0, c1) in ((T0, T1, C[0], C[1]), (T1, T0, C[1], C[0])):
                    d, a_star = max_excess(U, V, c0, c1); cnt += 1
                    if worst is None or d > worst[0]: worst = (d, a_star, e, n, others)
print("   dataset/direction pairs:", cnt, " largest excess:", worst)

print("== 6. Where binary randomized response attains the bound of Theorem 1: X0=(0,0,..,0), X1=(1,0,..,0)")
print("   n   e     a_n=((n-1)e+1)/(n-1+e)   equality at all kinks >= a_n   strict gap at all kinks in (1/e, a_n)   closed form (e-a)e^(n-1)/(e+1)^n matches on [a_n,e]")
for e in (F(3, 2), F(2), F(5)):
    for n in (2, 3, 4, 6, 9):
        R = krr(2, e); T0 = hist_law([R[0]] * n); T1 = hist_law([R[1]] + [R[0]] * (n - 1))
        B0, B1 = ref_pair_counts(n, e, F(2) / (e + 1)); an = ((n - 1) * e + 1) / (n - 1 + e)
        ks = sorted(kinks(T0, T1) | kinks(B0, B1) | {an, e, (an + e) / 2, (an + 1 / e) / 2})
        eq_hi = all(hs(T0, T1, a) == hs(B0, B1, a) for a in ks if an <= a <= e)
        gap_lo = all(hs(T0, T1, a) < hs(B0, B1, a) for a in ks if 1 / e < a < an)
        cf = all(hs(B0, B1, a) == (e - a) * e ** (n - 1) / (e + 1) ** n for a in ks if an <= a <= e)
        print(f"   {n}  {str(e):>4}  {str(an):>12}             {eq_hi}                        {gap_lo}                               {cf}")
