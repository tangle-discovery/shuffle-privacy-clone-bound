# Scope-audit stage, part 2: the original k-ary randomized response bound (FMT23 v1 Theorem 5.2) on datasets
# OTHER than the Theorem 5.3 instance. Exact fractions. Finding of this stage, not in the packet, not yet reviewed.
# Run: python3 -I scope_checks2.py
from fractions import Fraction as F
import itertools, math
pos = lambda t: t if t > 0 else F(0)

def hist_law(rows):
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
    n = len(rows); k = len(rows[0]); out = {}
    perms = list(itertools.permutations(range(n)))
    for z in itertools.product(range(k), repeat=n):
        p = sum(math.prod(rows[pi[j]][z[j]] for j in range(n)) for pi in perms) / F(len(perms))
        if p: out[z] = p
    return out
def hs(P, Q, a): return sum(pos(P.get(z, F(0)) - a * Q.get(z, F(0))) for z in set(P) | set(Q))
def kinks(P, Q): return {P[z] / Q[z] for z in P if z in Q and Q[z] > 0}
def krr(k, e): return [[(e if y == x else F(1)) / (e + k - 1) for y in range(k)] for x in range(k)]
def ref3(n, e, p):  # FMT23 P_b(eps0, p)
    first = [[e * p, p, 1 - e * p - p], [p, e * p, 1 - e * p - p]]; other = [p, p, 1 - 2 * p]
    return [{(c[0], c[1]): v for c, v in hist_law([first[b]] + [other] * (n - 1)).items()} for b in (0, 1)]
def ref4(n, e, p, q):  # errata replacement pair P_b(eps0, p, q): counts (n0, n1, n2)
    first = [[e * p, p, 1 - e * p - p, F(0)], [p, e * p, 1 - e * p - p, F(0)]]; other = [p, p, q, 1 - 2 * p - q]
    return [{(c[0], c[1], c[2]): v for c, v in hist_law([first[b]] + [other] * (n - 1)).items()} for b in (0, 1)]
def excess_profile(T0, T1, B0, B1):
    ks = sorted(kinks(T0, T1) | kinks(B0, B1) | {F(1)})
    return [(a, hs(T0, T1, a) - hs(B0, B1, a)) for a in ks]

print("== A. Smallest instance found: e=2, k=3, n=2, X0=(1,1), X1=(2,1) (the other user holds the SAME value as user 1 under X0)")
e = F(2); k = 3; n = 2; p = 1 / (e + k - 1); R = krr(k, e)
T0 = hist_law([R[0], R[0]]); T1 = hist_law([R[1], R[0]]); C = ref3(n, e, p); G = ref3(n, e, 1 / (e + 1)); E4 = ref4(n, e, p, (k - 2) * p)
for a in (F(9, 5), F(7, 4), F(5, 3), F(3, 2), F(1)):
    print(f"   a={a}: true={hs(T0, T1, a)} (sequences, brute force: {hs(seq_law([R[0], R[0]]), seq_law([R[1], R[0]]), a)})"
          f"  original Thm 5.2 bound={hs(C[0], C[1], a)}  errata replacement bound={hs(E4[0], E4[1], a)}  Theorem 1 bound={hs(G[0], G[1], a)}")
prof = excess_profile(T0, T1, C[0], C[1])
print("   excess over the original Thm 5.2 bound at every kink:", [(str(a), str(d)) for a, d in prof])

print("== B. All-equal dataset X0=(1,1,..,1), X1=(2,1,..,1): excess over the original Theorem 5.2 bound, and the top-of-range closed forms")
print("   k   e     n   largest excess        at a     kinks with excess>0     top formula true=(e-a)e^(n-1)p^n  bound=(e-a)p^n  errata replacement >= true at all kinks   Theorem 1 >= true")
allpos = True
for k in (3, 4, 5, 6):
    for e in (F(3, 2), F(2), F(5)):
        for n in (2, 3, 4, 6):
            p = 1 / (e + k - 1)
            lump = lambda x: [(e if x == y else F(1)) * p for y in range(2)] + [(k - 2) * p]   # symbols 3..k exchangeable under R(1), R(2)
            T0 = hist_law([lump(0)] * n); T1 = hist_law([lump(1)] + [lump(0)] * (n - 1))
            C = ref3(n, e, p); G = ref3(n, e, 1 / (e + 1)); E4 = ref4(n, e, p, (k - 2) * p)
            prof = excess_profile(T0, T1, C[0], C[1]); d, a_star = max((d, a) for a, d in prof); posk = [a for a, d in prof if d > 0]
            # top of the range: a between the second-largest likelihood ratio of either pair and e
            second = max(x for x in (kinks(T0, T1) | kinks(C[0], C[1])) if x < e); a_top = (second + e) / 2
            top_true = hs(T0, T1, a_top) == (e - a_top) * e ** (n - 1) * p ** n; top_ref = hs(C[0], C[1], a_top) == (e - a_top) * p ** n
            rep_ok = all(hs(T0, T1, a) <= hs(E4[0], E4[1], a) for a, _ in prof); gen_ok = all(hs(T0, T1, a) <= hs(G[0], G[1], a) for a, _ in prof)
            allpos = allpos and d > 0
            print(f"   {k}  {str(e):>4}  {n}  {str(d):>20}  {str(a_star):>8}   [{min(posk)}, {max(posk)}] ({len(posk)} of {len(prof)})   {top_true}  {top_ref}   {rep_ok}   {gen_ok}")
print("   every row has a positive excess:", allpos)

print("== C. Theorem 5.3 instance X0=(1,3,..,3), X1=(2,3,..,3): is the excess positive at a=1 (total variation), and on which a>=1?")
for k in (4, 5):
    for e in (F(3, 2), F(2), F(5)):
        for n in (2, 3, 4):
            p = 1 / (e + k - 1)
            lump = lambda x: [(e if x == y else F(1)) * p for y in range(3)] + [(k - 3) * p]
            T0 = hist_law([lump(0)] + [lump(2)] * (n - 1)); T1 = hist_law([lump(1)] + [lump(2)] * (n - 1)); C = ref3(n, e, p)
            prof = excess_profile(T0, T1, C[0], C[1]); at1 = dict(prof)[F(1)]
            posk = [a for a, d in prof if d > 0 and a >= 1]; zero_hi = [a for a, d in prof if d == 0 and a > max(posk)]
            E4 = ref4(n, e, p, (k - 2) * p); rep_ok = all(hs(T0, T1, a) <= hs(E4[0], E4[1], a) for a, _ in prof)
            print(f"   k={k} e={e} n={n}: excess at a=1: {at1};  kinks a>=1 with excess>0: {[str(a) for a in posk]};  kinks above them with zero excess: {[str(a) for a in zero_hi]};  errata replacement holds: {rep_ok}")

print("== D. Every dataset over [k] for non-adaptive kRR, small sizes: does Theorem 1's bound hold, does the errata replacement hold, where does the original fail?")
for k, e, n in ((3, F(2), 2), (3, F(2), 3), (3, F(5), 3), (3, F(3, 2), 4), (4, F(2), 2), (4, F(2), 3), (4, F(5), 3), (5, F(2), 3)):
    R = krr(k, e); p = 1 / (e + k - 1); C = ref3(n, e, p); G = ref3(n, e, 1 / (e + 1)); E4 = ref4(n, e, p, (k - 2) * p)
    fails = []; gen_bad = 0; rep_bad = 0; tot = 0
    for others in itertools.combinations_with_replacement(range(k), n - 1):
        T0 = hist_law([R[0]] + [R[x] for x in others]); T1 = hist_law([R[1]] + [R[x] for x in others])
        for (U, V, c, g, r4) in ((T0, T1, C, G, E4), (T1, T0, C[::-1], G[::-1], E4[::-1])):
            ks = sorted(kinks(U, V) | kinks(c[0], c[1]) | kinks(g[0], g[1]) | kinks(r4[0], r4[1])); tot += 1
            d = max(hs(U, V, a) - hs(c[0], c[1], a) for a in ks)
            if d > 0: fails.append((tuple(x + 1 for x in others), str(d)))
            gen_bad += any(hs(U, V, a) > hs(g[0], g[1], a) for a in ks); rep_bad += any(hs(U, V, a) > hs(r4[0], r4[1], a) for a in ks)
    print(f"   k={k} e={e} n={n}: {tot} dataset/direction pairs; Theorem 1 violated: {gen_bad}; errata replacement violated: {rep_bad}; original Thm 5.2 violated on {len(fails)}: others' values and largest excess {fails}")
