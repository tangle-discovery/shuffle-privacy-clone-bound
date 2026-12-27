# Scope-audit stage: (1) the errata's class E(eps0) versus the draft's paraphrase R(x) >= (R(x')+R(x''))/(e+1);
# (2) a candidate example of an eps0-DP randomizer OUTSIDE the class; (3) Theorem 1's bound on it, exact, small n.
# Candidate example found by this stage; not in the packet; not reviewed. Run: python3 -I scope_errata_class.py
from fractions import Fraction as F
import itertools, math
pos = lambda t: t if t > 0 else F(0)
def hist_law(rows):
    k = len(rows[0]); dist = {tuple([0] * k): F(1)}
    for r in rows:
        nd = {}
        for h, p in dist.items():
            for y in range(k):
                h2 = list(h); h2[y] += 1; h2 = tuple(h2); nd[h2] = nd.get(h2, F(0)) + p * r[y]
        dist = nd
    return dist
def hs(P, Q, a): return sum(pos(P.get(z, F(0)) - a * Q.get(z, F(0))) for z in set(P) | set(Q))
def kinks(P, Q): return {P[z] / Q[z] for z in P if z in Q and Q[z] > 0}
def ref(n, e):
    first = [[e / (e + 1), 1 / (e + 1), F(0)], [1 / (e + 1), e / (e + 1), F(0)]]; other = [1 / (e + 1), 1 / (e + 1), (e - 1) / (e + 1)]
    return [{(c[0], c[1]): v for c, v in hist_law([first[b]] + [other] * (n - 1)).items()} for b in (0, 1)]
def in_class(R, e):
    """errata class: for every triple (x', x'', x): Q0 := (e R(x') - R(x''))/(e-1), Q1 := (e R(x'') - R(x'))/(e-1) are the only
    solutions of the first two equations; membership is then R(x) - (Q0+Q1)/(e+1) >= 0, and Q0 + Q1 = R(x') + R(x'')."""
    bad = []
    for xp, xpp, x in itertools.product(range(len(R)), repeat=3):
        if xp == xpp: continue
        q0 = [(e * R[xp][y] - R[xpp][y]) / (e - 1) for y in range(len(R[0]))]; q1 = [(e * R[xpp][y] - R[xp][y]) / (e - 1) for y in range(len(R[0]))]
        assert min(q0) >= 0 and min(q1) >= 0 and sum(q0) == 1 and sum(q1) == 1
        assert all(q0[y] + q1[y] == R[xp][y] + R[xpp][y] for y in range(len(R[0])))
        if any(R[x][y] < (R[xp][y] + R[xpp][y]) / (e + 1) for y in range(len(R[0]))): bad.append((xp + 1, xpp + 1, x + 1))
    return bad
for e in (F(3, 2), F(2), F(5)):
    krr3 = [[(e if y == x else F(1)) / (e + 2) for y in range(3)] for x in range(3)]
    comp = [[(F(1) if y == x else e) / (2 * e + 1) for y in range(3)] for x in range(3)]   # report anything but your value with weight e
    dp = lambda R: max(R[x][y] / R[xp][y] for x in range(3) for xp in range(3) for y in range(3))
    print(f"e={e}: 3RR exact DP level {dp(krr3)}, triples violating the class condition: {in_class(krr3, e)}")
    print(f"e={e}: complement randomizer exact DP level {dp(comp)}, triples (x', x'', x) violating the class condition: {in_class(comp, e)}")
    for n in (2, 3, 4, 5):
        G = ref(n, e); worst = None
        for others in itertools.combinations_with_replacement(range(3), n - 1):
            T0 = hist_law([comp[0]] + [comp[x] for x in others]); T1 = hist_law([comp[1]] + [comp[x] for x in others])
            for U, V, g in ((T0, T1, G), (T1, T0, G[::-1])):
                d = max(hs(U, V, a) - hs(g[0], g[1], a) for a in sorted(kinks(U, V) | kinks(g[0], g[1])))
                worst = d if worst is None else max(worst, d)
        print(f"      n={n}: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: {worst}")
