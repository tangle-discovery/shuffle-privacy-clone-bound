# Independent numeric recheck of the privacy lane's claim (own code, not the lane's):
# for every eps0-DP local randomizer, hockey-stick divergence of the shuffled outputs on neighbouring datasets
# is at most that of the reference pair B (user 1: (e,1)/(e+1) or (1,e)/(e+1); others iid (1,1,e-1)/(e+1) on {0,1,2}).
import itertools, random, math
def hs(P, Q, a): return sum(max(P.get(z, 0.0) - a * Q.get(z, 0.0), 0.0) for z in set(P) | set(Q))
def shuffled(R, xs):  # R[x] = list of output probs; xs = inputs of users 1..n; law of the shuffled sequence
    n = len(xs); S = range(len(R[0])); out = {}
    perms = list(itertools.permutations(range(n)))
    for z in itertools.product(S, repeat=n):
        p = sum(math.prod(R[xs[pi[k]]][z[k]] for k in range(n)) for pi in perms) / len(perms)
        if p > 0: out[z] = p
    return out
def reference(e, n, b):
    om = [1 / (e + 1), 1 / (e + 1), (e - 1) / (e + 1)]; rho = [(e, 1, 0), (1, e, 0)][b]; out = {}
    for y in itertools.product(range(3), repeat=n):
        p = math.prod(om[v] for v in y) * sum(rho[v] for v in y) / n
        if p > 0: out[y] = p
    return out
def ldp_e(R): return max(R[x][y] / R[xp][y] for x in range(len(R)) for xp in range(len(R)) for y in range(len(R[0])))
random.seed(7); worst = -1.0; cases = 0; tight = 0
def randomizer(k_in, k_out, style):
    if style == "krr":  # k-ary randomized response with a random e
        e = random.uniform(1.2, 6.0); return [[(e if y == x else 1.0) / (e + k_out - 1) for y in range(k_out)] for x in range(k_in)]
    rows = []
    for _ in range(k_in):
        v = [random.uniform(0.15, 1.0) ** random.choice([1, 3]) for _ in range(k_out)]; s = sum(v); rows.append([t / s for t in v])
    return rows
for trial in range(1500):
    n = random.choice([2, 3, 4]); k_out = random.choice([2, 3, 4]) if n < 4 else random.choice([2, 3])
    style = "krr" if trial % 5 == 0 else "rand"; k_in = k_out if style == "krr" else random.choice([2, 3, 4])
    R = randomizer(k_in, k_out, style); e = ldp_e(R)
    if e > 12: continue
    others = [random.randrange(k_in) for _ in range(n - 1)]; x0, x1 = random.sample(range(k_in), 2) if k_in > 1 else (0, 0)
    P0 = shuffled(R, [x0] + others); P1 = shuffled(R, [x1] + others); B0 = reference(e, n, 0); B1 = reference(e, n, 1)
    for j in range(61):
        a = (1 / e) * (e * e) ** (j / 60)
        for (U, V, C, D) in ((P0, P1, B0, B1), (P1, P0, B1, B0)):
            gap = hs(U, V, a) - hs(C, D, a); worst = max(worst, gap); tight += abs(gap) < 1e-12
    cases += 1
print(f"instances {cases}, largest (true - bound) over all a and both directions: {worst:.3e}  (must be <= 0 up to rounding); exact ties: {tight}")
