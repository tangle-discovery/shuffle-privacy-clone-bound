# Outputs of the check runs

These are historical outputs from 15 December 2026. Some outputs are abbreviated. The first commands use the repository root. Later checks use their respective script directories. The original table comparison also used a separate gain.json file.

## Proposition on k-ary randomized response (exact)

Command: `python3 -I checks/krr_theorem52.py`

```text
Instance: theta = 2, n = 2, X0 = (1,3), X1 = (2,3), hockey-stick order a = 8/5
  k = 3: H_a(shuffled) = 3/80,  claimed bound = 3/80,  general bound (main theorem) = 4/45
  k = 4: H_a(shuffled) = 3/125,  claimed bound = 2/125,  general bound (main theorem) = 4/45
  ASSERTED: k = 4 gives 3/125 > 2/125.
Largest excess  max_a [H_a(shuffled) - H_a(claimed bound)]  (exact; both curves are piecewise
linear in a, so the maximum is at a kink); X0 = (1,3,..,3), X1 = (2,3,..,3):
   k  theta  n   largest excess   at a
   3    3/2  2                0   3/2
   3    3/2  3                0   3/2
   3    3/2  4                0   3/2
   3      2  2                0   2
   3      2  3                0   2
   3      2  4                0   2
   3      5  2                0   5
   3      5  3                0   5
   3      5  4                0   5
   4    3/2  2            2/729   23/18
   4    3/2  3           4/3159   31/26
   4    3/2  4          8/12393   39/34
   4      2  2            1/125   8/5
   4      2  3            4/875   10/7
   4      2  4           4/1875   4/3
   4      5  2             1/32   4
   4      5  3             1/32   17/5
   4      5  4          25/1024   3
   5    3/2  2           4/1573   33/26
   5    3/2  3         32/25289   45/38
   5    3/2  4       288/366025   57/50
   5      2  2            1/126   11/7
   5      2  3            1/270   7/5
   5      2  4            1/351   17/13
   5      5  2           16/405   19/5
   5      5  3         320/9477   41/13
   5      5  4          50/2187   11/4
   6    3/2  2           6/2873   43/34
   6    3/2  3         72/54925   59/50
   6    3/2  4       216/314171   25/22
   6      2  2            1/147   14/9
   6      2  3          18/4459   18/13
   6      2  4        108/40817   22/17
   6      5  2             1/25   11/3
   6      5  3            3/100   3
   6      5  4          27/1250   13/5
all k = 3 rows are 0: True   all k >= 4 rows are positive: True
RESULT ok
```

## Steps of the proof of the main theorem (exact), seed 2026

Command: `python3 -I checks/proof_steps.py 2026 40`

```text
Example (binary RR, theta=2, n=2, a=3/2): H_a(shuffled) = 1/9  H_a(P0||P1) = 1/9
{'instances': 40, 'L2': 560, 'L3': 1765, 'L4': 2355, 'P5': 200, 'A': 200, 'equalities_A': 80}
FAILURES: 0 []
RESULT ok
```

## Steps of the proof of the main theorem (exact), seed 7

Command: `python3 -I checks/proof_steps.py 7 40`

```text
Example (binary RR, theta=2, n=2, a=3/2): H_a(shuffled) = 1/9  H_a(P0||P1) = 1/9
{'instances': 40, 'L2': 560, 'L3': 1265, 'L4': 1665, 'P5': 200, 'A': 200, 'equalities_A': 80}
FAILURES: 0 []
RESULT ok
```

## Self-test of proof_steps.py: theta understated, failures expected

Command: `python3 -I checks/proof_steps.py 2026 10 degrade`

```text
Example (binary RR, theta=2, n=2, a=3/2): H_a(shuffled) = 1/9  H_a(P0||P1) = 1/9
{'instances': 10, 'L2': 560, 'L3': 525, 'L4': 640, 'P5': 50, 'A': 50, 'equalities_A': 20}
FAILURES: 52 [('L3', 0, 1, (0,), Fraction(1, 1)), ('L3', 0, 1, (0,), Fraction(9, 5)), ('L3', 0, 1, (0,), Fraction(9, 13))]
RESULT FAILED
```

## Constants of the first-order and tail theorems

Command: `python3 checks/constants.py`

```text
   support ('p1', 'p6')  weights [1/(theta + 1), theta/(theta + 1)]   E(U0-U1)^2 = (theta - 1)**2/theta
   support ('p2', 'p5')  weights [1/(theta + 1), theta/(theta + 1)]   E(U0-U1)^2 = (theta - 1)**2/theta
   support ('p3', 'p4')  weights [1/(theta + 1), theta/(theta + 1)]   E(U0-U1)^2 = 0
   support ('p1', 'p2', 'p4')  weights [1/(theta + 2), 1/(theta + 2), theta/(theta + 2)]   E(U0-U1)^2 = 2*(theta - 1)**2/(theta + 2)
   support ('p3', 'p5', 'p6')  weights [1/(2*theta + 1), theta/(2*theta + 1), theta/(2*theta + 1)]   E(U0-U1)^2 = 2*(theta - 1)**2/(theta*(2*theta + 1))
1. vertex laws: the five supports and their values are as stated; J* = (theta-1)^2 max{1/theta, 2/(theta+2)}
2. maximum over all vertex laws with mean (1,1) equals J*(theta) at theta = 11/10, 3/2, 2, 3, 8
3. Var(nu_1)/J* = 2 theta/(theta+1) for theta <= 2 and (theta+2)/(theta+1) for theta >= 2; both are 4/3 at theta = 2
4. 3 theta (theta^2-1) b n / kappa = 1/2 at b = 2 theta (theta-1)/n;  sqrt(2) exp(5/6) = 3.25407 < 3.26;  exp(1/4) = 1.28403 < 1.29
5. theta = 2: J* = 1/2 ; sqrt(J*/(2 pi)) = 0.282095 ; c = 0.01: t_c = 1.80373 , t_c sqrt(J*) = 1.2754 ; logarithmic form sqrt(2 J* ln(1/c)) = 2.146
6. theta = 2: kappa = 144 ; c'' = 2.6667 ; c' = kappa/J* + c'' = 290.67 ; c(theta) = 2(theta-1)sqrt(theta J*) + 2 theta(theta-1) = 6.0
RESULT ok
```

## Packet: exact_adaptive.py, seed 11

Command: `python3 -I exact_adaptive.py 11 60`

```text
{'instances': 60, 'identity_points': 3716, 'lemma2_pairs': 3120, 'chain_points': 240, 'max_true_over_ref': 0.8267489711934156}
FAILURES: 0 []
```

## Packet: exact_adaptive.py, seed 12

Command: `python3 -I exact_adaptive.py 12 60`

```text
{'instances': 60, 'identity_points': 3324, 'lemma2_pairs': 2940, 'chain_points': 240, 'max_true_over_ref': 0.8687984209797313}
FAILURES: 0 []
```

## Packet: shuffle_recheck.py (floats)

Command: `python3 -I shuffle_recheck.py`

```text
instances 884, largest (true - bound) over all a and both directions: 7.772e-16  (must be <= 0 up to rounding); exact ties: 6282
```

## Packet: verify.py full

Command: `python3 -I verify.py full`

```text
RULER SELF-TEST ok: the checker rejects a too-strong bound and (star) outside [1/theta, theta]
PART A ok: inequality (star) holds on 858 exact hinge instances
PART B ok: n=1 domain=2 e^eps0=2 vertices=2 datasets=1 alphas=5  (min slack so far 0 = 0)
PART B ok: n=2 domain=3 e^eps0=2 vertices=6 datasets=3 alphas=5  (min slack so far 0 = 0)
PART B ok: n=2 domain=3 e^eps0=3 vertices=6 datasets=3 alphas=5  (min slack so far 0 = 0)
PART B ok: n=2 domain=3 e^eps0=3/2 vertices=6 datasets=3 alphas=5  (min slack so far 0 = 0)
PART B ok: n=3 domain=3 e^eps0=2 vertices=6 datasets=6 alphas=7  (min slack so far 0 = 0)
PART B ok: n=3 domain=3 e^eps0=3 vertices=6 datasets=6 alphas=7  (min slack so far 0 = 0)
PART B ok: n=3 domain=4 e^eps0=2 vertices=42 datasets=10 alphas=7  (min slack so far 0 = 0)
PART B ok: n=4 domain=3 e^eps0=2 vertices=6 datasets=10 alphas=9  (min slack so far 0 = 0)
PART B: no violation; optimum adaptive strategy never exceeds the bound
ALL CHECKS PASSED
exit=0
```

## Packet: gain.py (Table 1, floats)

Command: `python3 -I gain.py`

```text
{'n': 1000, 'eps0': 0.5, 'old': 0.0705, 'new': 0.0627, 'ratio': 1.125, 'clones_old': 606, 'clones_new': 754}
{'n': 1000, 'eps0': 1, 'old': 0.1824, 'new': 0.1487, 'ratio': 1.227, 'clones_old': 368, 'clones_new': 537}
{'n': 1000, 'eps0': 2, 'old': 0.5455, 'new': 0.3971, 'ratio': 1.374, 'clones_old': 135, 'clones_new': 238}
{'n': 1000, 'eps0': 3, 'old': 1.2646, 'new': 0.8231, 'ratio': 1.536, 'clones_old': 50, 'clones_new': 95}
{'n': 1000, 'eps0': 4, 'old': 3.99, 'new': 1.8529, 'ratio': 2.153, 'clones_old': 18, 'clones_new': 36}
{'n': 1000, 'eps0': 5, 'old': 5.0, 'new': 4.9992, 'ratio': 1.0, 'clones_old': 7, 'clones_new': 13}
{'n': 10000, 'eps0': 0.5, 'old': 0.0204, 'new': 0.0181, 'ratio': 1.126, 'clones_old': 6065, 'clones_new': 7550}
{'n': 10000, 'eps0': 1, 'old': 0.053, 'new': 0.0432, 'ratio': 1.227, 'clones_old': 3678, 'clones_new': 5378}
{'n': 10000, 'eps0': 2, 'old': 0.155, 'new': 0.1144, 'ratio': 1.355, 'clones_old': 1353, 'clones_new': 2384}
{'n': 10000, 'eps0': 3, 'old': 0.3207, 'new': 0.2261, 'ratio': 1.419, 'clones_old': 498, 'clones_new': 948}
{'n': 10000, 'eps0': 4, 'old': 0.6009, 'new': 0.4108, 'ratio': 1.463, 'clones_old': 183, 'clones_new': 360}
{'n': 10000, 'eps0': 5, 'old': 1.1519, 'new': 0.7421, 'ratio': 1.552, 'clones_old': 67, 'clones_new': 134}
```

## Packet: scope_table.py (Table 1 recomputed, with the binary randomized response row)

Command: `python3 -I scope_table.py gain.json`

```text
{'n': 1000, 'eps0': 0.5, 'old': 0.070523, 'new': 0.062687, 'ratio': 1.125, 'rr2_lower': 0.056854, 'asymptotic_ratio': 1.1158, 'matches_packet': True}
{'n': 1000, 'eps0': 1, 'old': 0.182412, 'new': 0.148671, 'ratio': 1.227, 'rr2_lower': 0.126614, 'asymptotic_ratio': 1.2092, 'matches_packet': True}
{'n': 1000, 'eps0': 2, 'old': 0.545498, 'new': 0.397087, 'ratio': 1.3737, 'rr2_lower': 0.323279, 'asymptotic_ratio': 1.3273, 'matches_packet': True}
{'n': 1000, 'eps0': 3, 'old': 1.264633, 'new': 0.823111, 'ratio': 1.5364, 'rr2_lower': 0.694847, 'asymptotic_ratio': 1.3803, 'matches_packet': True}
{'n': 1000, 'eps0': 4, 'old': 3.989964, 'new': 1.852907, 'ratio': 2.1534, 'rr2_lower': 1.691006, 'asymptotic_ratio': 1.4014, 'matches_packet': True}
{'n': 1000, 'eps0': 5, 'old': 4.999971, 'new': 4.999175, 'ratio': 1.0002, 'rr2_lower': 4.999175, 'asymptotic_ratio': 1.4095, 'matches_packet': True}
{'n': 10000, 'eps0': 0.5, 'old': 0.020401, 'new': 0.018117, 'ratio': 1.1261, 'rr2_lower': 0.016181, 'asymptotic_ratio': 1.1158, 'matches_packet': True}
{'n': 10000, 'eps0': 1, 'old': 0.053005, 'new': 0.043206, 'ratio': 1.2268, 'rr2_lower': 0.035659, 'asymptotic_ratio': 1.2092, 'matches_packet': True}
{'n': 10000, 'eps0': 2, 'old': 0.155045, 'new': 0.1144, 'ratio': 1.3553, 'rr2_lower': 0.087016, 'asymptotic_ratio': 1.3273, 'matches_packet': True}
{'n': 10000, 'eps0': 3, 'old': 0.32072, 'new': 0.226079, 'ratio': 1.4186, 'rr2_lower': 0.16923, 'asymptotic_ratio': 1.3803, 'matches_packet': True}
{'n': 10000, 'eps0': 4, 'old': 0.600909, 'new': 0.410812, 'ratio': 1.4627, 'rr2_lower': 0.314643, 'asymptotic_ratio': 1.4014, 'matches_packet': True}
{'n': 10000, 'eps0': 5, 'old': 1.151948, 'new': 0.742132, 'ratio': 1.5522, 'rr2_lower': 0.600778, 'asymptotic_ratio': 1.4095, 'matches_packet': True}
all 12 rows match checks/gain.json to the printed digits: True
```

## Packet: scope_table_selfcheck.py

Command: `python3 -I scope_table_selfcheck.py`

```text
reference pair, multinomial float formula vs exact count pair: 96 points, largest abs difference 6.106226635438361e-16
binary RR lower-bound pair, float vs exact: 48 points, largest abs difference 1.2212453270876722e-15
exit=0
```

## Packet: scope_checks.py

Command: `python3 -I scope_checks.py`

```text
== 1. Hand check (draft Remark 8): e=2, n=2, binary RR, X0=(0,0), X1=(1,0), a=3/2
   law of the number of ones under X0: [Fraction(4, 9), Fraction(4, 9), Fraction(1, 9)]  under X1: [Fraction(2, 9), Fraction(5, 9), Fraction(2, 9)]
   H_a(S0||S1) = 1/9   sequences (brute force): 1/9
   H_a(P0||P1) from the (C,A,Delta) counts = 1/9   from nu_a = 1/9
== 2. Lemma 3 identity, counts versus nu_a, exact
   points: 270  mismatches: 0  (for a outside [1/e,e] only the two count constructions are compared)
== 3. k-ary randomized response remark (draft Remark 11): e=2, k=4, n=2, X0=(1,3), X1=(2,3), a=8/5
   k=3: at a=8/5 true=3/80 claimed=3/80 general=4/45; largest excess over a = 0 at a=0; true<=general for all a: True
        k=3 values of H_a at its kinks: {'1/2': '1/2', '3/5': '33/80', '1': '3/16', '5/3': '1/48', '2': '0'}
   k=4: at a=8/5 true=3/125 claimed=2/125 general=4/45; largest excess over a = 1/125 at a=8/5; true<=general for all a: True
        brute-force over sequences, k=4: 3/125
   k=5: at a=8/5 true=1/60 claimed=1/90 general=4/45; largest excess over a = 1/126 at a=11/7; true<=general for all a: True
== 4. Where the original Theorem 5.2 fails: Theorem 5.3 instance X0=(1,3,..,3), X1=(2,3,..,3)
   k   e     n   largest excess (exact)        at a      a-range with excess>0 (kinks only)   fails in other direction too
   3   3/2  2                              0       3/2                             none   False
   3   3/2  3                              0       3/2                             none   False
   3   3/2  4                              0       3/2                             none   False
   3   3/2  6                              0       3/2                             none   False
   3   3/2  8                              0       3/2                             none   False
   3     2  2                              0         2                             none   False
   3     2  3                              0         2                             none   False
   3     2  4                              0         2                             none   False
   3     2  6                              0         2                             none   False
   3     2  8                              0         2                             none   False
   3     5  2                              0         5                             none   False
   3     5  3                              0         5                             none   False
   3     5  4                              0         5                             none   False
   3     5  6                              0         5                             none   False
   3     5  8                              0         5                             none   False
   4   3/2  2                          2/729     23/18                   [18/23, 23/18]   True
   4   3/2  3                         4/3159     31/26                   [14/19, 19/14]   True
   4   3/2  4                        8/12393     39/34                   [38/53, 53/38]   True
   4   3/2  6                      80/255879     31/26                   [58/83, 83/58]   True
   4   3/2  8                23168/157837977     87/77                 [78/113, 113/78]   True
   4     2  2                          1/125       8/5                       [5/8, 8/5]   True
   4     2  3                          4/875      10/7                       [4/7, 7/4]   True
   4     2  4                         4/1875       4/3                   [11/20, 20/11]   True
   4     2  6                       24/21875      10/7                   [17/32, 32/17]   True
   4     2  8                     112/234375       4/3                   [23/44, 44/23]   True
   4     5  2                           1/32         4                         [1/4, 4]   True
... (59 lines omitted) ...
   9   3/2         26/19             True                        True                               True
   2     2             1             True                        True                               True
   3     2           5/4             True                        True                               True
   4     2           7/5             True                        True                               True
   6     2          11/7             True                        True                               True
   9     2         17/10             True                        True                               True
   2     5             1             True                        True                               True
   3     5          11/7             True                        True                               True
   4     5             2             True                        True                               True
   6     5          13/5             True                        True                               True
   9     5         41/13             True                        True                               True
exit=0
```

## Packet: scope_checks2.py

Command: `python3 -I scope_checks2.py`

```text
== A. Smallest instance found: e=2, k=3, n=2, X0=(1,1), X1=(2,1) (the other user holds the SAME value as user 1 under X0)
   a=9/5: true=1/40 (sequences, brute force: 1/40)  original Thm 5.2 bound=1/80  errata replacement bound=1/40  Theorem 1 bound=2/45
   a=7/4: true=1/32 (sequences, brute force: 1/32)  original Thm 5.2 bound=1/64  errata replacement bound=1/32  Theorem 1 bound=1/18
   a=5/3: true=1/24 (sequences, brute force: 1/24)  original Thm 5.2 bound=1/48  errata replacement bound=1/24  Theorem 1 bound=2/27
   a=3/2: true=1/16 (sequences, brute force: 1/16)  original Thm 5.2 bound=1/16  errata replacement bound=1/16  Theorem 1 bound=1/9
   a=1: true=3/16 (sequences, brute force: 3/16)  original Thm 5.2 bound=3/16  errata replacement bound=3/16  Theorem 1 bound=2/9
   excess over the original Thm 5.2 bound at every kink: [('1/2', '0'), ('3/5', '0'), ('2/3', '-1/48'), ('4/5', '-3/80'), ('1', '0'), ('4/3', '-1/48'), ('5/3', '1/48'), ('2', '0')]
== B. All-equal dataset X0=(1,1,..,1), X1=(2,1,..,1): excess over the original Theorem 5.2 bound, and the top-of-range closed forms
   k   e     n   largest excess        at a     kinks with excess>0     top formula true=(e-a)e^(n-1)p^n  bound=(e-a)p^n  errata replacement >= true at all kinks   Theorem 1 >= true
   3   3/2  2                 2/245     13/10   [13/10, 13/10] (1 of 8)   True  True   True   True
   3   3/2  3                5/1372      11/8   [17/14, 11/8] (2 of 16)   True  True   True   True
   3   3/2  4              38/26411     31/22   [13/10, 31/22] (2 of 24)   True  True   True   True
... (69 lines omitted) ...
   k=3 e=3/2 n=4: 20 dataset/direction pairs; Theorem 1 violated: 0; errata replacement violated: 0; original Thm 5.2 violated on 18: others' values and largest excess [((1, 1, 1), '38/26411'), ((1, 1, 1), '34/31213'), ((1, 1, 2), '20/26411'), ((1, 1, 2), '40/74431'), ((1, 1, 3), '4/2401'), ((1, 1, 
   k=4 e=2 n=2: 8 dataset/direction pairs; Theorem 1 violated: 0; errata replacement violated: 0; original Thm 5.2 violated on 8: others' values and largest excess [((1,), '2/125'), ((1,), '1/100'), ((2,), '1/100'), ((2,), '2/125'), ((3,), '1/125'), ((3,), '1/125'), ((4,), '1/125'), ((4,), '1/125')]
   k=4 e=2 n=3: 20 dataset/direction pairs; Theorem 1 violated: 0; errata replacement violated: 0; original Thm 5.2 violated on 20: others' values and largest excess [((1, 1), '3/500'), ((1, 1), '3/875'), ((1, 2), '1/500'), ((1, 2), '1/500'), ((1, 3), '6/875'), ((1, 3), '3/625'), ((1, 4), '6/875'), 
   k=4 e=5 n=3: 20 dataset/direction pairs; Theorem 1 violated: 0; errata replacement violated: 0; original Thm 5.2 violated on 20: others' values and largest excess [((1, 1), '3/64'), ((1, 1), '15/1088'), ((1, 2), '1/224'), ((1, 2), '1/224'), ((1, 3), '27/640'), ((1, 3), '27/2176'), ((1, 4), '27/64
   k=5 e=2 n=3: 30 dataset/direction pairs; Theorem 1 violated: 0; errata replacement violated: 0; original Thm 5.2 violated on 30: others' values and largest excess [((1, 1), '1/264'), ((1, 1), '1/456'), ((1, 2), '1/792'), ((1, 2), '1/792'), ((1, 3), '1/180'), ((1, 3), '1/252'), ((1, 4), '1/180'), 
exit=0
```

## Packet: scope_errata_class.py

Command: `python3 -I scope_errata_class.py`

```text
e=3/2: 3RR exact DP level 3/2, triples violating the class condition: []
e=3/2: complement randomizer exact DP level 3/2, triples (x', x'', x) violating the class condition: [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
      n=2: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=3: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=4: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=5: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
e=2: 3RR exact DP level 2, triples violating the class condition: []
e=2: complement randomizer exact DP level 2, triples (x', x'', x) violating the class condition: [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
      n=2: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=3: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=4: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=5: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
e=5: 3RR exact DP level 5, triples violating the class condition: []
e=5: complement randomizer exact DP level 5, triples (x', x'', x) violating the class condition: [(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1)]
      n=2: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=3: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=4: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
      n=5: largest H_a(shuffled complement randomizer) - H_a(P0||P1) over all datasets, both directions, all kinks: 0
exit=0
```

## Packet: tail.py (Theorem on small delta; floats)

Command: `WORKERS=4 python3 tail.py   (tail.py, lan.py and uniform.py of v7 side by side)`

```text
SELFTEST {"formula_matches_brute_force": true, "refuses_formula_with_wrong_sign": true, "binary_formula_matches_enumeration": true, "ternary_formula_matches_enumeration": true, "refuses_smaller_rate_constant": true, "jstar_profile_is_far_closer": true, "ternary_fast_matches_slow": true, "refuses_halved_variance": true, "refuses_non_dp_input": true, "all": true}
AB_SUMMARY {"instances": 93, "violations": 0, "max_mgf": 1.021977, "max_n_absR": 1276.8, "max_ratio_b": 0.081}
RATE {"kind": "binary", "e": 1.5, "n": 10000, "t": 2.0, "J_used": 0.1667, "rate": 5.1308, "H_over_g": 1.0083}
RATE {"kind": "binary", "e": 1.5, "n": 10000, "t": 4.0, "J_used": 0.1667, "rate": 2.1628, "H_over_g": 1.049}
RATE {"kind": "binary", "e": 1.5, "n": 10000, "t": 8.0, "J_used": 0.1667, "rate": 1.3219, "H_over_g": 1.3818}
RATE {"kind": "binary", "e": 1.5, "n": 10000, "t": 16.0, "J_used": 0.1667, "rate": 1.0763, "H_over_g": 9.1634}
... (34 lines omitted) ...
RATE {"kind": "ternary", "e": 5.0, "n": 10000, "t": 6.0, "J_used": 4.5714, "rate": 1.3423, "H_over_g": 9.6011}
RATE {"kind": "ternary", "e": 5.0, "n": 100000, "t": 2.0, "J_used": 4.5714, "rate": 4.8614, "H_over_g": 1.0435}
RATE {"kind": "ternary", "e": 5.0, "n": 100000, "t": 4.0, "J_used": 4.5714, "rate": 2.0747, "H_over_g": 1.2817}
RATE {"kind": "ternary", "e": 5.0, "n": 100000, "t": 6.0, "J_used": 4.5714, "rate": 1.4895, "H_over_g": 2.146}
RESULT {"ab_instances": 93, "violations": 0, "rate_rows": 42}
exit=0
```

## Packet: uniform.py (first-order theorem; floats)

Command: `WORKERS=4 python3 uniform.py`

```text
SELFTEST {"good_identical_D_zero": true, "known_values_5_32_and_4_27": true, "refuses_identical_worst_at_finite_n": true, "refuses_smaller_constant": true, "accepts_jstar_on_same_instance": true, "refuses_extra_root_n_in_remainder": true, "extra_root_n_first_refused_at_n": 320, "refuses_non_dp_input": true, "all": true}
FAMILY big {"count": 48, "rI": 0.1627, "rII": 0.041, "rzeta": 0.4255, "rIII": 0.5648, "rharm": 0.9994, "rIV": 0.0157, "n_abs_err": 0.8564}
FAMILY rand3 {"count": 288, "rI": 0.0926, "rII": 0.0837, "rzeta": 0.2491, "rIII": 0.1035, "rharm": 1.0, "rIV": 0.0137, "n_abs_err": 0.0684}
FAMILY rand4 {"count": 288, "rI": 0.0726, "rII": 0.0903, "rzeta": 0.2761, "rIII": 0.1025, "rharm": 1.0, "rIV": 0.0094, "n_abs_err": 0.0903}
FAMILY rand5 {"count": 96, "rI": 0.0603, "rII": 0.0838, "rzeta": 0.2242, "rIII": 0.0716, "rharm": 1.0, "rIV": 0.0089, "n_abs_err": 0.0449}
FAMILY rare {"count": 144, "rI": 0.2991, "rII": 0.016, "rzeta": 0.4507, "rIII": 0.9947, "rharm": 1.0, "rIV": 0.0129, "n_abs_err": 1.4694}
FAMILY rr2 {"count": 192, "rI": 0.5061, "rII": 0.1, "rzeta": 0.4167, "rIII": 1.0, "rharm": 1.0, "rIV": 0.0296, "n_abs_err": 2.0256}
FAMILY rr3 {"count": 294, "rI": 0.3601, "rII": 0.0834, "rzeta": 0.4425, "rIII": 0.9969, "rharm": 1.0, "rIV": 0.0165, "n_abs_err": 1.4364}
FAMILY rr4 {"count": 210, "rI": 0.2435, "rII": 0.0723, "rzeta": 0.4359, "rIII": 0.8814, "rharm": 1.0, "rIV": 0.0124, "n_abs_err": 1.3033}
FAMILY rr5 {"count": 168, "rI": 0.212, "rII": 0.073, "rzeta": 0.4319, "rIII": 0.787, "rharm": 1.0, "rIV": 0.0102, "n_abs_err": 1.1515}
FAMILY set4 {"count": 192, "rI": 0.3009, "rII": 0.0758, "rzeta": 0.4503, "rIII": 1.0, "rharm": 1.0, "rIV": 0.0214, "n_abs_err": 0.9001}
FAMILY set5 {"count": 144, "rI": 0.3734, "rII": 0.0621, "rzeta": 0.4435, "rIII": 0.988, "rharm": 1.0, "rIV": 0.014, "n_abs_err": 1.4137}
FAMILY set6 {"count": 288, "rI": 0.3895, "rII": 0.078, "rzeta": 0.4464, "rIII": 1.0, "rharm": 1.0, "rIV": 0.0214, "n_abs_err": 0.7997}
BY_E 1.2 {"count": 392, "max_rI": 0.5061, "max_rIII": 1.0, "max_rIV": 0.0295, "max_n_abs_err": 0.0161}
BY_E 1.5 {"count": 392, "max_rI": 0.3919, "max_rIII": 1.0, "max_rIV": 0.0296, "max_n_abs_err": 0.0565}
BY_E 2.0 {"count": 392, "max_rI": 0.2722, "max_rIII": 1.0, "max_rIV": 0.0281, "max_n_abs_err": 0.161}
BY_E 3.0 {"count": 392, "max_rI": 0.1926, "max_rIII": 0.995, "max_rIV": 0.0209, "max_n_abs_err": 0.3959}
BY_E 5.0 {"count": 392, "max_rI": 0.1042, "max_rIII": 0.9929, "max_rIV": 0.0138, "max_n_abs_err": 0.9527}
BY_E 8.0 {"count": 392, "max_rI": 0.071, "max_rIII": 0.9913, "max_rIV": 0.0099, "max_n_abs_err": 2.0256}
TOP_SIGMA {"n": 1000, "K": 2, "sig2n": 0.16667, "rI": 0.32284, "rII": 0.01617, "rzeta": 0.33333, "rIII": 1.0, "rharm": 1.0, "rIV": 0.01702, "n_abs_err": 0.03403, "d1": 0.00016, "ok": true, "fam": "rr2", "e": 1.5}
TOP_SIGMA {"n": 1000, "K": 2, "sig2n": 0.5, "rI": 0.24214, "rII": 0.02521, "rzeta": 0.25, "rIII": 1.0, "rharm": 1.0, "rIV": 0.01698, "n_abs_err": 0.10188, "d1": 0.00048, "ok": true, "fam": "rr2", "e": 2.0}
TOP_SIGMA {"n": 1000, "K": 2, "sig2n": 0.03333, "rI": 0.40344, "rII": 0.00835, "rzeta": 0.41667, "rIII": 1.0, "rharm": 1.0, "rIV": 0.01167, "n_abs_err": 0.00654, "d1": 3e-05, "ok": true, "fam": "rr2", "e": 1.2}
TOP_SIGMA {"n": 300, "K": 2, "sig2n": 0.03333, "rI": 0.0, "rII": 0.00872, "rzeta": 0.41667, "rIII": 1.0, "rharm": 1.0, "rIV": 0.00288, "n_abs_err": 0.00161, "d1": 0.0, "ok": true, "fam": "rr2", "e": 1.2}
TOP_SIGMA {"n": 300, "K": 2, "sig2n": 0.03333, "rI": 0.12143, "rII": 0.0056, "rzeta": 0.41667, "rIII": 1.0, "rharm": 1.0, "rIV": 0.00618, "n_abs_err": 0.00346, "d1": 3e-05, "ok": true, "fam": "rr2", "e": 1.2}
RESULT {"instances": 2352, "errors": 0, "violations": 0}
exit=0
```
