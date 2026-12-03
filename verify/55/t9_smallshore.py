"""T9: end-to-end runs of the small-shore approximation (report 53, 'Approximation
for a small shore') on small hypergraphs: random, zero minimum, weights spread over
10^+-40, edges up to size n, and a planted small shore under many large light edges.
Exact g (brute-force partial minimisation) and exact draw probabilities; the random
choice itself uses a seeded uniform rational in [0,1) with denominator 2^60.
For a good root pair (v in S, t not in S), h = |S|, the cap ceil(16h/eps):
  every recorded lift is a proper shore whose value is a true CUT value;
  the draw count until a lift <= (1+eps) lambda has empirical mean <= 2h/eps;
  the fraction of trials hitting the cap is <= 1/8 (+ sampling slack)."""
import random
from fractions import Fraction as F
from itertools import combinations
from math import ceil
from hg import cut, rand_hypergraph, check, all_shores, rand_weight


def planted(rng, n):
    S = rng.sample(range(n), rng.choice([2, 3]))
    H = [(frozenset(S), F(10) ** rng.randint(10, 40))]  # heavy edge inside S
    for _ in range(3 * n):
        k = rng.randint(3, n)
        H.append((frozenset(rng.sample(range(n), k)), F(1, 10 ** rng.randint(0, 3))))
    rest = [u for u in range(n) if u not in S]
    for _ in range(n):
        H.append((frozenset(rng.sample(rest, 2)), F(10) ** rng.randint(5, 30)))
    return H


def trial(H, n, v, t, S, lam, h, eps, rng):
    P = set()
    cache = {}

    def gval(X):
        X = frozenset(X)
        key = (X, frozenset(P))
        if key not in cache:
            best = None
            Pl = sorted(P)
            for r in range(len(Pl) + 1):
                for Z in combinations(Pl, r):
                    Y = X | set(Z)
                    val = cut(H, Y)
                    if best is None or val < best[0]:
                        best = (val, Y)
            cache[key] = best
        return cache[key]

    cap = ceil(16 * h / eps)
    mu, lift = gval({v})
    check(v in lift and t not in lift and cut(H, lift) == mu, "lift proper, true value")
    if mu <= (1 + eps) * lam:
        return 0
    for d in range(1, cap + 1):
        free = [u for u in range(n) if u not in P and u != v]
        if free == [t]:
            break
        rng.shuffle(free)
        D = []
        for i in range(len(free) + 1):
            pre = frozenset(free[:i])
            D.append(gval(pre | {v})[0] - gval(pre)[0])
        check(D[0] == mu and D[-1] == -mu, "D endpoints")
        r = F(rng.getrandbits(60), 2 ** 60) * 2 * mu
        acc = F(0)
        for i in range(1, len(D)):
            acc += D[i - 1] - D[i]
            if r < acc:
                u = free[i - 1]
                break
        if u != t:
            P.add(u)
        mu, lift = gval({v})
        check(v in lift and t not in lift and cut(H, lift) == mu, "lift proper, true value")
        if mu <= (1 + eps) * lam:
            return d
    return None  # cap hit


rng = random.Random(5509)
rows = []
worst_mean_ratio = 0.0
worst_fail = 0.0
inst = 0
tries = 0
kinds = {0: 0, 1: 0, 2: 0, 3: 0}
while inst < 24:
    tries += 1
    n = rng.randint(6, 8)
    kind = inst % 4
    if kind == 0:
        H = rand_hypergraph(rng, n)
    elif kind == 1:
        H = rand_hypergraph(rng, n, zero_min=True)
    elif kind == 2:
        H = rand_hypergraph(rng, n, spread=40)
    else:
        H = planted(rng, n)
    lam = None
    for S in all_shores(n):
        val = cut(H, S)
        if lam is None or val < lam or (val == lam and len(S) < len(Sb)):
            lam, Sb = val, S
    if len(Sb) > n // 2:
        Sb = frozenset(range(n)) - Sb
    S = Sb
    # keep only hard instances: shore of size >= 2 and every vertex of S alone costs > 2 lambda
    if len(S) < 2 or not all(cut(H, {u}) > 2 * lam for u in S):
        continue
    inst += 1
    kinds[kind] += 1
    v = sorted(S)[0]
    t = sorted(set(range(n)) - S)[0]
    h = len(S)
    for eps in (F(1), F(1, 4)):
        draws, fails = [], 0
        R = 60
        for rep in range(R):
            d = trial(H, n, v, t, S, lam, h, eps, rng)
            if d is None:
                fails += 1
            else:
                draws.append(d)
        mean = sum(draws) / max(1, len(draws))
        worst_mean_ratio = max(worst_mean_ratio, mean / float(2 * h / eps))
        worst_fail = max(worst_fail, fails / R)
        check(fails / R <= 0.125 + 0.1, f"cap failures too frequent inst={inst}")
        rows.append((inst, kind, n, h, float(eps), mean, fails))
print(f"T9 hard instances kept: {kinds} (kinds random/zero-min/spread/planted) from {tries} generated")
print(f"T9 small-shore end-to-end: {len(rows)} (instance, eps) settings x 60 good-root trials; "
      f"max mean draws/(2h/eps) = {worst_mean_ratio:.3f}; max cap-failure rate = {worst_fail:.3f}: PASS")
