"""T1: the 'flow from two orders' lemma of report 53 (exact).

For random weighted hypergraphs, random P (disjoint from v,t), random orders:
- g(X)=min_{Z subset P} f(X u Z) is symmetric on V\\P with g(empty)=0;
- D_0=mu, D_m=-mu, D nonincreasing;
- for EVERY X in V\\P containing v:  mu - mu*Pr(draw in X\\{v}) <= g(X).
  (report's claim with X=S\\P gives Pr(S\\P\\v) >= 1 - lambda/mu.)
Also checks the small-shore consequence: if mu>(1+eps)lambda then
Pr(new vertex of S) >= eps/(1+eps).
"""
import random
from fractions import Fraction as F
from itertools import combinations
from hg import cut, rand_hypergraph, check, all_shores


def run(seed, n):
    rng = random.Random(seed)
    H = rand_hypergraph(rng, n, zero_min=(seed % 3 == 0))
    V = list(range(n))
    v, t = rng.sample(V, 2)
    rest = [u for u in V if u not in (v, t)]
    P = frozenset(u for u in rest if rng.random() < 0.4)
    free = [u for u in V if u not in P]
    Plist = sorted(P)
    cache = {}

    def g(X):
        X = frozenset(X)
        if X not in cache:
            best = None
            for r in range(len(Plist) + 1):
                for Z in combinations(Plist, r):
                    val = cut(H, X | set(Z))
                    best = val if best is None or val < best else best
            cache[X] = best
        return cache[X]

    check(g(frozenset()) == 0, "g(empty)")
    check(g(frozenset(free)) == 0, "g(all free)")
    mu = g({v})
    others = [u for u in free if u != v]
    rng.shuffle(others)
    D = []
    for i in range(len(others) + 1):
        pre = frozenset(others[:i])
        D.append(g(pre | {v}) - g(pre))
    check(D[0] == mu and D[-1] == -mu, "endpoints")
    for i in range(1, len(D)):
        check(D[i] <= D[i - 1], "monotone")
    if mu == 0:
        return 0
    prob = {others[i - 1]: (D[i - 1] - D[i]) / (2 * mu) for i in range(1, len(D))}
    check(sum(prob.values()) == 1, "probabilities sum")
    count = 0
    rest_free = [u for u in free if u != v]
    for r in range(len(rest_free) + 1):
        for Y in combinations(rest_free, r):
            X = frozenset(Y) | {v}
            pr = sum((prob[u] for u in Y), F(0))
            check(mu - mu * pr <= g(X), f"flow bound seed={seed}")
            count += 1
    # small-shore consequence on the true optimum containing v, not t
    lam = None
    for S in all_shores(n):
        if v in S and t not in S:
            val = cut(H, S)
            if lam is None or val < lam:
                lam, Sbest = val, S
    if mu > 0:
        pnew = sum((prob[u] for u in Sbest if u in prob), F(0))
        check(pnew >= 1 - lam / mu, "S draw prob")
    return count


total = 0
for seed in range(300):
    total += run(seed, 5 + seed % 4)
print(f"T1 flow-from-two-orders: 300 instances, {total} shore inequalities, all exact: PASS")
