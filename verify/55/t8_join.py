"""T8: (a) determination lemma for joins of partitions (report 53, 9/5 section), exact
brute force: two shores with the same internal pattern on each Q_1..Q_i have equal
indicator differences on every pair inside one part of the join P_i, so every zero-sum
vector supported in one P_i part has the same value on both.
(b) scale arithmetic: R_i = ceil(n^((1-2^-i)/5)), m = ceil(log2 log2 2n):
R_i^2/R_(i-1) <= 4 n^(1/5) and R_m >= n^(1/5)/2^(1/5)*(1-tiny); integer-exact where possible."""
import random
from itertools import product
from math import ceil, log2
from hg import check

rng = random.Random(5508)


def join(parts_list, n):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for Q in parts_list:
        for blk in Q:
            for u in blk[1:]:
                par[find(u)] = find(blk[0])
    groups = {}
    for u in range(n):
        groups.setdefault(find(u), []).append(u)
    return list(groups.values())


def pattern(Q, S):
    rec = []
    for bi, blk in enumerate(Q):
        ins = tuple(u in S for u in blk)
        if any(ins) and not all(ins):
            rec.append((bi, ins))
    return tuple(rec)


def rand_partition(n):
    lab = [rng.randrange(max(1, n // 2)) for _ in range(n)]
    d = {}
    for u, l in enumerate(lab):
        d.setdefault(l, []).append(u)
    return list(d.values())


checks = 0
for trial in range(400):
    n = rng.randint(3, 9)
    k = rng.randint(1, 3)
    Qs = [rand_partition(n) for _ in range(k)]
    Pk = join(Qs, n)
    shores = [frozenset(u for u in range(n) if m >> u & 1) for m in range(1 << n)]
    groups = {}
    for S in shores:
        groups.setdefault(tuple(pattern(Q, S) for Q in Qs), []).append(S)
    for G in groups.values():
        S0 = G[0]
        for S in G[1:]:
            for blk in Pk:
                for a in blk:
                    for b in blk:
                        check((a in S) - (b in S) == (a in S0) - (b in S0), "determination")
                        checks += 1
print(f"T8a join determination: 400 random partition families, {checks} pair checks: PASS")

for n in [10**3, 10**6, 10**9, 10**12, 10**18]:
    m = ceil(log2(log2(2 * n)))
    R = [1] + [ceil(n ** ((1 - 2 ** -i) / 5)) for i in range(1, m + 1)]
    worst = max(R[i] ** 2 / R[i - 1] for i in range(1, m + 1)) / n ** 0.2
    check(worst <= 4.0, "R_i^2/R_(i-1)")
    check(R[m] >= n ** 0.2 / 2 ** 0.2 * 0.999, "R_m")
    print(f"  n=1e{len(str(n))-1}: m={m}, max R_i^2/(R_(i-1) n^(1/5))={worst:.3f}, R_m/n^(1/5)={R[m]/n**0.2:.3f}")
print("T8b scale arithmetic: PASS (floating point)")
