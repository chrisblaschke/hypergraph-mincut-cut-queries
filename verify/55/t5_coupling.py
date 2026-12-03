"""T5: coupling of original and free representatives (report 53, 'Dependence on
the approximation error'). Exact enumeration with rational anchor probability.
(a) bin lemma: Pr(old rep != new rep | new rep = z, some free) = (t-t^m)/(1-t^m) <= t, every z.
(b) one edge e of size j, k colours uniform, uniform orders inside colours,
    anchors A/B w.p. p each (t=2p removed):
    Pr(b_old != b_new) <= 4t separately for first and for last representatives;
    E[mean . 1_S] <= 1 + 8t for every S splitting e (and = 0 if unsplit);
    E[mean . x] >= range*(1-6t) - range*Pr(misses an anchor and an extremum shares its colour).
"""
from fractions import Fraction as F
from itertools import permutations, product
from hg import check


def bin_lemma(m, t):
    verts = list(range(m))
    for z in verts:
        num = den = F(0)
        for perm in permutations(verts):
            pperm = F(1, len(list(permutations(verts))))
            for rem in product((0, 1), repeat=m):
                pr = pperm
                for r in rem:
                    pr *= t if r else 1 - t
                free = [u for u in perm if not rem[u]]
                if not free or free[0] != z:
                    continue
                den += pr
                if perm[0] != z:
                    num += pr
        cond = num / den
        check(cond == (t - t ** m) / (1 - t ** m), f"bin formula m={m}")
        check(cond <= t, "bin bound")


for m in range(1, 6):
    for t in (F(1, 5), F(1, 3), F(1, 50)):
        bin_lemma(m, t)
print("T5a bin lemma: exact formula and conditional bound for m<=5, three values of t: PASS")


def key(x):
    return lambda u: (-x[u], u)


def gr(E, x):
    E = list(E)
    if len(E) < 2:
        return {}
    s = sorted(E, key=key(x))
    return {s[0]: 1, s[-1]: -1}


def add(a, b, c):
    for kk, v in b.items():
        a[kk] = a.get(kk, 0) + c * v


def edge_check(xs, k, p):
    j = len(xs)
    x = {u: F(xs[u]) for u in range(j)}
    e = list(range(j))
    rng_ = max(x.values()) - min(x.values())
    t = 2 * p
    shores = [frozenset(u for u in e if mask >> u & 1) for mask in range(1, (1 << j) - 1)]
    perms = list(permutations(e))
    pc = F(1, k ** j * len(perms))
    Pdiff = {"first": F(0), "last": F(0)}
    Emean = {}
    Ecoll = F(0)
    hi = min(e, key=key(x))   # extremes (top / bottom in decreasing-x order)
    lo = max(e, key=key(x))
    for col in product(range(k), repeat=j):
        for perm in perms:
            pos = {u: i for i, u in enumerate(perm)}
            for an in product("ABU", repeat=j):
                pr = pc
                for a in an:
                    pr *= p if a != "U" else 1 - 2 * p
                ha, hb = "A" in an, "B" in an
                U = [u for u in e if an[u] == "U"]
                mean = {}
                for which in ("first", "last"):
                    old, new = [], []
                    for c in range(k):
                        mem = sorted([u for u in e if col[u] == c], key=lambda u: pos[u])
                        fr = [u for u in mem if an[u] == "U"]
                        if mem:
                            old.append(mem[0] if which == "first" else mem[-1])
                        if fr:
                            new.append(fr[0] if which == "first" else fr[-1])
                    bo, bn = gr(old, x), gr(new, x)
                    if bo != bn:
                        Pdiff[which] += pr
                    add(mean, bo, F(1, 2))
                    if ha and hb:
                        add(mean, bn, F(-1, 2))
                if ha and hb:
                    add(mean, gr(U, x), 1)
                else:
                    if any(col[u] == col[hi] for u in e if u != hi) or any(col[u] == col[lo] for u in e if u != lo):
                        Ecoll += pr
                for S in shores:
                    Emean[S] = Emean.get(S, F(0)) + pr * sum((v for u, v in mean.items() if u in S), 0)
                Emean["x"] = Emean.get("x", F(0)) + pr * sum((v * x[u] for u, v in mean.items()), 0)
    for w in ("first", "last"):
        check(Pdiff[w] <= 4 * t, f"Pr(b_old!=b_new) {w}: {Pdiff[w]} vs {4*t}")
    worst = F(0)
    for S in shores:
        split = 0 < len(S) < j
        check(Emean[S] <= 1 + 8 * t, "upper")
        worst = max(worst, Emean[S])
    check(Emean["x"] >= rng_ * (1 - 6 * t) - rng_ * Ecoll, "lower")
    return worst, Pdiff, Emean["x"], rng_


count = 0
maxratio = F(0)
cases = [(0, 1), (2, 0, 1), (3, 1, 1), (5, 0, 2, 4), (1, 1, 0, 0), (4, 2, 2, 0), (3, 0, 0, 0)]
for xs in cases:
    for k in (1, 2, 3):
        for p in (F(1, 10), F(1, 40)):
            worst, Pd, ex, rg = edge_check(xs, k, p)
            maxratio = max(maxratio, (worst - 1) / (2 * p))
            count += 1
print(f"T5b coupling: {count} (edge, colours, p) cases enumerated exactly; all bounds hold; "
      f"max observed (E[mean.1_S]-1)/(2p) = {float(maxratio):.3f} (bound 8): PASS")
