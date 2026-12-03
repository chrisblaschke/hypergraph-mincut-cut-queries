"""Test 1: the directed graph of front and back moves (report 53, large pinned call).

Checks, exactly:
  * every front move lowers all other greedy coordinates, every back move raises them;
  * total arc capacity of one order equals 2 * sum of degrees;
  * f(X) - b(X) <= D(X) <= 2 r_cross(X) (f(X) - b(X)) for every X, where r_cross(X) is the
    largest size of an edge crossing X (so also <= 2 r (f - b));
  * the prefix formulas used by the binary-search arc sampler;
  * the same inequalities for the mean of several orders.
"""
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, greedy, vsum, bits, families, popcount


def arc_graph(H, order):
    n = H.n
    f = H.f
    b = greedy(f, order)
    cap = [[Fr(0)] * n for _ in range(n)]
    stats = {"front": 0, "back": 0}
    for p, u in enumerate(order):
        du = H.deg(u)
        rest = order[:p] + order[p + 1:]
        bf = greedy(f, [u] + rest)
        check(bf[u] - b[u] == du - b[u])
        tot = Fr(0)
        for w in rest:
            loss = b[w] - bf[w]
            check(loss >= 0, "front move raised a coordinate")
            cap[u][w] += loss
            tot += loss
        check(tot == du - b[u], "front total")
        # prefix formula for the front sampler: prefixes of the part before u
        P = 0
        cum = Fr(0)
        prev = Fr(-1)
        for w in order[:p]:
            P |= 1 << w
            cum += b[w] - bf[w]
            formula = du - (f(P | (1 << u)) - f(P))
            check(cum == formula, "front prefix formula")
            check(cum >= prev, "front cumulative not monotone")
            prev = cum
        check(du - (f(P | (1 << u)) - f(P)) == du - b[u])
        stats["front"] += 1
        bb = greedy(f, rest + [u])
        check(b[u] - bb[u] == du + b[u])
        tot = Fr(0)
        for w in rest:
            gain = bb[w] - b[w]
            check(gain >= 0, "back move lowered a coordinate")
            cap[w][u] += gain
            tot += gain
        check(tot == du + b[u], "back total")
        # suffix formula for the back sampler
        Pu = sum(1 << x for x in order[:p])
        marg_before = f(Pu | (1 << u)) - f(Pu)
        check(marg_before == b[u])
        Q = 0
        cum = Fr(0)
        prev = Fr(-1)
        for w in order[p + 1:]:
            Q |= 1 << w
            cum += bb[w] - b[w]
            formula = marg_before - (f(Pu | Q | (1 << u)) - f(Pu | Q))
            check(cum == formula, "back suffix formula")
            check(cum >= prev)
            prev = cum
        stats["back"] += 1
    total = sum(sum(row) for row in cap)
    check(total == 2 * sum(H.deg(u) for u in range(n)), "total capacity")
    return b, cap, stats


def out_cap(cap, X, n):
    t = Fr(0)
    for i in range(n):
        if X >> i & 1:
            row = cap[i]
            for j in range(n):
                if not (X >> j & 1):
                    t += row[j]
    return t


def rcross(H, X):
    r = 0
    for m, w in H.edges:
        a = m & X
        if a and a != m:
            r = max(r, popcount(m))
    return r


def run(seed, nmax):
    rng = random.Random(seed)
    cnt = {"inst": 0, "orders": 0, "X": 0, "mean": 0, "tight_low": 0, "tight_high": 0}
    for name, H in families(seed, 3, nmax, per=2):
        H.table()
        n = H.n
        cnt["inst"] += 1
        bs, caps = [], []
        for _ in range(4):
            order = list(range(n))
            rng.shuffle(order)
            b, cap, _ = arc_graph(H, order)
            bs.append(b)
            caps.append(cap)
            cnt["orders"] += 1
            for X in range(1, H.full):
                fx = H.f(X)
                def_ = fx - vsum(b, X)
                D = out_cap(cap, X, n)
                rc = rcross(H, X)
                check(def_ >= 0)
                check(def_ <= D, f"lower bound fails {name}")
                check(D <= 2 * rc * def_, f"upper bound fails {name}")
                check(D <= 2 * H.rank * def_)
                if D == def_ and def_ > 0:
                    cnt["tight_low"] += 1
                if rc and D == 2 * rc * def_ and def_ > 0:
                    cnt["tight_high"] += 1
                if def_ > 0:
                    ratio = D / (rc * def_)
                    if ratio > cnt.get("max_ratio_over_rcross", 0):
                        cnt["max_ratio_over_rcross"] = ratio
                cnt["X"] += 1
        # mean graph
        T = len(bs)
        for X in range(1, H.full):
            fx = H.f(X)
            bm = sum((vsum(b, X) for b in bs), Fr(0)) / T
            Dm = sum((out_cap(c, X, n) for c in caps), Fr(0)) / T
            check(fx - bm <= Dm <= 2 * H.rank * (fx - bm))
            cnt["mean"] += 1
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    print(run(seed, nmax))
