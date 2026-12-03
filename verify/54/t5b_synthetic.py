"""Test 5b: the two-generator lemma and box search on synthetic posets with long mutually
incomparable chains (l* up to 4), realized as the family of all ideals of a random poset.
Vertex 0 = v (fixed in), vertex 1 = t (fixed out), vertex 2+i = element i.
The objective is the cut function of a random hypergraph on these vertices (edge sizes up to n),
optionally plus a random modular term.
"""
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, bits, popcount, inst_random
from poset import Poset, lemma_check, BoxSearch, penalty_check


def random_poset(rng, m):
    """returns below[b] masks (reflexive, transitive)."""
    kind = rng.choice(["chains", "chains+cross", "dag"])
    below = [1 << b for b in range(m)]
    if kind in ("chains", "chains+cross"):
        k = rng.randint(2, 4)
        labels = [i % k for i in range(m)]
        rng.shuffle(labels)
        last = {}
        for b in range(m):
            c = labels[b]
            if c in last:
                below[b] |= 1 << last[c]
            last[c] = b
        if kind == "chains+cross":
            for _ in range(rng.randint(1, 3)):
                a, b = sorted(rng.sample(range(m), 2))
                below[b] |= 1 << a
    else:
        p = rng.choice([0.15, 0.3, 0.5])
        for b in range(m):
            for a in range(b):
                if rng.random() < p:
                    below[b] |= 1 << a
    # transitive closure (indices topological)
    for b in range(m):
        acc = below[b]
        for a in bits(below[b]):
            if a != b:
                acc |= below[a]
        below[b] = acc
    return below


def ideals_of(below, m):
    out = []
    for I in range(1 << m):
        if all(not (below[b] & ~I) for b in bits(I)):
            out.append(I)
    return out


def run(seed, iters, mmax):
    rng = random.Random(seed)
    cnt = {"posets": 0, "ideals": 0, "evals": 0, "max_w": 0, "max_l": 0, "lemma_worst_best": 0,
           "lemma_worst_proc": 0, "bound_ratio_max": Fr(0), "pen": 0}
    hist_l = {}
    for it in range(iters):
        m = rng.randint(3, mmax)
        below = random_poset(rng, m)
        n = m + 2
        fam = []
        for I in ideals_of(below, m):
            X = 1 | sum(1 << (2 + a) for a in bits(I))
            fam.append(X)
        P = Poset(n, fam)
        check(P.m == m)
        w = P.width()
        chains = P.chain_partition()
        check(len(chains) == w)
        l = P.lstar()
        hist_l[l] = hist_l.get(l, 0) + 1
        wb, wp = lemma_check(P, w, l)
        cnt["lemma_worst_best"] = max(cnt["lemma_worst_best"], wb)
        cnt["lemma_worst_proc"] = max(cnt["lemma_worst_proc"], wp)
        if wp:
            cnt["bound_ratio_max"] = max(cnt["bound_ratio_max"], Fr(wp, w * w * l))
        H = inst_random(rng, n, rng.randint(2, 2 * n), spread=rng.random() < 0.3)
        H.table()
        mod = [Fr(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(m)]
        ideals = P.ideals()
        Fcut = lambda I: H.f(P.lift(I))
        Fmod = lambda I: H.f(P.lift(I)) + sum((mod[a] for a in bits(I)), Fr(0))
        for F in (Fcut, Fmod):
            truth = min(F(I) for I in ideals)
            for K in sorted(set([w * w * l, wb])):
                bs = BoxSearch(P, chains, K, F)
                got, ss = bs.run(check_monge=(m <= 7))
                check(got == truth, "box search wrong")
                cnt["evals"] += bs.evals
        bs = BoxSearch(P, chains, w * w * l, Fcut)
        for _ in range(2):
            A = bs.arrays(rng.randrange(len(chains)))
            B = bs.arrays(rng.randrange(len(chains)))
            D, U = bs.DU(A, B, rng.randrange(len(A)), rng.randrange(len(B)))
            penalty_check(P, Fcut, lambda a: H.f(P.cls[a]), D, U)
            cnt["pen"] += 1
        cnt["posets"] += 1
        cnt["ideals"] += len(ideals)
        cnt["max_w"] = max(cnt["max_w"], w)
        cnt["max_l"] = max(cnt["max_l"], l)
    cnt["hist_lstar"] = dict(sorted(hist_l.items()))
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 50
    mmax = int(sys.argv[3]) if len(sys.argv) > 3 else 9
    print(run(seed, iters, mmax))
