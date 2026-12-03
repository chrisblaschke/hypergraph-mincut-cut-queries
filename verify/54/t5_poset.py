"""Test 5: the two-generator lemma and the box search on membership posets.

Families: near-minimum v,t-shores of real hypergraphs in several bands (including exact minima
only), random subfamilies of those, and random families of v,t-shores (generic posets).
For each poset: width w, a minimum chain partition, l* = least l with no three mutually
incomparable l-chains. Checks:
  * the deletion procedure of the lemma on every ideal, |I minus D| <= (g-2) w (l*-1) <= w^2 l*;
  * the full box search (quadtree on constant-winner squares, Monge row minima) returns exactly
    the minimum over all ideals, with K = w^2 l* and with the smallest valid K;
  * Monge on every constant-winner square; row search equals brute force on every square;
  * the explicit penalty reduction on sampled boxes (cut costs);
  * when the family contains a global minimum shore, the search value equals lambda.
"""
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, bits, families, popcount
from poset import Poset, lemma_check, BoxSearch, penalty_check


def fams_for(H, rng):
    full = H.full
    lam = H.lam()
    mins = H.minima()
    out = []
    S = rng.choice(mins)
    v = rng.choice(bits(S))
    t = rng.choice(bits(full ^ S))
    vt = [X for X in range(1, full) if X >> v & 1 and not X >> t & 1]
    for delta in (Fr(0), Fr(1, 10), Fr(1, 2), Fr(1), Fr(3)):
        band = [X for X in vt if H.f(X) <= (1 + delta) * lam]
        out.append((f"band{delta}", band, True))
        if len(band) > 2:
            sub = [X for X in band if X == S or rng.random() < 0.5]
            out.append((f"sub{delta}", sub, True))
    rnd = rng.sample(vt, min(len(vt), rng.randint(1, 8)))
    out.append(("random", rnd, S in rnd))
    return out, v, t, lam


def run(seed, nmin, nmax, maxm=10):
    rng = random.Random(seed)
    cnt = {"posets": 0, "ideals": 0, "evals": 0, "sidesum": 0, "pen": 0, "lam_hits": 0,
           "max_w": 0, "max_l": 0, "max_m": 0, "lemma_worst_best": 0, "skipped": 0,
           "nontrivial_gen3": 0}
    for name, H in families(seed, nmin, nmax, per=2):
        H.table()
        if H.lam() == 0 and rng.random() < 0.5:
            pass
        fams, v, t, lam = fams_for(H, rng)
        for fname, fam, has_min in fams:
            if not fam:
                continue
            P = Poset(H.n, fam)
            if P.m > maxm:
                cnt["skipped"] += 1
                continue
            w = P.width()
            chains = P.chain_partition()
            check(len(chains) == max(w, 0) or P.m == 0, "Dilworth")
            if P.m == 0:
                # single possible set
                continue
            l = P.lstar()
            wb, wp = lemma_check(P, w, l)
            ideals = P.ideals()
            for I in ideals:
                if len(P.generators(I)) >= 3:
                    cnt["nontrivial_gen3"] += 1
            cnt["lemma_worst_best"] = max(cnt["lemma_worst_best"], wb)
            mod = [Fr(rng.randint(-3, 3), rng.randint(1, 4)) for _ in range(P.m)]
            Fcut = lambda I: H.f(P.lift(I))
            Fmod = lambda I: H.f(P.lift(I)) + sum((mod[a] for a in bits(I)), Fr(0))
            for F in (Fcut, Fmod):
                truth = min(F(I) for I in ideals)
                for K in sorted(set([w * w * l, wb])):
                    bs = BoxSearch(P, chains, K, F)
                    got, ss = bs.run(check_monge=(P.m <= 8))
                    check(got == truth, f"box search wrong {name} {fname}")
                    cnt["evals"] += bs.evals
                    cnt["sidesum"] += ss
            if has_min:
                check(min(Fcut(I) for I in ideals) == lam)
                cnt["lam_hits"] += 1
            # penalty reduction on a few boxes
            bs = BoxSearch(P, chains, w * w * l, Fcut)
            for _ in range(3):
                g1 = rng.randrange(len(chains))
                g2 = rng.randrange(len(chains))
                A = bs.arrays(g1)
                B = bs.arrays(g2)
                x = rng.randrange(len(A))
                y = rng.randrange(len(B))
                D, U = bs.DU(A, B, x, y)
                penalty_check(P, Fcut, lambda a: H.f(P.cls[a]), D, U)
                cnt["pen"] += 1
            cnt["posets"] += 1
            cnt["ideals"] += len(ideals)
            cnt["max_w"] = max(cnt["max_w"], w)
            cnt["max_l"] = max(cnt["max_l"], l)
            cnt["max_m"] = max(cnt["max_m"], P.m)
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    print(run(seed, nmin, nmax))
