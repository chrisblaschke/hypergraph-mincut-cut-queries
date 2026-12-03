"""Test 2: the cut-conditioned two-sided sampler of report 20, Section 6 (last subsection).

Audit 33 did not cover this sampler. Report 53 uses it for the one-endpoint loss of the small
pinned call and for the buffer in the extension.

For every set A with f(A) > 0 and every pair of orders (of A and of its complement):
  * the cycle-graph weight between two positions equals the four-interval CUT formula
    (both gaps), and is >= 0;
  * the masses between the A-part and the rest sum to f(A).
Averaging over all orders, the returned pair (a in A, b outside) has law
  sum_e w_e / (f(A) |e cap A| |e minus A|),
and the outside endpoint has law z_y / f(A), z_y = sum_{e ∋ y, e meets A} w_e / |e minus A|.
"""
import itertools
import sys
from fractions import Fraction as Fr
from core import HG, check, bits, families, popcount


def cycle_weights(H, cyc):
    n = H.n
    pos = {v: i for i, v in enumerate(cyc)}
    W = [[Fr(0)] * n for _ in range(n)]
    for m, w in H.edges:
        mem = sorted(bits(m), key=lambda v: pos[v])
        k = len(mem)
        for i in range(k):
            a, b = mem[i], mem[(i + 1) % k]
            W[pos[a]][pos[b]] += w / 2
            W[pos[b]][pos[a]] += w / 2
    return W


def interval(cyc, i, j):
    """positions i..j inclusive going forward cyclically, as vertex mask"""
    n = len(cyc)
    m = 0
    k = i
    while True:
        m |= 1 << cyc[k]
        if k == j:
            break
        k = (k + 1) % n
    return m


def formula_mass(H, cyc, i, j):
    n = len(cyc)
    f = H.f
    out = []
    # gap forward from i to j, and forward from j to i
    for (p, q) in ((i, j), (j, i)):
        # C = positions strictly between p and q going forward
        if (p + 1) % n == q:
            C = 0
        else:
            C = interval(cyc, (p + 1) % n, (q - 1) % n)
        Am = 1 << cyc[p]
        Bm = 1 << cyc[q]
        out.append((f(Am | C) + f(Bm | C) - f(C) - f(Am | Bm | C)) / 2)
    return out


def run(seed, nmax):
    cnt = {"sets": 0, "orders": 0, "pairs": 0}
    for name, H in families(seed, 3, nmax, per=1):
        H.table()
        n = H.n
        for A in range(1, H.full):
            fA = H.f(A)
            if fA == 0:
                continue
            Av = bits(A)
            Bv = bits(H.full ^ A)
            # the exact law
            law = {}
            z = {}
            for m, w in H.edges:
                a = m & A
                if a and a != m:
                    ka, kb = popcount(a), popcount(m ^ a)
                    for x in bits(a):
                        for y in bits(m ^ a):
                            law[(x, y)] = law.get((x, y), Fr(0)) + w / (fA * ka * kb)
                    for y in bits(m ^ a):
                        z[y] = z.get(y, Fr(0)) + w / kb
            emp = {}
            norders = 0
            for oa in itertools.permutations(Av):
                for ob in itertools.permutations(Bv):
                    cyc = list(oa) + list(ob)
                    Wc = cycle_weights(H, cyc)
                    tot = Fr(0)
                    for i in range(len(Av)):
                        for j in range(len(Av), n):
                            m1, m2 = formula_mass(H, cyc, i, j)
                            check(m1 == m2 == Wc[i][j], "four-interval formula")
                            check(m1 >= 0)
                            tot += m1
                            if m1:
                                key = (cyc[i], cyc[j])
                                emp[key] = emp.get(key, Fr(0)) + m1 / fA
                            cnt["pairs"] += 1
                    check(tot == fA, "rectangle total")
                    norders += 1
            for key in set(law) | set(emp):
                check(emp.get(key, Fr(0)) / norders == law.get(key, Fr(0)), f"law mismatch {name}")
            for y in Bv:
                marg = sum((emp.get((x, y), Fr(0)) for x in Av), Fr(0)) / norders
                check(marg == z.get(y, Fr(0)) / fA, "exterior marginal")
            check(sum(z.values()) == fA)
            cnt["sets"] += 1
            cnt["orders"] += norders
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    print(run(seed, nmax))
