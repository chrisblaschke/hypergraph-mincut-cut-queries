"""Test 4: the internal-degree bound, side-count monotonicity, the buffer quantities, and the
missed mass behind retention in the independent component graph (report 53, small pinned call).

  (a) for every Z: sum_{y in Z} d_y <= 2(|Z|-1) K0(Z) + q(Z), with K0(Z) the largest over pairs
      in Z of the least q-cut separating them;
  (b) side-count monotonicity: for a partition respecting a cut C, the clique cost of C in the
      quotient (clique recomputed there) is at most q(C);
  (c) c(A,Y) <= I(A,Y) <= 2c(A,Y); sum_y c(A,{y}) <= (r-1) f(A); I-sums over a partition of
      the exterior are <= 2(r-1) f(A);
  (d) for every S, every A and every B containing A, the clique mass of pairs separated by S
      with both ends outside B is at most
          sum_{e disjoint A, crossing S} w_e a b/(k-1)   [<= (r/2) missed(A,S)]
        + sum_{y in S minus B} c(A,{y}),
      and also with S replaced by its complement (the charge goes to the S-end).
  (e) if no clique pair of positive weight joins S to its complement outside B (a K that
      draws no such pair), every component of K - B lies on one side of S: checked on random
      supports K drawn from the clique pairs.
"""
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, bits, families, popcount, graph_cut


def clique_pairs(H):
    Q = H.clique()
    return Q


def min_sep_q(Q, n, full, u, v):
    best = None
    for C in range(1, full):
        if (C >> u & 1) != (C >> v & 1):
            val = graph_cut(Q, C, n)
            if best is None or val < best:
                best = val
    return best


def c_AY(H, A, Y):
    return sum((w for m, w in H.edges if m & A and m & Y), Fr(0))


def components(n, edges_pairs, allowed):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for i, j in edges_pairs:
        if allowed >> i & 1 and allowed >> j & 1:
            parent[find(i)] = find(j)
    comps = {}
    for x in bits(allowed):
        comps.setdefault(find(x), 0)
        comps[find(x)] |= 1 << x
    return list(comps.values())


def run(seed, nmax):
    rng = random.Random(seed)
    cnt = {"inst": 0, "Z": 0, "mono": 0, "AY": 0, "SAB": 0, "Ksupp": 0, "tight_d": 0}
    for name, H in families(seed, 3, nmax, per=1):
        H.table()
        n, full = H.n, H.full
        Q = clique_pairs(H)
        r = max(H.rank, 2)
        # (a)
        ms = {}
        for u in range(n):
            for v in range(u + 1, n):
                ms[(u, v)] = min_sep_q(Q, n, full, u, v)
        for Z in range(1, full + 1):
            zb = bits(Z)
            if len(zb) == 1:
                K0 = Fr(0)
            else:
                K0 = max(ms[(u, v)] for i, u in enumerate(zb) for v in zb[i + 1:])
            lhs = sum((H.deg(y) for y in zb), Fr(0))
            qZ = graph_cut(Q, Z, n) if Z != full else Fr(0)
            check(lhs <= 2 * (len(zb) - 1) * K0 + qZ, f"internal degree bound {name}")
            cnt["Z"] += 1
        # (b)
        for _ in range(20):
            C = rng.randrange(1, full)
            # random partition respecting C
            blocks = []
            for side in (C, full ^ C):
                vs = bits(side)
                rng.shuffle(vs)
                cur = []
                for x in vs:
                    cur.append(x)
                    if rng.random() < 0.5:
                        blocks.append(sum(1 << y for y in cur))
                        cur = []
                if cur:
                    blocks.append(sum(1 << y for y in cur))
            Hq = H.quotient(blocks)
            Cq = sum(1 << i for i, B in enumerate(blocks) if B & C)
            Qq = Hq.clique()
            check(graph_cut(Qq, Cq, Hq.n) <= graph_cut(Q, C, n), "side-count monotonicity")
            check(Hq.f(Cq) == H.f(C))
            cnt["mono"] += 1
        # (c), (d), (e)
        for _ in range(6):
            A = rng.randrange(1, full)
            ext = full ^ A
            fA = H.f(A)
            sc = Fr(0)
            for y in bits(ext):
                c1 = c_AY(H, A, 1 << y)
                I1 = fA + H.deg(y) - H.f(A | (1 << y))
                check(c1 <= I1 <= 2 * c1)
                sc += c1
            check(sc <= (r - 1) * fA)
            # random partition of the exterior into bins
            vs = bits(ext)
            rng.shuffle(vs)
            tot = Fr(0)
            while vs:
                k = rng.randint(1, len(vs))
                Y = sum(1 << y for y in vs[:k])
                vs = vs[k:]
                cY = c_AY(H, A, Y)
                IY = fA + H.f(Y) - H.f(A | Y)
                check(cY <= IY <= 2 * cY)
                tot += IY
            check(tot <= 2 * (r - 1) * fA)
            cnt["AY"] += 1
            for S in range(1, full):
                miss_term = Fr(0)
                missed = Fr(0)
                for m, w in H.edges:
                    if m & A == 0 and m & S and m & S != m:
                        a = popcount(m & S)
                        k = popcount(m)
                        miss_term += w * a * (k - a) / (k - 1)
                        missed += w
                check(miss_term <= Fr(r, 2) * missed)
                for _ in range(3):
                    B = A | (rng.randrange(0, full + 1) & ext)
                    out = full ^ B
                    sep = Fr(0)
                    for i in bits(out & S):
                        for j in bits(out & ~S & full):
                            sep += Q[i][j]
                    chargeS = sum((c_AY(H, A, 1 << y) for y in bits(S & out)), Fr(0))
                    chargeT = sum((c_AY(H, A, 1 << y) for y in bits(out & ~S & full)), Fr(0))
                    check(sep <= miss_term + chargeS, f"retention mass bound {name}")
                    check(sep <= miss_term + chargeT, "retention mass bound (complement side)")
                    if sep == miss_term + chargeS and sep > 0:
                        cnt["tight_d"] += 1
                    cnt["SAB"] += 1
                    # (e) random K support of positive clique pairs, avoid separated pairs outside B
                    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if Q[i][j] > 0]
                    Kp = [p for p in pairs if rng.random() < 0.6]
                    bad = [p for p in Kp if (p[0] in bits(out) and p[1] in bits(out)
                                             and (S >> p[0] & 1) != (S >> p[1] & 1))]
                    if not bad:
                        for comp in components(n, Kp, out):
                            check(comp & S == 0 or comp & S == comp, "component crosses S")
                        cnt["Ksupp"] += 1
        cnt["inst"] += 1
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    print(run(seed, nmax))
