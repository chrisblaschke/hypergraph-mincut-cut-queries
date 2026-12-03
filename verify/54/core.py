"""Exact core for audit 54 (report 53, exact polynomial-rank theorem).

Hypergraphs are lists of (mask, weight) with Fraction weights.
Every check goes through check(), which raises even under python -O.
"""
from fractions import Fraction as Fr
import random
import itertools


class CheckError(Exception):
    pass


def check(cond, msg="check failed"):
    if not cond:
        raise CheckError(msg)


def popcount(x):
    return bin(x).count("1")


def bits(mask):
    out = []
    i = 0
    while mask:
        if mask & 1:
            out.append(i)
        mask >>= 1
        i += 1
    return out


class HG:
    """Hypergraph on n vertices with exact rational weights."""

    def __init__(self, n, edges):
        self.n = n
        self.full = (1 << n) - 1
        merged = {}
        for m, w in edges:
            w = Fr(w)
            check(w >= 0, "negative weight")
            if popcount(m) <= 1 or w == 0:
                continue
            merged[m] = merged.get(m, Fr(0)) + w
        self.edges = sorted(merged.items())
        self.rank = max([popcount(m) for m, _ in self.edges], default=0)
        self._tab = None

    def f(self, S):
        if self._tab is not None:
            return self._tab[S]
        tot = Fr(0)
        for m, w in self.edges:
            a = m & S
            if a and a != m:
                tot += w
        return tot

    def table(self):
        if self._tab is None:
            n = self.n
            tab = [Fr(0)] * (1 << n)
            for m, w in self.edges:
                for S in range(1 << n):
                    a = m & S
                    if a and a != m:
                        tab[S] += w
            self._tab = tab
        return self._tab

    def lam(self):
        tab = self.table()
        return min(tab[S] for S in range(1, self.full))

    def minima(self):
        tab = self.table()
        lam = self.lam()
        return [S for S in range(1, self.full) if tab[S] == lam]

    def deg(self, u):
        return self.f(1 << u)

    # normalized clique graph
    def clique(self):
        n = self.n
        Q = [[Fr(0)] * n for _ in range(n)]
        for m, w in self.edges:
            b = bits(m)
            k = len(b)
            pw = w / (k - 1)
            for i in b:
                for j in b:
                    if i != j:
                        Q[i][j] += pw
        return Q

    def quotient(self, blocks):
        """blocks: list of disjoint masks covering V. Returns quotient HG and lift."""
        idx = {}
        for bi, B in enumerate(blocks):
            for v in bits(B):
                idx[v] = bi
        edges = []
        for m, w in self.edges:
            qm = 0
            for v in bits(m):
                qm |= 1 << idx[v]
            edges.append((qm, w))
        return HG(len(blocks), edges)


def lift(blocks, qmask):
    out = 0
    for i, B in enumerate(blocks):
        if qmask >> i & 1:
            out |= B
    return out


def graph_cut(Q, S, n):
    tot = Fr(0)
    for i in range(n):
        if S >> i & 1:
            for j in range(n):
                if not (S >> j & 1):
                    tot += Q[i][j]
    return tot


def greedy(f, order):
    """greedy vector of set function f (callable on masks) for an order (list)."""
    b = {}
    P = 0
    fP = f(0)
    for u in order:
        P2 = P | (1 << u)
        fP2 = f(P2)
        b[u] = fP2 - fP
        P, fP = P2, fP2
    return b


def vsum(b, S):
    return sum((b[u] for u in bits(S) if u in b), Fr(0))


# ---------------------------------------------------------------- instances

def rand_weight(rng, spread=False):
    if spread:
        e = rng.randint(-30, 30)
        return Fr(rng.randint(1, 9)) * (Fr(10) ** e)
    return Fr(rng.randint(1, 12), rng.randint(1, 5))


def inst_random(rng, n, m, maxk=None, spread=False):
    maxk = maxk or n
    edges = []
    for _ in range(m):
        k = rng.randint(2, maxk)
        vs = rng.sample(range(n), k)
        mask = sum(1 << v for v in vs)
        edges.append((mask, rand_weight(rng, spread)))
    return HG(n, edges)


def inst_single(n, w=Fr(1)):
    return HG(n, [((1 << n) - 1, w)])


def inst_zero(rng, n):
    # two components, so lambda = 0
    a = rng.randint(1, n - 1)
    left = list(range(a))
    right = list(range(a, n))
    edges = []
    for side in (left, right):
        if len(side) >= 2:
            for _ in range(3):
                k = rng.randint(2, len(side))
                vs = rng.sample(side, k)
                edges.append((sum(1 << v for v in vs), rand_weight(rng, True)))
    return HG(n, edges)


def inst_necklace(rng, beads, bead_size=2, heavy=Fr(10) ** 30, light=Fr(1)):
    """heavy beads joined cyclically by large light edges spanning two beads plus extra."""
    n = beads * bead_size
    edges = []
    B = [list(range(i * bead_size, (i + 1) * bead_size)) for i in range(beads)]
    for b in B:
        if len(b) >= 2:
            edges.append((sum(1 << v for v in b), heavy))
    for i in range(beads):
        j = (i + 1) % beads
        vs = B[i] + B[j]
        edges.append((sum(1 << v for v in vs), light))
    return HG(n, edges)


def inst_planted(rng, n, spread=False):
    h = n // 2
    L = list(range(h))
    R = list(range(h, n))
    edges = []
    for side in (L, R):
        if len(side) < 2:
            continue
        for _ in range(4):
            k = rng.randint(2, len(side))
            vs = rng.sample(side, k)
            edges.append((sum(1 << v for v in vs), Fr(10) ** 20 if spread else Fr(50)))
    for _ in range(2):
        k = rng.randint(2, n)
        vs = rng.sample(range(n), k)
        m = sum(1 << v for v in vs)
        if m & ((1 << h) - 1) and m >> h:
            edges.append((m, rand_weight(rng, spread)))
    return HG(n, edges)


def inst_bigside(rng, n):
    """large edges inside the planted shores, small crossing edges (extension setting)."""
    h = n // 2
    L = (1 << h) - 1
    R = ((1 << n) - 1) ^ L
    edges = [(L, Fr(7)), (R, Fr(9))]
    for _ in range(3):
        u = rng.randrange(h)
        v = rng.randrange(h, n)
        edges.append(((1 << u) | (1 << v), Fr(rng.randint(1, 3), 2)))
    return HG(n, edges)


def families(seed, nmin=4, nmax=8, per=3):
    rng = random.Random(seed)
    out = []
    for n in range(nmin, nmax + 1):
        for _ in range(per):
            out.append(("rand", inst_random(rng, n, rng.randint(2, 2 * n))))
            out.append(("spread", inst_random(rng, n, rng.randint(2, 2 * n), spread=True)))
            out.append(("zero", inst_zero(rng, n)))
            out.append(("planted", inst_planted(rng, n, spread=rng.random() < 0.5)))
            out.append(("bigside", inst_bigside(rng, n)))
        out.append(("single", inst_single(n, Fr(3, 7))))
        if n % 2 == 0 and n >= 6:
            out.append(("necklace", inst_necklace(rng, n // 2)))
    return out
