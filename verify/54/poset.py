"""Membership posets, chain partitions, the two-generator lemma and the box search
(report 53, "Searching the near-minimum family with polynomial rank dependence").
Written for audit 54; independent of scratch/53.
"""
from fractions import Fraction as Fr
from core import check, bits, popcount


class Poset:
    """Variable membership classes of a family of shores (all containing v, omitting t)."""

    def __init__(self, n, fam):
        check(len(fam) >= 1)
        self.n = n
        full = (1 << n) - 1
        inter = full
        union = 0
        for X in fam:
            inter &= X
            union |= X
        self.fixed_in = inter
        self.fixed_out = full ^ union
        sig = {}
        for u in bits(union & ~inter & full):
            key = tuple((X >> u) & 1 for X in fam)
            sig.setdefault(key, 0)
            sig[key] |= 1 << u
        self.keys = list(sig.keys())
        self.cls = [sig[k] for k in self.keys]       # vertex masks
        m = self.m = len(self.cls)
        # leq[a] = bitmask of b with a <= b  (every member containing b contains a)
        mem = [[k[i] for k in self.keys] for i in range(len(fam))]   # mem[i][a]
        self.below = [0] * m    # below[b] = mask of a with a <= b (including b)
        for b in range(m):
            for a in range(m):
                if all(mem[i][a] or not mem[i][b] for i in range(len(fam))):
                    self.below[b] |= 1 << a
        for b in range(m):
            check(self.below[b] >> b & 1)
        # antisymmetry: distinct classes are not equivalent
        for a in range(m):
            for b in range(a + 1, m):
                check(not (self.below[b] >> a & 1 and self.below[a] >> b & 1))
        self.above = [0] * m
        for b in range(m):
            for a in bits(self.below[b]):
                self.above[a] |= 1 << b
        # members are ideals
        for X in fam:
            I = self.to_ideal(X)
            check(self.is_ideal(I))
            check(self.lift(I) == X)

    def to_ideal(self, X):
        I = 0
        for a, c in enumerate(self.cls):
            if X & c:
                check(X & c == c)
                I |= 1 << a
        return I

    def lift(self, I):
        X = self.fixed_in
        for a in bits(I):
            X |= self.cls[a]
        return X

    def is_ideal(self, I):
        for b in bits(I):
            if self.below[b] & ~I:
                return False
        return True

    def comparable(self, a, b):
        return bool(self.below[b] >> a & 1 or self.below[a] >> b & 1)

    def ideals(self):
        return [I for I in range(1 << self.m) if self.is_ideal(I)]

    def width(self):
        best = 0
        for X in range(1 << self.m):
            ok = True
            bx = bits(X)
            for i, a in enumerate(bx):
                for b in bx[i + 1:]:
                    if self.comparable(a, b):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                best = max(best, len(bx))
        return best

    def chain_partition(self):
        """minimum chain partition via bipartite matching on strict comparabilities."""
        m = self.m
        succ = [[b for b in range(m) if b != a and self.below[b] >> a & 1] for a in range(m)]
        match_r = [-1] * m

        def aug(a, seen):
            for b in succ[a]:
                if not seen >> b & 1:
                    seen |= 1 << b
                    if match_r[b] == -1:
                        match_r[b] = a
                        return True, seen
                    ok, seen = aug(match_r[b], seen)
                    if ok:
                        match_r[b] = a
                        return True, seen
            return False, seen
        for a in range(m):
            aug(a, 0)
        nxt = [-1] * m
        for b in range(m):
            if match_r[b] != -1:
                nxt[match_r[b]] = b
        has_prev = set(b for b in range(m) if match_r[b] != -1)
        chains = []
        for a in range(m):
            if a not in has_prev:
                ch = [a]
                while nxt[ch[-1]] != -1:
                    ch.append(nxt[ch[-1]])
                chains.append(ch)
        # verify
        seen = 0
        for ch in chains:
            for i in range(len(ch) - 1):
                check(self.below[ch[i + 1]] >> ch[i] & 1 and ch[i] != ch[i + 1])
            for a in ch:
                check(not seen >> a & 1)
                seen |= 1 << a
        check(seen == (1 << m) - 1)
        return chains

    def chains_of_length(self, t):
        out = []

        def ext(ch, last):
            if len(ch) == t:
                out.append(tuple(ch))
                return
            for b in range(self.m):
                if b != last and (last is None or (self.below[b] >> last & 1)) and b not in ch:
                    if last is None or b > -1:
                        ext(ch + [b], b)
        for a in range(self.m):
            ext([a], a)
        # dedupe as sets
        return list(set(frozenset(c) for c in out))

    def incomparable_sets(self, X, Y):
        for a in X:
            for b in Y:
                if a == b or self.comparable(a, b):
                    return False
        return True

    def lstar(self):
        """least l such that there are no three mutually incomparable l-element chains."""
        t = 1
        while True:
            chs = self.chains_of_length(t)
            if len(chs) < 3:
                return t
            k = len(chs)
            adj = [0] * k
            for i in range(k):
                for j in range(i + 1, k):
                    if self.incomparable_sets(chs[i], chs[j]):
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            tri = False
            for i in range(k):
                for j in bits(adj[i]):
                    if j > i and adj[i] & adj[j]:
                        tri = True
                        break
                if tri:
                    break
            if not tri:
                return t
            t += 1

    def generators(self, I):
        return [b for b in bits(I) if not (self.above[b] & I & ~(1 << b))]

    def principal(self, b):
        return self.below[b]


def lemma_check(P, w, l):
    """For every ideal, the report's deletion procedure leaves at most two generators with
    |I minus D| <= (g-2) w (l-1) <= w^2 l. Returns max |I minus D| over ideals (best D)."""
    worst_best = 0
    worst_proc = 0
    for I in P.ideals():
        gens = P.generators(I)
        g = len(gens)
        # private parts mutually incomparable
        def priv(x, gs):
            others = 0
            for y in gs:
                if y != x:
                    others |= P.principal(y)
            return P.principal(x) & ~others
        for i, x in enumerate(gens):
            for y in gens[i + 1:]:
                check(P.incomparable_sets(bits(priv(x, gens)), bits(priv(y, gens))),
                      "private parts comparable")
        gs = list(gens)
        lost = 0
        while len(gs) >= 3:
            sizes = [(popcount(priv(x, gs)), x) for x in gs]
            sz, x = min(sizes)
            check(sz <= w * (l - 1), "no small private part among >= 3 generators")
            lost += sz
            gs.remove(x)
        D = 0
        for x in gs:
            D |= P.principal(x)
        check(D & ~I == 0)
        check(popcount(I & ~D) == lost)
        check(lost <= max(0, g - 2) * w * (l - 1))
        check(lost <= w * w * l)
        worst_proc = max(worst_proc, lost)
        # best D over all pairs of elements of I (or fewer)
        el = bits(I)
        best = popcount(I)
        for i, a in enumerate(el):
            for b in el[i:]:
                Dab = P.principal(a) | P.principal(b)
                best = min(best, popcount(I & ~Dab))
        worst_best = max(worst_best, best)
    return worst_best, worst_proc


class BoxSearch:
    """The two-generator box search with quadtree squares and Monge row minima."""

    def __init__(self, P, chains, K, F):
        self.P, self.chains, self.K, self.F = P, chains, K, F
        self.pos = {}
        for h, ch in enumerate(chains):
            for i, a in enumerate(ch):
                self.pos[a] = (h, i)
        self.evals = 0
        self.cache = {}
        self.ideal_list = P.ideals()

    def prefix(self, h, length):
        return sum(1 << a for a in self.chains[h][:length])

    def arrays(self, g):
        """a_h(x) for chain g: x=0 empty, x>=1 principal ideal of chains[g][x-1]"""
        ch = self.chains[g]
        arr = []
        for x in range(len(ch) + 1):
            row = []
            Pi = 0 if x == 0 else self.P.principal(ch[x - 1])
            for h, chh in enumerate(self.chains):
                cnt = 0
                while cnt < len(chh) and Pi >> chh[cnt] & 1:
                    cnt += 1
                check(Pi & sum(1 << a for a in chh) == self.prefix(h, cnt), "ideal meets chain in prefix")
                row.append(cnt)
            arr.append(row)
        for h in range(len(self.chains)):
            for x in range(len(arr) - 1):
                check(arr[x][h] <= arr[x + 1][h])
        return arr

    def DU(self, A, B, x, y):
        D = 0
        U = 0
        for h, ch in enumerate(self.chains):
            ln = max(A[x][h], B[y][h])
            D |= self.prefix(h, ln)
            U |= self.prefix(h, min(len(ch), ln + self.K))
        return D, U

    def H(self, A, B, x, y, key):
        ck = (key, x, y)
        if ck in self.cache:
            return self.cache[ck]
        self.evals += 1
        D, U = self.DU(A, B, x, y)
        check(self.P.is_ideal(D))
        best = None
        arg = None
        for I in self.ideal_list:
            if I & ~U == 0 and D & ~I == 0:
                val = self.F(I)
                if best is None or val < best:
                    best, arg = val, I
        check(best is not None)
        self.cache[ck] = (best, arg)
        return best, arg

    def run(self, check_monge=True, brute_squares=True):
        overall = None
        side_sum = 0
        for g1 in range(len(self.chains)):
            for g2 in range(len(self.chains)):
                A = self.arrays(g1)
                B = self.arrays(g2)
                key = (g1, g2)
                nx, ny = len(A), len(B)
                Psz = 1
                while Psz < max(nx, ny):
                    Psz *= 2
                Ax = lambda x: min(x, nx - 1)
                By = lambda y: min(y, ny - 1)

                def winners(x, y):
                    return tuple(A[Ax(x)][h] >= B[By(y)][h] for h in range(len(self.chains)))

                def const(x0, y0, s):
                    w0 = winners(x0, y0)
                    for x in range(x0, x0 + s):
                        for y in range(y0, y0 + s):
                            if winners(x, y) != w0:
                                return False
                    return True
                squares = []
                stack = [(0, 0, Psz)]
                while stack:
                    x0, y0, s = stack.pop()
                    if s == 1 or const(x0, y0, s):
                        squares.append((x0, y0, s))
                    else:
                        h2 = s // 2
                        stack += [(x0, y0, h2), (x0 + h2, y0, h2), (x0, y0 + h2, h2), (x0 + h2, y0 + h2, h2)]
                for (x0, y0, s) in squares:
                    side_sum += s
                    Hf = lambda x, y: self.H(A, B, Ax(x), By(y), key)[0]
                    if check_monge and s > 1:
                        for x in range(x0, x0 + s):
                            for x2 in range(x + 1, x0 + s):
                                for y in range(y0, y0 + s):
                                    for y2 in range(y + 1, y0 + s):
                                        check(Hf(x, y) + Hf(x2, y2) <= Hf(x, y2) + Hf(x2, y),
                                              "Monge fails on a constant-winner square")
                    # D&C row minima
                    best = [None]

                    def rec(r0, r1, c0, c1):
                        if r0 > r1:
                            return
                        mid = (r0 + r1) // 2
                        bj, bv = None, None
                        for c in range(c0, c1 + 1):
                            val = Hf(mid, c)
                            if bv is None or val < bv:
                                bv, bj = val, c
                        if best[0] is None or bv < best[0]:
                            best[0] = bv
                        rec(r0, mid - 1, c0, bj)
                        rec(mid + 1, r1, bj, c1)
                    rec(x0, x0 + s - 1, y0, y0 + s - 1)
                    if brute_squares:
                        bm = min(Hf(x, y) for x in range(x0, x0 + s) for y in range(y0, y0 + s))
                        check(bm == best[0], "row-minima search missed the square minimum")
                    if overall is None or best[0] < overall:
                        overall = best[0]
        return overall, side_sum


def penalty_check(P, F_lift, f_single, D, U):
    """Explicit penalty reduction on one box: replace U by its largest ideal, penalize violated
    implications among free classes; every minimizer is feasible and the minimum equals H."""
    # largest ideal inside U
    Uid = U
    changed = True
    while changed:
        changed = False
        for b in bits(Uid):
            if P.below[b] & ~Uid:
                Uid &= ~(1 << b)
                changed = True
    check(D & ~Uid == 0)
    free = bits(Uid & ~D)
    bound = F_lift(D) + sum((f_single(a) for a in free), Fr(0))
    pen = bound + 1
    vals = {}
    for sub in range(1 << len(free)):
        Y = D
        for i, a in enumerate(free):
            if sub >> i & 1:
                Y |= 1 << a
        viol = 0
        for b in bits(Y & ~D):
            for a in bits(P.below[b] & ~(1 << b)):
                if not Y >> a & 1:
                    check(a in free, "constraint leaves the free set")
                    viol += 1
        vals[Y] = F_lift(Y) + pen * viol
    mn = min(vals.values())
    for Y, v in vals.items():
        if v == mn:
            check(P.is_ideal(Y), "penalized minimizer infeasible")
    hmin = min(F_lift(I) for I in vals if P.is_ideal(I))
    check(mn == hmin)
    return mn
