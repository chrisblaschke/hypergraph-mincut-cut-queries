"""Test 6: an end-to-end run of the exact algorithm's pipeline at small n, with scaled-down
constants (so this tests the interfaces and the good-event logic, not the probability bounds).

Pipeline on the good guess U = lambda (lambda > 0), idealizing only the graph-approximation
events by J0 = J = q (which satisfies q/2 <= J <= 2q):
  class contraction at 4rU  ->  small pinned call (MW over J-cheap v,t-shores of size <= h,
  thresholds A, one-endpoint losses)  ->  buffer by bisection with theta  ->  independent K
  sample, component quotient  ->  inner large call (class contraction, MW with exact greedy
  vectors, exact arc graphs, sampled arc filter, kept family, minimum over all ideals of its
  membership poset)  ->  lift and evaluate.
Checks: every returned value is a true cut value >= lambda (soundness, always); whenever the
analysis's good events hold (S in F, a stored A with missed <= 4dU exists, S retained in the
K-quotient, S survives the filter), the pipeline returns lambda. Event frequencies are reported.
"""
import math
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, bits, popcount, greedy, vsum, lift, graph_cut, families
from poset import Poset
from t1_arcs import arc_graph


def class_contract(H, U, r):
    Q = H.clique()
    n, full = H.n, H.full
    thr = 4 * r * U
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for u in range(n):
        for v in range(u + 1, n):
            ms = min(graph_cut(Q, C, n) for C in range(1, full) if (C >> u & 1) != (C >> v & 1))
            if ms > thr:
                parent[find(u)] = find(v)
    groups = {}
    for u in range(n):
        groups.setdefault(find(u), 0)
        groups[find(u)] |= 1 << u
    return list(groups.values())


def mw_small(H, Q, v, t, h, U, r, d, T, rng, stats):
    n, full = H.n, H.full
    F = [X for X in range(1, full) if X >> v & 1 and not X >> t & 1 and popcount(X) <= h
         and graph_cut(Q, X, n) <= 4 * r * U]
    if not F:
        return [], F
    wts = [1.0] * len(F)
    stored = []
    fAcap = 8 * r * U / d
    M = float(8 * r * U + 2 * fAcap)
    gamma = min(1 / (2 * M), float(d * U) / (2 * M * M)) * 8   # scaled up for small T
    gamma = min(gamma, 1 / (2 * M))
    for _ in range(T):
        Z = sum(wts)
        p = [w / Z for w in wts]
        x = [sum(p[i] for i, X in enumerate(F) if X >> u & 1) for u in range(n)]
        # threshold a in [d, 2d] minimizing J(A)
        cands = sorted(set([float(d)] + [xv for xv in x if float(d) <= xv <= 2 * float(d)]))
        best = None
        for a in cands:
            A = sum(1 << u for u in range(n) if x[u] >= a - 1e-12)
            val = graph_cut(Q, A, n)
            if best is None or val < best[0]:
                best = (val, A, a)
        _, A, a = best
        check(A >> v & 1 and not A >> t & 1)
        fA = H.f(A)
        Aorder = sorted(bits(A), key=lambda u: -x[u])
        b = {}
        P = 0
        for u in Aorder:
            b[u] = H.f(P | (1 << u)) - H.f(P)
            P |= 1 << u
        l = {u: b.get(u, Fr(0)) for u in range(n)}
        if fA > 0:
            z = {}
            for m, w in H.edges:
                if m & A and m & ~A & full:
                    k = popcount(m & ~A & full)
                    for y in bits(m & ~A & full):
                        z[y] = z.get(y, Fr(0)) + w / k
            ys = list(z.keys())
            y = rng.choices(ys, weights=[float(z[yy]) for yy in ys])[0]
            l[y] = -fA
        stored.append(A)
        for i, X in enumerate(F):
            loss = float(vsum(l, X))
            wts[i] *= max(1e-300, 1 - gamma * loss)
        mx = max(wts)
        wts = [w / mx for w in wts]
    return stored, F


def buffer(H, A, theta, U, stats):
    full = H.full
    ext = bits(full ^ A)
    fA = H.f(A)
    B = A
    stack = [ext] if ext else []
    while stack:
        Y = stack.pop()
        Ym = sum(1 << y for y in Y)
        I = fA + H.f(Ym) - H.f(A | Ym)
        stats["bins"] += 1
        if I < theta * U / 4:
            continue
        if len(Y) == 1:
            y = Y[0]
            if I >= theta * H.deg(y) / 2:
                B |= 1 << y
            continue
        mid = len(Y) // 2
        stack += [Y[:mid], Y[mid:]]
    return B


def sample_pairs(Q, n, m0, rng):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if Q[i][j] > 0]
    wts = [float(Q[i][j]) for i, j in pairs]
    if not pairs:
        return []
    return rng.choices(pairs, weights=wts, k=m0)


def components_outside(n, pairs, B):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for i, j in pairs:
        if not (B >> i & 1) and not (B >> j & 1):
            parent[find(i)] = find(j)
    g = {}
    for u in range(n):
        if not (B >> u & 1):
            g.setdefault(find(u), 0)
            g[find(u)] |= 1 << u
    return list(g.values())


def large_call(H, v, t, U, r, T, eta0, marcs, rng, S_img, stats):
    """returns best (value, mask in H) found, and whether S_img was kept."""
    n, full = H.n, H.full
    blocks = class_contract(H, U, r)
    bi = {}
    for i, Bk in enumerate(blocks):
        for u in bits(Bk):
            bi[u] = i
    if bi[v] == bi[t]:
        return None, False
    H2 = H.quotient(blocks)
    v2, t2 = bi[v], bi[t]
    S2 = sum(1 << bi[u] for u in bits(S_img)) if S_img is not None else None
    if S_img is not None:
        check(lift(blocks, S2) == S_img, "class contraction split S")
    Q2 = H2.clique()
    F = [X for X in range(1, H2.full) if X >> v2 & 1 and not X >> t2 & 1
         and graph_cut(Q2, X, H2.n) <= 4 * r * U]
    if not F:
        return None, False
    M = float(8 * r * U)
    gamma = 1 / (2 * M)
    wts = [1.0] * len(F)
    bs, caps = [], []
    for _ in range(T):
        Z = sum(wts)
        p = [w / Z for w in wts]
        x = [sum(p[i] for i, X in enumerate(F) if X >> u & 1) for u in range(H2.n)]
        order = sorted(range(H2.n), key=lambda u: -x[u])
        b, cap, _ = arc_graph(H2, order)
        bs.append(b)
        caps.append(cap)
        for i, X in enumerate(F):
            wts[i] *= 1 - gamma * float(vsum(b, X))
        mx = max(wts)
        wts = [w / mx for w in wts]
    bbar = {u: sum((b[u] for b in bs), Fr(0)) / T for u in range(H2.n)}
    # sample arcs from the mean graph
    arcs, aw = [], []
    for ti, cap in enumerate(caps):
        for i in range(H2.n):
            for j in range(H2.n):
                if cap[i][j] > 0:
                    arcs.append((i, j))
                    aw.append(float(cap[i][j]))
    drawn = rng.choices(arcs, weights=aw, k=marcs) if arcs else []
    surv = [X for X in F if not any((X >> i & 1) and not (X >> j & 1) for i, j in drawn)]
    S_in = S2 is not None and S2 in surv
    stats["S_survives_filter"] += int(S_in)
    if not surv:
        return None, False
    p0 = min(vsum(bbar, X) for X in surv)
    kept = [X for X in surv if vsum(bbar, X) <= p0 + eta0 * U]
    S_kept = S2 is not None and S2 in kept
    stats["S_kept"] += int(S_kept)
    P = Poset(H2.n, kept)
    best = None
    for I in P.ideals():
        X2 = P.lift(I)
        check(X2 >> v2 & 1 and not X2 >> t2 & 1)
        val = H2.f(X2)
        if best is None or val < best[0]:
            best = (val, lift(blocks, X2))
    return best, S_kept


def run(seed, nmin, nmax, per):
    rng = random.Random(seed)
    st = {"instances": 0, "trials": 0, "good_A": 0, "retained": 0, "S_survives_filter": 0,
          "S_kept": 0, "correct_given_good": 0, "returned_lambda": 0, "sound": 0, "bins": 0,
          "Kq_sizes_max": 0}
    for name, H0 in families(seed, nmin, nmax, per=per):
        H0.table()
        lam = H0.lam()
        if lam == 0:
            continue
        U = lam
        r = max(H0.rank, 2)
        blocks = class_contract(H0, U, r)
        H = H0.quotient(blocks)
        H.table()
        check(H.lam() == lam, "class contraction changed lambda")
        Q = H.clique()
        W = sum(sum(row) for row in Q) / 2
        mins = H.minima()
        S = min(mins, key=lambda X: (min(popcount(X), H.n - popcount(X)), X))
        if popcount(S) > H.n / 2:
            S = H.full ^ S
        st["instances"] += 1
        h = 1
        while h < popcount(S):
            h *= 2
        d = Fr(1, 8)
        theta = d / (40 * h * r * r)
        L = math.ceil(math.log2(2 * H0.n))
        overall = None
        for v in bits(S):
            for t in bits(H.full ^ S):
                st["trials"] += 1
                stored, F = mw_small(H, Q, v, t, h, U, r, d, 12, rng, st)
                check(S in F)
                missed = []
                for A in stored:
                    ms = sum((w for m, w in H.edges if m & A == 0 and m & S and m & S != m), Fr(0))
                    missed.append(ms)
                goodA = [A for A, ms in zip(stored, missed) if ms <= 4 * d * U]
                st["good_A"] += int(bool(goodA))
                m0 = int(4 * (1 + float(W / U)) * L)
                Kp = sample_pairs(Q, H.n, m0, rng)
                trial_best = None
                for A in stored:
                    B = buffer(H, A, theta, U, st)
                    comps = components_outside(H.n, Kp, B)
                    qb = [1 << u for u in bits(B)] + comps
                    st["Kq_sizes_max"] = max(st["Kq_sizes_max"], len(qb))
                    Hq = H.quotient(qb)
                    idx = {}
                    for i, Bk in enumerate(qb):
                        for u in bits(Bk):
                            idx[u] = i
                    if idx[v] == idx[t]:
                        continue
                    retained = all(c & S == 0 or c & S == c for c in comps)
                    Sq = sum(1 << idx[u] for u in bits(S)) if retained else None
                    if A in goodA and retained:
                        st["retained"] += 1
                    res, S_kept = large_call(Hq, idx[v], idx[t], U, r, 6, Fr(1, 4), 4 * Hq.n,
                                             rng, Sq, st)
                    if res is None:
                        continue
                    val, maskq = res
                    X = lift(qb, maskq)
                    check(H.f(X) == val and 0 < X < H.full)
                    check(val >= lam, "unsound value")
                    st["sound"] += 1
                    if S_kept:
                        check(val == lam, "good events held but the pipeline missed lambda")
                        st["correct_given_good"] += 1
                    if trial_best is None or val < trial_best:
                        trial_best = val
                if trial_best is not None and trial_best == lam:
                    st["returned_lambda"] += 1
    return st


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    per = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    print(run(seed, nmin, nmax, per))
