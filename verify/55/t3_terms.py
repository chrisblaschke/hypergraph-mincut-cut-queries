"""T3: means of the high term and the parity low term, computed ONLY from CUT
queries through the ordered-bin rule, versus the closed forms in report 53.
Version (a): dyadic-anchor estimator  = high(f) + parity(h_{A,B} on U).
Version (b): coupled estimator         = high(f) + parity(f on V) - parity(g on U).
Also: (a) mean . 1_S <= f(S) for every shore S; each per-edge mean vector . x >= 0. Exact."""
import random
from fractions import Fraction as F
from itertools import combinations
from hg import cut, rand_hypergraph, check, all_shores, vadd, vdot_set, vdot
from bins import cell_masses, trace_oracle


def keyf(x):
    return lambda u: (-x[u], u)  # position in 'decreasing x, ties by index'


def gr(E, x):
    """greedy vector of cut_E in decreasing-x order: e_first - e_last."""
    E = list(E)
    if len(E) < 2:
        return {}
    s = sorted(E, key=keyf(x))
    return {s[0]: F(1), s[-1]: F(-1)}


def high_mean(f, A, B, U, x):
    Ud = sorted(U, key=keyf(x))
    Al = sorted(A)
    out = {}
    if not Ud or not Al:
        return out
    for (u, a), m in cell_masses(f, [Ud, Al], set()).items():
        out = vadd(out, {u: F(1), a: F(-1)}, m)
    for (u, a), m in cell_masses(f, [Ud[::-1], Al], set()).items():
        out = vadd(out, {a: F(1), u: F(-1)}, m)
    return out


def parity_mean(oracle, clists, x):
    """clists: list of ordered color lists (may be empty)."""
    k = len(clists)
    out = {}
    for j in range(2, k + 1, 2):
        for T in combinations(range(k), j):
            lists = [clists[c] for c in T]
            if any(len(L) == 0 for L in lists):
                continue
            others = [c for c in range(k) if c not in T]
            for mask in range(1 << len(others)):
                X = set()
                for i, c in enumerate(others):
                    if mask >> i & 1:
                        X.update(clists[c])
                pw = F(1, 2 ** len(others))
                for tup, m in cell_masses(oracle, lists, X).items():
                    s = sorted(tup, key=keyf(x))
                    vec = {u: F((-1) ** i) for i, u in enumerate(s)}
                    out = vadd(out, vec, m * pw * F(2) ** (1 - j))
    return out


def reps(E, clists):
    first, last = [], []
    for L in clists:
        I = [u for u in L if u in E]
        if I:
            first.append(I[0])
            last.append(I[-1])
    return first, last


def half_rep_vec(E, clists, x):
    fi, la = reps(E, clists)
    return vadd({k: v / 2 for k, v in gr(fi, x).items()}, {k: v / 2 for k, v in gr(la, x).items()})


rng = random.Random(5501)
na = nb = nshore = 0
nz_hi = nz_a = nz_b = 0
for trial in range(800):
    n = rng.randint(5, 8)
    H = rand_hypergraph(rng, n, spread=(40 if trial % 4 == 1 else 6), zero_min=(trial % 4 == 0))
    f = lambda S: cut(H, S)
    x = {u: F(rng.randint(0, 6), 6) for u in range(n)}
    k = rng.choice([2, 3, 4])
    lab = {u: rng.choice("AABBUUUUUU") for u in range(n)}
    A = frozenset(u for u in range(n) if lab[u] == "A")
    B = frozenset(u for u in range(n) if lab[u] == "B")
    U = frozenset(u for u in range(n) if lab[u] == "U")
    color = {u: rng.randrange(k) for u in range(n)}
    corder = {}
    for c in range(k):
        mem = [u for u in range(n) if color[u] == c]
        rng.shuffle(mem)  # random order inside each color
        corder[c] = mem
    clV = [corder[c] for c in range(k)]
    clU = [[u for u in corder[c] if u in U] for c in range(k)]  # inherited order

    hi = high_mean(f, A, B, U, x)
    nz_hi += bool(hi)
    # (a)
    h = trace_oracle(f, A, B, U)
    meanA = vadd(hi, parity_mean(h, clU, x))
    closedA = {}
    for e, w in H:
        ha, hb = bool(e & A), bool(e & B)
        tr = e & U
        c = F(0) if (ha and hb) else (F(1, 2) if (ha or hb) else F(1))
        per = {}
        if ha and hb:
            per = vadd(per, gr(tr, x))
        per = vadd(per, half_rep_vec(tr, clU, x), c)
        check(vdot(per, x) >= 0, "per-edge mean . x >= 0")
        closedA = vadd(closedA, per, w)
    check(meanA == closedA, f"version (a) mean trial={trial}")
    na += 1
    nz_a += bool(meanA)
    for S in all_shores(n):
        check(vdot_set(meanA, S) <= f(S), "mean . 1_S <= f(S)")
        nshore += 1
    # (b)
    Hs = A | B
    hH = trace_oracle(f, Hs, frozenset(), U)
    gfun = lambda X: 2 * (hH(X) - h(X))
    meanB = vadd(vadd(hi, parity_mean(f, clV, x)), parity_mean(gfun, clU, x), F(-1))
    closedB = {}
    for e, w in H:
        ha, hb = bool(e & A), bool(e & B)
        per = half_rep_vec(e, clV, x)
        if ha and hb:
            per = vadd(per, gr(e & U, x))
            per = vadd(per, half_rep_vec(e & U, clU, x), F(-1))
        closedB = vadd(closedB, per, w)
    check(meanB == closedB, f"version (b) mean trial={trial}")
    nb += 1
    nz_b += bool(meanB)

print(f"T3 estimator means from CUT queries: {na} instances of version (a), {nb} of version (b) match the "
      f"closed forms exactly (nonzero: high term {nz_hi}, (a) {nz_a}, (b) {nz_b}); {nshore} shore checks of mean.1_S <= f(S): PASS")
