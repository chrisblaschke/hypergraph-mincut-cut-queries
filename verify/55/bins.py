"""Ordered-bin sampler masses computed ONLY from CUT-oracle values (exact),
plus closed-form indicator masses for comparison. Used by t2-t4."""
from fractions import Fraction as F
from itertools import product


def rect_mass(oracle, lists, X, lo, hi):
    """Alternating j-fold difference (sign: coverage term positive).
    Interval in list i is positions [lo[i], hi[i]) ; P^- = list[:lo], P^+ = list[:hi]."""
    j = len(lists)
    raw = F(0)
    for sig in product((0, 1), repeat=j):
        Q = set(X)
        for i, s in enumerate(sig):
            Q.update(lists[i][: (hi[i] if s else lo[i])])
        sign = (-1) ** (j - sum(sig))
        raw += sign * oracle(frozenset(Q))
    return -raw  # even j: raw = -(ind1+ind2)


def cell_masses(oracle, lists, X):
    """Dict tuple(vertices) -> mass, singleton cells, from CUT differences."""
    out = {}
    for pos in product(*[range(len(L)) for L in lists]):
        m = rect_mass(oracle, lists, X, list(pos), [p + 1 for p in pos])
        if m != 0:
            out[tuple(lists[i][p] for i, p in enumerate(pos))] = m
    return out


def closed_masses(edges, lists, X):
    """Closed-form: sum over edges w*(ind1+ind2) per tuple. edges: list of (set, weight)."""
    X = set(X)
    allL = set().union(*[set(L) for L in lists])
    out = {}
    for e, w in edges:
        if w == 0:
            continue
        inter = [[u for u in L if u in e] for L in lists]
        if any(len(I) == 0 for I in inter):
            continue
        if not (e & X):
            tup = tuple(I[0] for I in inter)
            out[tup] = out.get(tup, F(0)) + w
        if e <= (X | allL):
            tup = tuple(I[-1] for I in inter)
            out[tup] = out.get(tup, F(0)) + w
    return {k: v for k, v in out.items() if v != 0}


def trace_edges(H, A, B, U):
    """Report 50 two-anchor trace hypergraph on U (closed form)."""
    out = []
    for e, w in H:
        ha, hb = bool(e & A), bool(e & B)
        c = F(0) if (ha and hb) else (F(1, 2) if (ha or hb) else F(1))
        tr = frozenset(e & U)
        if c and len(tr) >= 2:
            out.append((tr, c * w))
    return out


def trace_oracle(f, A, B, U):
    """h_{A,B}(X) = 1/2[g(X)+g(U\\X)-g(empty)-g(U)], g(X)=f(A u X), from CUT values only."""
    A = frozenset(A)
    U = frozenset(U)
    g0 = f(A)
    gU = f(A | U)

    def h(X):
        X = frozenset(X)
        return F(1, 2) * (f(A | X) + f(A | (U - X)) - g0 - gU)

    return h
