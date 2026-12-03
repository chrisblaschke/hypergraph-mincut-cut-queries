"""Shared exact helpers for audit 55 (brief 55). Exact rational arithmetic only.

Purpose: test report 53's approximation lemmas. Project: nary8-work, brief 55.
"""
from fractions import Fraction as F
from itertools import combinations
import random


class CheckError(Exception):
    pass


def check(cond, msg="check failed"):
    # Survives python -O (no bare assert).
    if not cond:
        raise CheckError(msg)


def cut(H, S):
    """CUT value: total weight of edges meeting S and its complement."""
    S = set(S)
    tot = F(0)
    for e, w in H:
        k = len(e & S)
        if 0 < k < len(e):
            tot += w
    return tot


def all_shores(n):
    for mask in range(1, (1 << n) - 1):
        yield frozenset(i for i in range(n) if mask >> i & 1)


def min_cut(H, n):
    return min(cut(H, S) for S in all_shores(n))


def rand_weight(rng, spread=40):
    """Rational weight possibly spanning many orders of magnitude."""
    mode = rng.random()
    if mode < 0.15:
        return F(0)
    base = F(rng.randint(1, 97), rng.randint(1, 13))
    if mode < 0.55:
        return base
    return base * F(10) ** rng.randint(-spread, spread)


def rand_hypergraph(rng, n, m=None, maxsize=None, spread=40, zero_min=False):
    """Random hypergraph on range(n) with edges of size up to maxsize (default n)."""
    if maxsize is None:
        maxsize = n
    if m is None:
        m = rng.randint(1, 3 * n)
    H = []
    if zero_min:
        # two hidden blocks with no edge between them
        perm = list(range(n))
        rng.shuffle(perm)
        cutpt = rng.randint(1, n - 1)
        blocks = [perm[:cutpt], perm[cutpt:]]
        for _ in range(m):
            b = blocks[rng.randrange(2)]
            if len(b) < 2:
                continue
            k = rng.randint(2, len(b))
            e = frozenset(rng.sample(b, k))
            H.append((e, rand_weight(rng, spread)))
        return H
    for _ in range(m):
        k = rng.randint(2, max(2, maxsize))
        k = min(k, n)
        e = frozenset(rng.sample(range(n), k))
        H.append((e, rand_weight(rng, spread)))
    # sometimes add the whole vertex set and near-whole edges
    if rng.random() < 0.5:
        H.append((frozenset(range(n)), rand_weight(rng, spread)))
    if rng.random() < 0.3 and n >= 3:
        drop = rng.randrange(n)
        H.append((frozenset(range(n)) - {drop}, rand_weight(rng, spread)))
    return H


def greedy_vector(phi, order, ground):
    """Greedy vector of set function phi along `order` (a list); zero off order."""
    vec = {u: F(0) for u in ground}
    cur = set()
    prev = phi(frozenset())
    for u in order:
        cur.add(u)
        val = phi(frozenset(cur))
        vec[u] += val - prev
        prev = val
    return vec


def edge_greedy(E, key):
    """Greedy vector of the cut function of one edge E: e_high - e_low (zero if |E|<2)."""
    if len(E) < 2:
        return {}
    hi = max(E, key=key)
    lo = min(E, key=key)
    return {hi: F(1), lo: F(-1)} if hi != lo else {}


def vadd(a, b, c=F(1)):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, F(0)) + c * v
    return {k: v for k, v in out.items() if v != 0}


def vdot_set(v, S):
    return sum((val for k, val in v.items() if k in S), F(0))


def vdot(v, x):
    return sum((val * x[k] for k, val in v.items()), F(0))


def lovasz(H, x):
    """Sum of weighted ranges = integral of f over thresholds of x."""
    return sum((w * (max(x[u] for u in e) - min(x[u] for u in e)) for e, w in H), F(0))
