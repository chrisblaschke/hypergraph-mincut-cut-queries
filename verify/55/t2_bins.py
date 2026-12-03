"""T2: ordered-bin identity, rectangle additivity and mass cap; two-anchor trace
identity with possibly EMPTY anchors; g = 2(h_{H,empty} - h_{A,B}) identity. Exact."""
import random
from fractions import Fraction as F
from hg import cut, rand_hypergraph, check, all_shores
from bins import rect_mass, cell_masses, closed_masses, trace_edges, trace_oracle

rng = random.Random(55)
n_cells = n_rect = n_trace = 0
for trial in range(1500):
    n = rng.randint(5, 9)
    H = rand_hypergraph(rng, n, zero_min=(trial % 5 == 0))
    f = lambda S: cut(H, S)
    V = list(range(n))
    rng.shuffle(V)
    j = rng.choice([2, 2, 4]) if n >= 6 else 2
    # split a prefix of V into j nonempty lists, some background, rest outside
    nl = rng.randint(j, n)
    lists_v = V[:nl]
    cuts = sorted(rng.sample(range(1, nl), j - 1))
    lists = [lists_v[a:b] for a, b in zip([0] + cuts, cuts + [nl])]
    others = V[nl:]
    X = set(u for u in others if rng.random() < 0.5)
    cm = cell_masses(f, lists, X)
    cl = closed_masses(H, lists, X)
    check(cm == cl, f"cell identity trial={trial}")
    n_cells += sum(1 for _ in cm)
    for val in cm.values():
        check(val >= 0, "nonneg")
    # random rectangle = sum of its cells; full rectangle <= 2 * weight touching all lists
    lo = [rng.randrange(len(L)) for L in lists]
    hi = [rng.randint(l + 1, len(L)) for l, L in zip(lo, lists)]
    rm = rect_mass(f, lists, X, lo, hi)
    s = sum((v for k, v in cm.items()
             if all(lists[i].index(k[i]) >= lo[i] and lists[i].index(k[i]) < hi[i] for i in range(j))), F(0))
    check(rm == s, "rectangle additivity")
    full = rect_mass(f, lists, X, [0] * j, [len(L) for L in lists])
    touch = sum((w for e, w in H if all(e & set(L) for L in lists)), F(0))
    check(full <= 2 * touch, "mass cap")
    n_rect += 1

    # trace identity, anchors may be empty
    perm = list(range(n))
    rng.shuffle(perm)
    a = rng.randint(0, 2)
    b = rng.randint(0, 2)
    A = frozenset(perm[:a])
    B = frozenset(perm[a:a + b])
    U = frozenset(perm[a + b:])
    h = trace_oracle(f, A, B, U)
    T = trace_edges(H, A, B, U)
    Hset = A | B
    hH = trace_oracle(f, Hset, frozenset(), U)
    both = [(frozenset(e & U), w) for e, w in H if (e & A) and (e & B) and len(e & U) >= 2]
    Ul = sorted(U)
    for mask in range(1 << len(Ul)):
        Xs = frozenset(u for i, u in enumerate(Ul) if mask >> i & 1)
        check(h(Xs) == cut(T, Xs), "trace identity")
        check(2 * (hH(Xs) - h(Xs)) == cut(both, Xs), "g identity")
        n_trace += 1

print(f"T2 ordered bins: {n_cells} nonzero cells and {n_rect} rectangles match the indicator formula; "
      f"{n_trace} trace/g identities (anchors may be empty): PASS")
