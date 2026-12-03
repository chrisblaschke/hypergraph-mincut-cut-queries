"""T7: constant-factor losses (report 53, 'Sampling a loss for unsplit and split parts').
Exact enumeration over vertex and part colourings for one edge:
  inside one part:  E[vertex-draw endpoint difference] >= range/8
  spanning parts:   E[part-draw endpoint difference]   >= range/16
  every kept directed link has mean crossing >= x_u - x_v >= 0 (trivial), and
  part-draw links always join different parts."""
import random
from fractions import Fraction as F
from itertools import product
from hg import check


def links(members, red, x):
    """Two crossing cycle links of an edge in the circular order red(desc x) + blue(desc x)."""
    k = lambda u: (-x[u], u)
    R = sorted([u for u in members if red[u]], key=k)
    B = sorted([u for u in members if not red[u]], key=k)
    if not R or not B:
        return []
    return [(R[-1], B[0]), (B[-1], R[0])]  # {lowest red, highest blue}, {lowest blue, highest red}


rng = random.Random(5507)
cnt = 0
for trial in range(3000):
    j = rng.randint(2, 7)
    e = list(range(j))
    x = {u: F(rng.randint(0, 5), 5) for u in e}
    rg = max(x.values()) - min(x.values())
    nparts = rng.randint(1, min(4, j))
    part = {u: rng.randrange(nparts) for u in e}
    spans = len(set(part.values())) >= 2
    # vertex draw
    ev = F(0)
    for col in product((0, 1), repeat=j):
        red = {u: col[u] for u in e}
        for a, b in links(e, red, x):
            if part[a] == part[b]:
                ev += F(1, 2) * abs(x[a] - x[b]) / 2 ** j
    # part draw
    ep = F(0)
    parts = sorted(set(part.values()))
    for col in product((0, 1), repeat=len(parts)):
        cmap = dict(zip(parts, col))
        red = {u: cmap[part[u]] for u in e}
        for a, b in links(e, red, x):
            check(part[a] != part[b], "part draw endpoints in different parts")
            ep += F(1, 2) * abs(x[a] - x[b]) / 2 ** len(parts)
    if not spans:
        check(ev >= rg / 8, "internal edge range/8")
    else:
        check(ep >= rg / 16, "spanning edge range/16")
    check(ev + ep >= rg / 16, "sum >= range/16")
    cnt += 1
print(f"T7 cycle-link losses: {cnt} edges (sizes 2-7, ties allowed), exact enumeration: PASS")
