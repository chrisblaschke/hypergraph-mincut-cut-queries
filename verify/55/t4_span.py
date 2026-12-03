"""T4: drawing spanning tuples (report 53, 'Drawing the terms that span parts').
For random terms (lists, background, orders), random final parts, every part
coloring and every two-colour output assignment sigma:
  (i)  mu1(tau)+mu2(tau) >= mu(tau) for every tau of colour pattern sigma (domination);
  (ii) proposal totals Z1, Z2 <= 2 * weight of oracle edges spanning parts;
  (iii) the reweighted accepted expectation equals the original measure on
        spanning tuples, exactly (sum over colourings / (1-2^(1-s))).
Oracles: f on V, h_{A,B} on U, g=2(h_{H,0}-h_{A,B}) on U. All masses from CUT values."""
import random
from fractions import Fraction as F
from itertools import product
from hg import cut, rand_hypergraph, check
from bins import cell_masses, trace_oracle, trace_edges

rng = random.Random(5502)
ndom = nexp = 0
for trial in range(800):
    n = rng.randint(5, 8)
    H = rand_hypergraph(rng, n, spread=(40 if trial % 4 == 1 else 6), zero_min=(trial % 4 == 0))
    f = lambda S: cut(H, S)
    lab = {u: rng.choice("ABUUUU") for u in range(n)}
    A = frozenset(u for u in range(n) if lab[u] == "A")
    B = frozenset(u for u in range(n) if lab[u] == "B")
    U = frozenset(u for u in range(n) if lab[u] == "U")
    which = trial % 3
    if which == 0:
        oracle, ground, edges = f, list(range(n)), H
    elif which == 1:
        oracle, ground, edges = trace_oracle(f, A, B, U), sorted(U), trace_edges(H, A, B, U)
    else:
        h = trace_oracle(f, A, B, U)
        hH = trace_oracle(f, A | B, frozenset(), U)
        oracle = lambda X, h=h, hH=hH: 2 * (hH(X) - h(X))
        ground = sorted(U)
        edges = [(frozenset(e & U), w) for e, w in H if (e & A) and (e & B) and len(e & U) >= 2]
    if len(ground) < 3:
        continue
    g = list(ground)
    rng.shuffle(g)
    j = 4 if (len(g) >= 6 and rng.random() < 0.3) else 2
    nl = rng.randint(j, len(g))
    cuts = sorted(rng.sample(range(1, nl), j - 1))
    lists = [g[a:b] for a, b in zip([0] + cuts, cuts + [nl])]
    X = set(u for u in g[nl:] if rng.random() < 0.5)
    # final parts: random partition of ground
    nparts = rng.randint(2, min(4, len(g)))
    part = {u: rng.randrange(nparts) for u in g}
    mu = cell_masses(oracle, lists, X)
    span_w = sum((w for e, w in edges if len({part[u] for u in e if u in part}) >= 2), F(0))
    recovered = {}
    for pc in product((0, 1), repeat=nparts):
        col = {u: pc[part[u]] for u in g}
        for sig in product((0, 1), repeat=j):
            if len(set(sig)) < 2:
                continue
            Dp = [[u for u in L if col[u] == s] for L, s in zip(lists, sig)]
            if any(len(L) == 0 for L in Dp):
                # then no original tuple of this pattern exists
                for tau in mu:
                    check(tuple(col[u] for u in tau) != sig, "empty-list branch loses mass")
                continue
            E = set().union(*map(set, lists)) - set().union(*map(set, Dp))
            m1 = cell_masses(oracle, Dp, X)
            m2 = cell_masses(oracle, Dp, X | E)
            Z1, Z2 = sum(m1.values(), F(0)), sum(m2.values(), F(0))
            check(Z1 <= 2 * span_w and Z2 <= 2 * span_w, "proposal mass cap")
            for tau, m in mu.items():
                if tuple(col[u] for u in tau) != sig:
                    continue
                prop = m1.get(tau, F(0)) + m2.get(tau, F(0))
                check(prop >= m, f"domination trial={trial}")
                ndom += 1
                s = len({part[u] for u in tau})
                # accepted expectation contribution: (prop/Z)*(m/prop)*Z = m ; reweight
                recovered[tau] = recovered.get(tau, F(0)) + m / (F(2) ** nparts) / (1 - F(2) ** (1 - s))
    target = {tau: m for tau, m in mu.items() if len({part[u] for u in tau}) >= 2}
    check(recovered == target, f"reweighting trial={trial}")
    nexp += 1

print(f"T4 spanning tuples: {ndom} domination checks, {nexp} exact reweighting identities "
      f"(oracles f, h, g): PASS")
