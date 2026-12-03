"""Test 3: the modular bound of the small pinned call (report 53, "A pinned call linear in a bound
on the shore size").

For a set A with v in A, t not in A, and a level vector x in [0,1]^V with x_v = 1, x_t = 0,
A = {x >= a}, we compute exactly (by enumerating all orders of the complement):
  * the expected greedy vector b with A first (A in decreasing x) and the complement uniform;
  * exterior coordinates equal -z_y = -sum_{e ∋ y, e meets A} w_e/|e minus A|, A-coordinates
    are the prefix differences, sum over A = f(A);
  * b.x >= b.(x-a)_+ = integral_a^1 f({x >= z}) dz;
  * for each one-endpoint draw y (prob z_y/f(A)), l.x >= the same integral, and
    |l(X)| <= f(X) + 2 f(A) for every X;
  * the per-edge deficit f_e(S) - b_e(S) >= 0 for all S, equal to [e crosses S] when e is
    disjoint from A; so missed(A,S) <= f(S) - b(S) for every S.
x is a random convex combination of v,t-shores with rational weights, as in the algorithm.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr
from core import HG, check, greedy, vsum, bits, families, popcount


def expected_greedy_Afirst(H, Aorder, ext):
    n = H.n
    tot = {u: Fr(0) for u in range(n)}
    cnt = 0
    for perm in itertools.permutations(ext):
        b = greedy(H.f, list(Aorder) + list(perm))
        for u in range(n):
            tot[u] += b[u]
        cnt += 1
    return {u: tot[u] / cnt for u in range(n)}


def per_edge_expected(H, e_mask, w, Aorder, ext):
    sub = HG(H.n, [(e_mask, w)])
    return expected_greedy_Afirst(sub, Aorder, ext)


def lovasz_integral(H, x, lo):
    """integral from lo to 1 of f({x >= z}) dz, x rational."""
    levels = sorted(set([lo, Fr(1)] + [xv for xv in x if lo < xv < 1]))
    tot = Fr(0)
    for i in range(len(levels) - 1):
        z0, z1 = levels[i], levels[i + 1]
        # on (z0, z1], {x >= z} = {x >= z1}
        S = sum(1 << u for u in range(H.n) if x[u] >= z1)
        tot += (z1 - z0) * H.f(S)
    return tot


def run(seed, nmax):
    rng = random.Random(seed)
    cnt = {"cases": 0, "draws": 0, "shores": 0, "edge_checks": 0}
    for name, H in families(seed, 3, nmax, per=1):
        H.table()
        n = H.n
        lam = H.lam()
        for _ in range(3):
            v, t = rng.sample(range(n), 2)
            # family of v,t-shores, random convex combination of a few
            shores = [X for X in range(1, H.full) if X >> v & 1 and not X >> t & 1]
            pick = rng.sample(shores, min(len(shores), rng.randint(1, 4)))
            ws = [Fr(rng.randint(1, 5)) for _ in pick]
            Z = sum(ws)
            x = [sum((wi for wi, X in zip(ws, pick) if X >> u & 1), Fr(0)) / Z for u in range(n)]
            check(x[v] == 1 and x[t] == 0)
            # threshold a: choose among levels in (0,1]
            lv = sorted(set(xv for xv in x if xv > 0))
            a = rng.choice(lv)
            A = sum(1 << u for u in range(n) if x[u] >= a)
            check(A >> v & 1 and not A >> t & 1)
            Aorder = sorted(bits(A), key=lambda u: -x[u])
            ext = bits(H.full ^ A)
            b = expected_greedy_Afirst(H, Aorder, ext)
            fA = H.f(A)
            # A-coordinates equal prefix differences
            P = 0
            for u in Aorder:
                check(b[u] == H.f(P | (1 << u)) - H.f(P))
                P |= 1 << u
            check(vsum(b, A) == fA)
            z = {y: Fr(0) for y in ext}
            for m, w in H.edges:
                if m & A and m & ~A & H.full:
                    k = popcount(m & ~A & H.full)
                    for y in bits(m & ~A & H.full):
                        z[y] += w / k
            for y in ext:
                check(b[y] == -z[y], "exterior coordinate")
                check(b[y] <= 0)
            check(sum(z.values(), Fr(0)) == fA)
            bx = sum((b[u] * x[u] for u in range(n)), Fr(0))
            integ = lovasz_integral(H, x, a)
            bxa = sum((b[u] * (x[u] - a) for u in bits(A)), Fr(0))
            check(bxa == integ, "Lovasz on (x-a)_+")
            check(bx >= bxa, "b.x >= b.(x-a)_+")
            check(integ >= (1 - a) * lam)
            # one-endpoint draws
            if fA > 0:
                for y in ext:
                    if z[y] == 0:
                        continue
                    l = {u: (b[u] if A >> u & 1 else Fr(0)) for u in range(n)}
                    l[y] = -fA
                    lx = sum((l[u] * x[u] for u in range(n)), Fr(0))
                    check(lx >= integ, "l.x lower bound on a draw")
                    for X in range(1, H.full):
                        check(abs(vsum(l, X)) <= H.f(X) + 2 * fA, "loss range")
                        cnt["shores"] += 1
                    cnt["draws"] += 1
                # mean of draws equals b
                for y in ext:
                    check(sum((z[yy] / fA * (-fA if yy == y else 0) for yy in ext), Fr(0)) == b[y])
            # per-edge deficits and missed weight
            be = []
            for m, w in H.edges:
                be.append((m, w, per_edge_expected(H, m, w, Aorder, ext)))
            for S in range(1, H.full):
                missed = Fr(0)
                for m, w, bb in be:
                    fe = w if (m & S and m & S != m) else Fr(0)
                    d = fe - vsum(bb, S)
                    check(d >= 0, "per-edge deficit")
                    if m & A == 0:
                        check(d == fe, "disjoint edge deficit")
                        missed += fe
                    cnt["edge_checks"] += 1
                check(missed <= H.f(S) - vsum(b, S), "missed weight bound")
            cnt["cases"] += 1
    return cnt


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    print(run(seed, nmax))
