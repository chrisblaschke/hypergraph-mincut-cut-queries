"""T6: the multi-rate multiplicative-weights tree of report 53 (two-rate update
= depth 2; nested 9/5 update = depth m+1). NOT exact: mpmath at 60 digits, because
the update uses real powers (normalizer)^(gamma_i/gamma_(i+1)). Fixed seeds.
Checks every round: root normalizer <= 1 - gamma_1 * (joint mean loss).
Checks at the end, for EVERY leaf as comparator:
  sum_t a_t <= sum_t l_t(S*) + sum_j gamma_j sum_{type j} l(S*)^2 + sum_d log(B_d)/gamma_d.
Losses: signed, adaptive (anti-correlated with current weights), |gamma_j l| <= 1/2."""
import random
import mpmath as mp
from itertools import product

mp.mp.dps = 60


def run(seed, branch, T):
    rng = random.Random(seed)
    D = len(branch)
    H = sorted([mp.mpf(rng.uniform(1, 50)) for _ in range(D)], reverse=True)  # nonincreasing
    c = mp.mpf(rng.uniform(0.05, 0.5))
    gam = [c / h for h in H]  # nondecreasing, gamma*H = c <= 1/2
    prefixes = {0: [()]}
    for d in range(1, D + 1):
        prefixes[d] = [p + (i,) for p in prefixes[d - 1] for i in range(branch[d - 1])]
    # conditional distributions: pi[node] = list of child probabilities
    pi = {node: [mp.mpf(1) / branch[len(node)]] * branch[len(node)] for d in range(D) for node in prefixes[d]}

    def path_prob(path):
        pr = mp.mpf(1)
        for d in range(len(path)):
            pr *= pi[path[:d]][path[d]]
        return pr

    total_a = mp.mpf(0)
    comp_l = {leaf: mp.mpf(0) for leaf in prefixes[D]}
    comp_q = {leaf: mp.mpf(0) for leaf in prefixes[D]}
    for t in range(T):
        j = rng.randint(1, D)  # selected depth (type)
        # adaptive adversary: loss at depth-j node, anti-correlated with its path probability
        loss = {}
        for node in prefixes[j]:
            sgn = 1 if path_prob(node) > mp.mpf(1) / len(prefixes[j]) else -1
            mag = mp.mpf(rng.uniform(0, 1)) * H[j - 1]
            loss[node] = sgn * mag if rng.random() < 0.8 else -sgn * mag
        a = sum(path_prob(node) * loss[node] for node in prefixes[j])
        total_a += a
        # update depth j: each depth-(j-1) node's distribution
        N = {}
        for par in prefixes[j - 1]:
            new = [pi[par][i] * (1 - gam[j - 1] * loss[par + (i,)]) for i in range(branch[j - 1])]
            Z = sum(new)
            N[par] = Z
            pi[par] = [w / Z for w in new]
        # ancestors, bottom-up
        for i in range(j - 1, 0, -1):
            N2 = {}
            for par in prefixes[i - 1]:
                new = [pi[par][ch] * N[par + (ch,)] ** (gam[i - 1] / gam[i]) for ch in range(branch[i - 1])]
                Z = sum(new)
                N2[par] = Z
                pi[par] = [w / Z for w in new]
            N = N2
        root_factor = N[()]
        assert root_factor <= 1 - gam[0] * a + mp.mpf(10) ** -50, "root factor"
        for leaf in prefixes[D]:
            l = loss[leaf[:j]]
            comp_l[leaf] += l
            comp_q[leaf] += gam[j - 1] * l * l
    over = sum(mp.log(branch[d]) / gam[d] for d in range(D))
    worst = None
    global NEG
    for leaf in prefixes[D]:
        if comp_l[leaf] + over < total_a:
            NEG += 1  # negative control: bound WITHOUT the quadratic term fails here
        rhs = comp_l[leaf] + comp_q[leaf] + over
        slack = rhs - total_a
        assert slack >= -mp.mpf(10) ** -40, f"regret violated seed={seed} leaf={leaf}"
        worst = slack if worst is None else min(worst, slack)
    return worst


NEG = 0
n = 0
for seed in range(60):
    branch = [random.Random(seed).randint(2, 3) for _ in range(1 + seed % 4)]
    run(seed, branch, 300)
    n += 1
print(f"T6 multi-rate MW tree: {n} runs (depth 1-4, 300 adaptive signed rounds each); per-round root "
      f"factor and final regret bound hold for every comparator leaf: PASS (60-digit floats, not exact); "
      f"negative control: dropping the quadratic term breaks the bound for {NEG} comparator leaves")
