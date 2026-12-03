# Subquadratic hypergraph global minimum cut with CUT queries

Chris Blaschke (Ax0s) · Preprint · Version 1.0.0 · [Paper (PDF)](paper/hypergraph-mincut-cut-queries.pdf)

## Abstract

We study the randomized CUT-query complexity of global minimum cut on weighted `n`-vertex hypergraphs with arbitrary nonnegative real hyperedge weights, no weight floor, no bound on the number of hyperedges, and unrestricted offline computation. Blikstad, van den Brand, Mukhopadhyay, and Nanongkai (STOC 2021, `arXiv:2102.05548`, §6, p. 21) asked whether an `n^(1 + Omega(1))` lower bound or an `n^(2 - Omega(1))` upper bound exists for computing hypergraph min-cut in the CUT query model. While the exact unrestricted-rank question remains open, we break the quadratic barrier in two directions: **Exact global minimum cut at polynomial rank (Theorem 1):** For supplied rank bound `2 <= r <= n`, a randomized algorithm returns an exact global minimum shore and its queried CUT value with probability at least `2/3` in `n r^O(1) log^O(1)(2n)` CUT queries (explicitly `O(n (r^36 log(2r) L^12 + r^32 L^13))` with `L = ceil(log_2(2n))`, subquadratic for every `r <= n^c` with `c < 1/36`, and `c < 1/31` with `K_0 = 8 r U` and an `O(k^3 log^2 k)` submodular minimizer). The hidden constants are large (on the order of `10^60`), so the bound is asymptotic. **Unrestricted-rank `(1 + epsilon)`-approximation (Theorem 2):** For arbitrary rank (edges up to size `n`) and every `0 < epsilon <= 1`, a randomized algorithm returns a nonempty proper shore of cost at most `(1 + epsilon) lambda` together with its exact queried CUT value with probability at least `2/3` in `2^O(1/epsilon^2) n^(9/5) log^O(1)(2n/epsilon)` CUT queries using an `O(k^2 log(k + 2))` exact real submodular minimizer (Ene and Nguyen, `arXiv:2610.25403v2`, §9, Oct/Nov 2026 preprint), or in `2^O(1/epsilon^2) n^(21/11) log^O(1)(2n/epsilon)` CUT queries using the peer-reviewed strongly polynomial real submodular minimizer of Iwata and Orlin (2009). A separate expansion-contraction step gives an `O(log(2n))`-approximation in `n log^O(1)(2n)` CUT queries at unrestricted rank.

## Main results

- Exact global min-cut with CUT queries in `n r^O(1) log^O(1)(2n)` queries at supplied rank bound `r`, with an explicit subquadratic regime and no weight floor.
- Unrestricted rank: `(1 + epsilon)`-approximation in `2^O(1/epsilon^2) n^(9/5) log^O(1)(2n/epsilon)` CUT queries with Ene–Nguyen real SFM; the peer-reviewed Iwata–Orlin fallback gives exponent `21/11`.
- Unrestricted rank: an `O(log(2n))`-approximation in `n log^O(1)(2n)` CUT queries.

## Build the paper

With [Tectonic](https://tectonic-typesetting.github.io/) installed, run from the repository root:

```sh
(cd paper && tectonic hypergraph-mincut-cut-queries.tex)
```

The bibliography is included as `paper/hypergraph-mincut-cut-queries.bbl`; no BibTeX step is needed.

## Verify

Run on Linux with [uv](https://docs.astral.sh/uv/) installed. The runner uses Python 3.12, fixed seeds, and CPU only.

```sh
bash verify/run_all.sh        # quick checks, also used in CI
bash verify/run_all.sh --full # expanded audit replay
```

`verify/54/` checks the finite-rank proof components and a scaled-down good-scale pipeline. `verify/55/` checks the unrestricted-rank components. Most checks use exact rational arithmetic; the multilevel regret check uses 60-digit arithmetic and the scale check uses floating point. `--full` extends Audit 54 to more seeds and larger cases. Neither mode measures the asymptotic query bounds.

## Companion work

The cut certificates paper preserves all cuts below a threshold given a positive weight floor. This paper instead finds one optimal or near-optimal shore without a weight floor. The spanning trees paper is related work on graph and circuit complexity.

- [hypergraph-cut-certificates v1.1.0](https://github.com/chrisblaschke/hypergraph-cut-certificates) · [DOI: 10.5281/zenodo.24732319](https://doi.org/10.5281/zenodo.24732319)
- [expander-spanning-trees v2.0](https://github.com/chrisblaschke/expander-spanning-trees) · [DOI: 10.5281/zenodo.23959688](https://doi.org/10.5281/zenodo.23959688)

Project hub: TODO (public URL).

## License and citation

[MIT](LICENSE) for the verification code; [CC BY 4.0](paper/LICENSE) for the paper. See [CITATION.cff](CITATION.cff). The release date and DOI are not assigned yet.
