# Density and Extremal Bounds for Zeros of Graph Polynomials

[Read the research draft](paper/graph-zeros.pdf) · [LaTeX source](paper/graph-zeros.tex) · [Verification script](code/verify.py) · Archived at [10.5281/zenodo.25138612](https://doi.org/10.5281/zenodo.25138612)

Two polynomials count vertex sets of a graph. The **acyclic polynomial** counts sets that induce a forest. The **general position polynomial** counts sets in which no three vertices lie on a common shortest path. This note studies where their zeros lie.

## Results

- **Density for trees.** The general position roots of trees of maximum degree three are dense in the complex plane, and their real roots have closure (−∞, 0]. This addresses the question of Rather on locating these zeros.
- **Density for acyclic roots.** The same holds for acyclic roots of connected graphs of diameter two. Z. He proved this independently ([10.5281/zenodo.25030502](https://doi.org/10.5281/zenodo.25030502)), answering Question 3.6 of Barton, Brown and Pike, with the same joins of cliques. The sector lemma here recovers it with an explicit error term.
- **Sharp inner radius.** For any family on n elements that is closed under subsets and contains every pair, no root lies inside the disk of radius C(n,2)^(−1/2). A root reaches the circle exactly when there are no admissible triples.
- **Effect of triples.** The relative distance to that disk is 2a₃/(n(n−1)²) + O(τ^(4/3)), where a₃ counts admissible triples.
- **Every root located.** For the comb and join constructions, every root is accounted for, along with the exact number of real roots.
- **Farthest root over trees.** Among trees on n ≥ 9 vertices, the double comet with two leaves at each end uniquely maximizes the largest general position root modulus, which grows like (1 + 1/√2)n.

## Checking the computations

The only computer step in the proofs is the finite comparison of trees with 4 to 10 vertices. `code/verify.py` uses only the Python standard library and exact integer arithmetic.

~~~sh
python3 -I code/verify.py              # about 1 second
python3 -I code/verify.py --extended   # about 2 minutes, needs numpy
~~~

The default run checks all 198 trees on 4 to 10 vertices against Theorem 6. It also checks formula (1) on 24 joins by testing every one of 150,240 vertex subsets, and formula (2) on 59 combs. The extended run compares every tree through 16 vertices. Outputs from both runs are in `code/`, and `SHA256SUMS` lists checksums of every file.

`code/make_figdata.py` recomputes the zeros in Figures 1 and 2 with mpmath and rewrites `paper/figures/`.

## Status

This is a research draft prepared with AI assistance. Independent review is pending.
