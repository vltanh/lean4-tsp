# Rounding subtour points for metric TSP

[Manuscript](main.pdf) · [Main proof](main.tex) · [Fractional extension](fractional.tex) · [Thirds](thirds.tex) · [Fibonacci family](fibonacci.tex) · [Unit paths and general reduction](paths.tex) · [Near-tight cuts](near.tex) · [Blocks](blocks.tex) · [Shared corrections](shared.tex) · [Path endpoints](ends.tex) · [Scope](scope.md) · [Exact checks](checks/)

## General metric TSP

The [research note](general/general.pdf) proposes an expected approximation factor and subtour gap bound of $3/2-5.03\cdot10^{-18}$ for **all symmetric metric instances**. The previous draft gave $3/2-2.96\cdot10^{-18}$. The gain in the factor is only $2.07\cdot10^{-18}$. The proof uses probability estimates from [Song, arXiv:2609.34600v1](https://arxiv.org/abs/2609.34600v1), which gives an explicit saving of approximately $2.7862108\cdot10^{-18}$. **The general factor 1.49 remains open.**

The note expresses the saving as an integral of unused capacity in an odd-cut packing. It charges each child of a degree cut at its cheapest eligible edge, then bounds the combined cost by checking every subset of siblings. The proof retains the previous conditional repair of polygon cuts. Section 7 gives a separate sufficient condition for 1.49 using all cuts of mass below 2.5. It also shows why treating their odd probabilities separately can fail.

[Proof source](general/general.tex) · [Exact arithmetic](general/verify.py) · [Expected output](general/verify.txt). The script checks the new numerical inequalities and the integral, then compares 32 signed cofactors with enumeration of 3,125 trees. Independent review is needed for the probability inputs, the use of the hierarchy in Section 3, and the cost argument in Section 5. These checks do not certify the mathematical proof.

## Stronger bounds for restricted points

**Question.** How far below 1.5 can we round a supplied subtour point when tight cuts can nest arbitrarily?

**Proposed answers.** The draft constructs a polynomial-size distribution of connected spanning even multigraphs with expected edge multiplicities bounded coordinatewise by $\rho x$. For rational metric costs, choosing a cheapest member and shortcutting gives a deterministic polynomial-time guarantee of $\rho$ times the cost of the supplied point.

| Result | Factor | Hypothesis on the supplied point |
| --- | ---: | --- |
| Theorem 1.1 | **1.48862** | Every entry is 0, 1/2 or 1. |
| Theorem 1.2 | **1.49** | Every cut with at least two cities on each side has value at least three or has value two with half-integral crossing entries. All entries are rational. |
| Theorem 11.1 | **1.49** | Third-integral cycle cuts of arbitrary depth, or expansions of a core with a supplied Hamiltonian cycle distribution satisfying the local probability bounds in Section 11. |
| Theorem 12.1 | **10/9** | Pritchard's Fibonacci extreme points of every order in the family. The ratio is sharp at six cities. |
| Theorem 13.1 | **1.49** or **7/5** | Contract unit paths. Supply a Hamiltonian cycle distribution with the contracted marginals that uses different ends of each path with probability at least 4/53 or 1/2, respectively. |
| Theorem 13.2 | **1.49** | Supply connected even tours on the contracted point with edge means at most 1.05 times its entries. At each path the two incident groups must both be odd with probability at least 1/4. |
| Theorem 14.2 and Corollary 14.4 | **1.49** | Small cuts can be arbitrarily close to two. The mass shared by listed cuts must meet one of the two assignment tests. No contracted tour distribution is needed. |
| Theorem 15.1 | **1.49** | Expand blocks satisfying internal cut, edge and external degree bounds. A quotient tour distribution with factor 1.49 suffices. Three rows also preserve 1.48862. |
| Theorem 17.1 and Corollary 17.2 | **1.49** | Expand unit paths over a 1.49 distribution on the quotient. Test individual paths and pairs for each tour. It suffices that in every bundle each end receives 25.5% to 74.5% of its weight. |

These results await independent review. The repository contains the proof and finite checks. A Lean formalization and a full implementation of the rounding algorithm remain open.

## Comparison and scope

[Klein and Taziki, Theorem 1](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2025.21) prove 1.49776 in expectation given a half-integral optimum. Our [original existence draft](https://github.com/vltanh/lean4-tsp/blob/c4be6a59e2ea477835ef31b981498238994b6953/docs/half-integral/main.pdf) proposed 1.49. The [first constructive version](https://github.com/vltanh/lean4-tsp/blob/fbd9a3a0cf6289275a2f3aae7819f71418944878/docs/half-integral/main.pdf) proposed 1.48996. Theorem 1.1 lowers the latter by 0.00134 and the published benchmark by 0.00914. The proof uses a different sampling distribution, improves the parity estimate at adjacent terminals and accounts for overlapping payments between successive cycle nodes.

Every half-integral point satisfies Theorem 1.2 because its cuts have integer values. The larger class also includes a 54-city strict metric whose unique LP optimum uses quarters. Subdividing unit edges gives examples of arbitrarily large order. Uniqueness rules out obtaining these points by mixing feasible half-integral points.

Theorem 11.1 allows both cuts of value $8/3$ and tight cuts crossed by thirds in the same point. It applies directly to the [nine-city metric](scope.md), where switching to a half-integral point loses too much. Theorem 12.1 allows arbitrarily large denominators and cuts approaching two from above in a specific family.

Theorems 13.1–13.2 allow arbitrary rational entries, tight cuts with any crossing weights and cuts approaching two. They use information about tours on the contracted point. Proposition 13.3 shows why this remains a restriction. Every subtour point can reappear after unit edges are contracted.

Section 14 controls the total weight shared by cuts, including hierarchies of arbitrary depth. Section 15 handles examples with quadratically many crossing cuts near two. Section 17 gives an exact polynomial test for coupling individual endpoint choices on a fixed quotient tour. It permits arbitrary correlations within a bundle and covers a different class from Section 13.

**Why the correction matters.** Theorems 16.1 and 16.2 compare two optimizations on identical trees. Charging each odd cut separately can miss 1.49 even when one shared correction achieves 1.475 on the first family and 6/5 on the second. On the second family no tour distribution is dominated by $1.05x$. Neither separation gives a bound for arbitrary points.

**A sufficient target for general metric TSP** is rounding every supplied rational subtour point with all entries strictly between zero and a fixed positive threshold and all proper cuts strictly above two. Proposition 13.3 proves this by replacing each city by a block, perturbing and projecting. The reduction preserves the exact approximation factor. The supplied point on the larger instance need not be optimal.

An LP gap bound follows when the supplied point is optimal. Finding a qualifying optimum is a separate problem. **The general 1.49 question remains open.**

## Reading the proof

| Sections | What to check |
| --- | --- |
| 1–2 | Doubling a half-integral point gives a four-regular multigraph. Every tight cut is represented by a node or an interval of a chain. |
| 3–4 | A random 2-factor changes conditional tree marginals. The exterior pairing depends only on earlier probability laws. |
| 5–7 | Preliminary reductions determine all later obligations. The smallest cycle margin is $3/100000$. The smallest terminal capacity margin is $39/200000$. |
| 8 | Compute rational tree laws, repair the marginals and preserve all edge expectations while compressing the support. |
| 9–10 | Extend the 2-factor and parity estimates to arbitrary support degrees. Allocate corrections by edge mass. Verify the example with quarters. |
| 11 | Preserve four truncated means of signed corrections through nested paths. Verify the local bounds with rational certificates. |
| 12 | Replace the tail of a Fibonacci point by a single edge and interpolate between two finite lists of tours. |
| 13 | Control cuts crossing two paths by using the probability that the cycle enters and leaves at different ends. Project distributions on expanded instances back to arbitrary subtour points. |
| 14 | Check the weighted cut assignments and the covariance estimate for sums of parity indicators. |
| 15 | Construct the internal tree marginals, control the local odd cuts, and reverse the splits used to remove excess degree on the quotient. |
| 16 | Compare separate and shared corrections on the same laws. Check the cycle generating function and the tree construction on a cycle joined to a prism. |
| 17 | Encode endpoint choices by joins. The only nontrivial cut tests for the fixed tables at 1.49 come from a single path or two paths. |
| 18–19 | An eight-city example limits the chosen correction with a uniform floor. The last section summarizes the checks. |

## Reproduce

Use Python 3.10 or newer, Bash and diff. The 21 checks use only the Python standard library. Building the PDF separately requires TeX Live with pdfLaTeX, the AMS classes and fonts, Latin Modern, mathtools, booktabs, needspace, microtype and hyperref. From this directory run

```sh
bash test.sh
bash build.sh
bash general/build.sh
```

The first 20 checks compare their outputs with text files under [checks](checks/). The last compares the general bound calculation with [verify.txt](general/verify.txt).

- [Constants](checks/check.py) checks the spectral errors, the 16 trees of the four-vertex clique, 1,763 terminal cases and the cycle inequalities with exact fractions.
- [Hierarchy](checks/hierarchy.py) enumerates all 46,505 labelled four-regular, four-edge-connected loopless multigraphs of orders 3 through 7. It checks the representation of all tight cuts.
- [Outcomes](checks/outcomes.py) enumerates five small hierarchies, testing connectivity, marginal probabilities, reductions and odd tight cuts.
- [Octahedron](checks/wheel.py) tests two more hierarchies and a nonzero marginal repair on the face containing 24 of the 45 spanning trees. It uses explicit enumeration and perturbed weights to test the repair step.
- [Obstruction](checks/obstruction.py) checks all 384 outcomes on the eight-city example of Section 18.
- [Construction](checks/construction.py) compresses 840 outcomes to 13 and packs joins to produce 92 distinct labelled tours on seven cities. It checks all 14 edge bounds. Enumeration substitutes for the general probability and join oracles in this small test.
- [Scope](checks/scope.py) checks both feasible witnesses, uniqueness and the optimal tour in the nine-city example.
- [Fractional estimates](checks/fractional.py) checks the exponential bounds, Bernstein coefficients, quadratic maxima, all 41 vertices of the terminal allocation polytope and the weighted allocations in Section 9.
- [Quarters](checks/quarters.py) checks the 12-vertex base cuts, all 1,524 proper nonempty block subsets, the strict metric and a full-rank system on 87 support edges.
- [Thirds](checks/thirds.py) and [core labels](checks/thirds_core.py) verify 44 inequalities on 15,510 states using the integer coefficients in the two dual certificate files. Both proofs use exact arithmetic.
- [Examples with thirds](checks/thirds_examples.py) checks the nine- and eleven-city examples, including the ranks of their tight systems, their expansions and their cuts.
- [Fibonacci](checks/fibonacci.py) verifies the eight [tour lists](checks/fibonacci_tours.json), tests path replacement up to 400 cities and checks the sharp example. Section 12 proves the interpolation for every size.
- [Unit paths](checks/paths.py) checks all cuts under four correlated cycle laws, including both probability thresholds, and a prism example outside the convex hull of Hamiltonian cycles.
- [Reduction](checks/lift.py) projects two 16-city constructions and verifies feasibility and the complete set of proper tight cuts in each perturbed point.
- [Near-tight cuts](checks/near.py) verifies the constants in both tables, the variance correction and all 8,191 cuts up to complementation of a 14-city instance.
- [Blocks](checks/blocks.py) checks the four internal factors, the single-block case and the interval-cut examples.
- [Shared corrections](checks/shared.py) compares the generating function to enumeration on small graphs and checks the parity and cost estimates.
- [Cycle and prism](checks/wedge.py) verifies the finite prism laws, cycle breaking and formulas at three parameter choices. Large examples are checked via the formulas on their quotients.
- [Endpoint labels](checks/ends.py) compares the distance test to exhaustive auxiliary cuts on 1,000 triangle tables at each of five thresholds, and checks the pair obstruction and 64 correlated boundary cases.

The optional [coefficient search](checks/find_thirds.py) uses SciPy. To repeat it, run `python3 find_thirds.py` and `python3 find_thirds.py --core` from the checks directory. The proof requires only the supplied coefficients and the exact verifiers.
