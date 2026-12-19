# Two-factor perturbations for metric TSP with tight cuts

[Manuscript](main.pdf) · [Main proof](main.tex) · [Fractional extension](fractional.tex) · [Thirds](thirds.tex) · [Fibonacci family](fibonacci.tex) · [Unit paths and general reduction](paths.tex) · [Scope](scope.md) · [Exact checks](checks/)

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

These results await independent review. The repository contains the proof and finite checks. A Lean formalization and a full implementation of the rounding algorithm remain open.

## Comparison and scope

[Klein and Taziki, Theorem 1](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2025.21) prove 1.49776 in expectation given a half-integral optimum. Our [original existence draft](https://github.com/vltanh/lean4-tsp/blob/c4be6a59e2ea477835ef31b981498238994b6953/docs/half-integral/main.pdf) proposed 1.49. The [first constructive version](https://github.com/vltanh/lean4-tsp/blob/fbd9a3a0cf6289275a2f3aae7819f71418944878/docs/half-integral/main.pdf) proposed 1.48996. Theorem 1.1 lowers the latter by 0.00134 and the published benchmark by 0.00914. The proof uses a different sampling distribution, improves the parity estimate at adjacent terminals and accounts for overlapping payments between successive cycle nodes.

Every half-integral point satisfies Theorem 1.2 because its cuts have integer values. The larger class also includes a 54-city strict metric whose unique LP optimum uses quarters. Subdividing unit edges gives examples of arbitrarily large order. Uniqueness rules out obtaining these points by mixing feasible half-integral points.

Theorem 11.1 allows both cuts of value $8/3$ and tight cuts crossed by thirds in the same point. It applies directly to the [nine-city metric](scope.md), where switching to a half-integral point loses too much. Theorem 12.1 allows arbitrarily large denominators and cuts approaching two from above in a specific family.

Theorems 13.1–13.2 allow arbitrary rational entries, tight cuts with any crossing weights and cuts approaching two. They use information about tours on the contracted point. Proposition 13.3 shows why this remains a restriction. Every subtour point can reappear after unit edges are contracted.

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
| 14–15 | An eight-city example limits the chosen correction with a uniform floor. The last section summarizes the checks. |

## Reproduce

Use Python 3.10 or newer, Bash and diff. The 15 checks use only the Python standard library. Building the PDF separately requires TeX Live with pdfLaTeX, the AMS classes and fonts, Latin Modern, mathtools, booktabs, needspace, microtype and hyperref. From this directory run

```sh
bash test.sh
bash build.sh
```

Each check compares its output with the corresponding text file under [checks](checks/).

- [Constants](checks/check.py) checks the spectral errors, the 16 trees of the four-vertex clique, 1,763 terminal cases and the cycle inequalities with exact fractions.
- [Hierarchy](checks/hierarchy.py) enumerates all 46,505 labelled four-regular, four-edge-connected loopless multigraphs of orders 3 through 7. It checks the representation of all tight cuts.
- [Outcomes](checks/outcomes.py) enumerates five small hierarchies, testing connectivity, marginal probabilities, reductions and odd tight cuts.
- [Octahedron](checks/wheel.py) tests two more hierarchies and a nonzero marginal repair on the face containing 24 of the 45 spanning trees. It uses explicit enumeration and perturbed weights to test the repair step.
- [Obstruction](checks/obstruction.py) checks all 384 outcomes on the eight-city example of Section 14.
- [Construction](checks/construction.py) compresses 840 outcomes to 13 and packs joins to produce 92 distinct labelled tours on seven cities. It checks all 14 edge bounds. Enumeration substitutes for the general probability and join oracles in this small test.
- [Scope](checks/scope.py) checks both feasible witnesses, uniqueness and the optimal tour in the nine-city example.
- [Fractional estimates](checks/fractional.py) checks the exponential bounds, Bernstein coefficients, quadratic maxima, all 41 vertices of the terminal allocation polytope and the weighted allocations in Section 9.
- [Quarters](checks/quarters.py) checks the 12-vertex base cuts, all 1,524 proper nonempty block subsets, the strict metric and a full-rank system on 87 support edges.
- [Thirds](checks/thirds.py) and [core labels](checks/thirds_core.py) verify 44 inequalities on 15,510 states using the integer coefficients in the two dual certificate files. Both proofs use exact arithmetic.
- [Examples with thirds](checks/thirds_examples.py) checks the nine- and eleven-city examples, including the ranks of their tight systems, their expansions and their cuts.
- [Fibonacci](checks/fibonacci.py) verifies the eight [tour lists](checks/fibonacci_tours.json), tests path replacement up to 400 cities and checks the sharp example. Section 12 proves the interpolation for every size.
- [Unit paths](checks/paths.py) checks all cuts under four correlated cycle laws, including both probability thresholds, and a prism example outside the convex hull of Hamiltonian cycles.
- [Reduction](checks/lift.py) projects two 16-city constructions and verifies feasibility and the complete set of proper tight cuts in each perturbed point.

The optional [coefficient search](checks/find_thirds.py) uses SciPy. To repeat it, run `python3 find_thirds.py` and `python3 find_thirds.py --core` from the checks directory. The proof requires only the supplied coefficients and the exact verifiers.
