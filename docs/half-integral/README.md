# Two-factor perturbations for half-integral metric TSP

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Nine-city example](scope.md) · [Exact checks](checks/)

**Question.** Can one round every half-integral subtour point below 1.49, even with arbitrary nesting of tight cuts?

**Proposed answer.** For a supplied feasible point $x$ with entries in $\{0,1/2,1\}$, Theorem 1.1 constructs a polynomial-size distribution of connected spanning even multigraphs with expected multiplicities at most $1.48996x$. Choosing a cheapest member and shortcutting gives a deterministic polynomial-time rounding guarantee for rational metric costs.

The manuscript is a research draft. The general proof awaits independent review and has no Lean formalization. The scripts check constants and examples. They do not implement the full polynomial-time algorithm.

## What changed

| Result | Factor | Scope |
| --- | ---: | --- |
| [Klein and Taziki, Theorem 1](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2025.21) | 1.49776 | Expected cost of maximum-entropy rounding on a half-integral optimum |
| [Original draft](https://github.com/vltanh/lean4-tsp/blob/c4be6a59e2ea477835ef31b981498238994b6953/docs/half-integral/main.pdf) | 1.49000 | Existence of a distribution for every feasible half-integral point |
| Current draft | 1.48996 | Same class, with a deterministic construction of the distribution |

The factor decreases by 0.00004 from the first draft. The main new argument is constructive. It computes local tree laws with exact rational marginals, then preserves the expected cost certificate separately on every label while shrinking the list of outcomes. The running-time proof makes no practical performance claim.

The result gives an integrality-gap bound when there is a half-integral optimum. It leaves the 1.49 question for arbitrary fractional optima open. The [nine-city metric](scope.md) has LP value 42 and best half-integral value 42.5. Even the small margin below 1.49 is insufficient to justify switching to that point.

## Reading the proof

| Sections | What to check |
| --- | --- |
| 1–2 | Doubling the entries gives a four-regular multigraph. Every tight cut is represented by a node or an interval of a chain. |
| 3–4 | A random 2-factor changes conditional tree marginals. The exterior pairing depends on the laws of earlier choices. Realized choices stay independent across nodes. |
| 5–7 | The preliminary reductions determine all later obligations. The two smallest cycle margins are $1/100000$, and the smallest terminal capacity margin is $1/50000$. |
| 8 | Work on the smallest face of the tree polytope containing the target. Correct the approximate law by a small residual mixture. Retain at most $|E(G)|+1$ prefixes before decomposing parity corrections into joins. |
| 9–10 | An eight-city example limits the chosen correction with a uniform floor. It supplies no lower bound on the general integrality gap. |

## Reproduce

Use Python 3.10 or newer, Bash and diff. The Python scripts use only the standard library. Building the PDF separately requires TeX Live with pdfLaTeX, the AMS classes and fonts, Latin Modern, mathtools, booktabs, needspace, microtype and hyperref. From this directory run

```sh
bash test.sh
bash build.sh
```

Each check compares its output with the corresponding text file under [checks](checks/).

- [Constants](checks/check.py) checks the spectral errors, the 16 trees of the four-vertex clique, 1,763 terminal cases and the cycle inequalities with exact fractions.
- [Hierarchy](checks/hierarchy.py) enumerates all 46,505 labelled four-regular, four-edge-connected loopless multigraphs of orders 3 through 7. It checks the representation of all tight cuts.
- [Outcomes](checks/outcomes.py) enumerates five small hierarchies, testing connectivity, marginal probabilities, reductions and odd tight cuts.
- [Octahedron](checks/wheel.py) tests two more hierarchies and a nonzero marginal repair on the face containing 24 of the 45 spanning trees. It uses explicit enumeration and perturbed weights to test the repair step.
- [Obstruction](checks/obstruction.py) checks all 384 outcomes on the eight-city example of Section 9.
- [Construction](checks/construction.py) compresses 840 outcomes to 13 and packs joins to produce 92 distinct labelled tours on seven cities. It checks all 14 edge bounds. Enumeration substitutes for the general probability and join oracles in this small test.
- [Scope](checks/scope.py) checks both feasible witnesses, uniqueness and the optimal tour in the nine-city example.
