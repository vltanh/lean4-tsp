# How far the rounding arguments reach

The [general note](general/general.pdf) proposes a bound of $3/2-5.03\cdot10^{-18}$ without instance restrictions, using upstream estimates from Song's preprint. The numerical proof integrates only up to cut excess $1.98\cdot10^{-9}$. Even the maximum possible contribution from that interval is less than $5\cdot10^{-10}$. Section 7 gives two tests at excess $1/2$. A universal estimate strong enough for 1.49 remains open.

The [manuscript](main.pdf) gives proposed guarantees relative to the cost of the supplied subtour point. To obtain an LP gap bound on a metric, we can apply the relevant guarantee to an optimum.

- **1.48862** applies when every entry belongs to $\{0,1/2,1\}$. Every tight cut then has exactly four labels after splitting unit edges.
- **1.49** allows arbitrary rational entries subject to a cut condition. Whenever a cut with at least two cities on each side has value below three, its value must be two and its crossing entries must be half-integral. In particular, the degrees in the support graph can be unbounded. Section 10 gives a [54-city example](checks/quarters.py) with a unique optimal solution using quarters and arbitrarily large extensions.
- **1.49** also applies to [third-integral cycle cuts and certain core expansions](thirds.tex). Section 11 uses a distribution of signed corrections on triples. The theorem requires a particular decomposition, which is available in the nine-city example below and in an [eleven-city example](checks/thirds_examples.py).
- **10/9** applies to [Pritchard's Fibonacci extreme points](fibonacci.tex) with no bound on the denominator. Section 12 reduces the infinite family to eight lists of tours on at most sixteen cities. The factor is sharp across this family.
- **1.49** applies after [contracting disjoint unit paths](paths.tex) given either of two distributions on the contracted point. With an exact Hamiltonian cycle law, the probability of using different ends of each path must be at least $4/53$. At $1/2$ the factor improves to **7/5**. With tours dominated by 1.05 times the contracted point, the probability of odd multiplicity at both ends must be at least $1/4$.
- **1.49** holds under either [cut assignment test](near.tex) of Section 14. For example, if the cuts below 2.50 are noncrossing, form their inclusion tree. It suffices that the total mass between each two incident branches at each internal node is at most 0.15. The depth, denominators and proximity of cut values to two are unrestricted.
- **1.49** is preserved when [expanding blocks](blocks.tex) that meet the local bounds of Section 15. For example, each city may send at most 0.02 outside, each internal edge may have weight at most 0.05 and all internal cuts with at least two cities per side must have weight at least 3.5. This row also preserves 1.48862.
- **1.49** is preserved on expanding [unit paths with flexible endpoints](ends.tex). In a bundle between two contracted vertices, require each path end to receive between 25.5% and 74.5% of the total weight. The opposite ends can be correlated arbitrarily. For given endpoint tables the exact test on each fixed tour also handles some more uneven splits.

## What remains for general metric TSP

Proposition 13.3 gives one sufficient target. Fix any positive threshold, for example $1/100$. It suffices to round **every supplied feasible point** whose entries are all strictly between zero and the threshold and whose proper cuts all exceed two. A reduction by copying cities, perturbing and projecting transfers this guarantee to arbitrary points with no loss. The smaller class still has cuts arbitrarily close to two. A theorem requiring an optimal point in that class would not suffice since the perturbation need not preserve optimality.

One sufficient route through [Section 16](shared.tex) would find a short spanning-tree distribution with mean $(1-1/n)x$ for every point in the reduced class. For each tree we need a nonnegative vector covering every cut crossed by the tree an odd number of times. The mean vector must be at most $(0.49+1/n)x$. Given the list, the best shared correction is computable by linear programming. Finding a suitable list in polynomial time is unresolved.

The tree distribution matters. Uniform random stars on an even number $n>100$ of cities have the right marginals for the uniform point, but every degree is odd. Summing singleton inequalities forces correction mass at least $n/2$. Another obstacle is counting the same correction repeatedly. On a cycle of blocks joined to a prism, charging each odd cut separately fails at 1.49 even though a shared correction on those trees gives 6/5. These are limitations of particular methods.

A smallest counterexample to coordinatewise 1.49 can have neither a proper block meeting the Section 15 tests nor a collection of unit paths meeting the bundle condition of Section 17 with at least three vertices left after contraction. The smaller instance would suffice in either case. A reduced point obtained by expanding cities can have many such blocks, but contracting them can simply return the original problem.

Theorems 13.1 and 13.2 place no restrictions on cut sizes or denominators. Their hypotheses can fail. Splitting every city into two and dividing each old edge equally among the four possible pairs of ends gives a feasible point. Contracting the unit edges recovers any starting point, including the six-city example of gap $10/9>1.05$. On that example neither required distribution exists on the contracted point. This concerns the hypotheses for a supplied point. It does not rule out a different optimum or a different rounding argument.

The cut condition in Theorem 1.2 has two roles. A cut of value at least three can be covered by assigning at least $x_e/3$ to the parity correction on each edge. At a proper tight cut, four half labels permit the pair choices that coordinate the two sides. Section 11 handles both types of exceptions simultaneously in its class. Its correction gives at least $3x_e/8$ on each edge, enough for cuts of value at least $8/3$. Cuts crossing several blocks are handled by a separate argument in Section 11.5. This allows arbitrary rational core weights under the local probability conditions on the supplied cycles.

For Pritchard's points there are cuts of value $2+2/F_t$, where $F_t$ is a Fibonacci number. Covering every nontight cut solely by a fixed lower bound $\lambda x_e$ would require $\lambda\ge 1/(2+2/F_t)$. When $F_t>49$ this exceeds $0.49$. With initial marginals $x$, this exceeds the entire expected correction budget on each edge. The limitation applies to this proof strategy. The tour lists show that the family itself admits a much stronger bound.

The following metric also shows why changing the LP solution alone can cost too much. The [exact check](checks/scope.py) uses only integer and rational arithmetic.

## Nine cities

Use vertices 0 through 8. Write 06 for the undirected edge between 0 and 6. Set

| Set | Edges or vertices |
| --- | --- |
| $U$ | 06, 07, 14, 28, 35 |
| $A$ | 12, 13, 17, 46, 56, 68 |
| $B$ | 27, 38, 45 |
| $S$ | vertices 1, 3, 4, 5 |

Let $H=U\cup A\cup B$. On the complete graph set

$$
c_e=5+\mathbf 1_{e\notin H}+\mathbf 1_{e\in\delta S}-\mathbf 1_{e\in U}.
$$

All off-diagonal costs are between 4 and 7, so the strict triangle inequalities hold. Take $x$ to be 1 on $U$, $1/3$ on $A$, $2/3$ on $B$ and zero elsewhere. The checker verifies the degrees and all 255 nontrivial cuts up to complementation. The proper cut of $S$ is tight and has four entries of $1/3$ and one entry of $2/3$ across it. There are twelve cuts of value $8/3$. This optimum violates both conditions of Theorem 1.2 but satisfies Theorem 11.1. Start with a triangle on the blocks $067,28,1345$. Expand these to the paths $(6,0,7)$, $(2,8)$ and $(14,35)$, then split the two remaining pairs.

## Why the optimum is unique

Any feasible $z$ has total mass 9, all entries at most 1 by the two-vertex cuts, and $z(\delta S)\ge 2$. Hence

$$
c\cdot z=45+z(E\setminus H)+z(\delta S)-z(U)\ge 45+2-5=42.
$$

The point $x$ attains 42. Equality forces all entries outside $H$ to vanish, all entries on $U$ to be 1, and the cut of $S$ to be tight. Put $t=z_{12}$. The degree equations successively at 2, 7, 1, 3, 8 and 6, followed by 4 and 5, give

$$
z_{17}=z_{46}=z_{56}=t,\qquad z_{27}=z_{45}=1-t,
$$

$$
z_{13}=z_{68}=1-2t,\qquad z_{38}=2t.
$$

The cut of $S$ now has value $6t$, forcing $t=1/3$. This proves uniqueness. In particular $x$ cannot be an average of feasible half-integral points, since every term of positive weight would have to be optimal.

## The cost of switching solutions

Costs are integral, so the objective of a half-integral point is a multiple of $1/2$. The best such objective is at least $42.5$ by uniqueness. Equality is attained by putting 1 on $U$, half on 13, 17, 25, 27, 38, 45, 46, 68 and zero elsewhere. The checker verifies all cuts for this point too.

The bound obtained by substituting the cheapest half-integral point is $1.48862\cdot42.5=63.26635$. The desired general guarantee here is $1.49\cdot42=62.58$. The substitution alone therefore does not prove the desired guarantee. The actual tour 0–6–1–4–5–3–8–2–7–0 costs 43, which is optimal by integrality and uniqueness of the fractional optimum. This instance only rules out that transfer argument. It easily satisfies the proposed general bound.
