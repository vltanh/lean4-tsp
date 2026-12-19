# Two-factor perturbations for half-integral metric TSP

Research draft dated December 18, 2026. See main.pdf or main.tex.

## Claim and limitations

Theorem 1.1 proposes a coordinatewise tour bound of 149/100 for every feasible half-integral subtour solution of the symmetric metric TSP. It applies at every order with arbitrary nesting of tight cuts. It is an existence proof. The sampling in the proof is internal to the construction, with no probability law on input instances. The draft has not been independently peer reviewed or checked in Lean. No claim of priority is made.

The targets 7/5 and 4/3 are open in this work. Section 8 isolates a limitation of a specific proof technique. Proposition 8.2 gives the exact price 4/3 + 2f/3 for one correction problem with a uniform floor f under the specified law. This is not a lower bound on the TSP integrality gap.

## Reading and auditing

1. Sections 1 and 2 reduce the problem to expected reductions on labelled edges and cover every tight cut by a local hierarchy.
2. Sections 3 and 4 put a random 2-factor into the tree marginals. The prescription at the exterior uses only the distribution of the incoming choices. The random samples at different nodes must remain independent.
3. Section 5 specifies which reductions are assigned, including the three different probabilities for runs of cycle nodes. A prescribed pair that includes an incoming edge has odd probability one half at a terminal.
4. Sections 6 and 7 check the payments. Reductions used to compute later obligations are the original preliminary reductions. The final edge values may be negative. Section 7.1 uses independence for a companion edge only. In the type D case with at least two type D neighbors the rational slack is 1/108000.
5. Section 8 distinguishes limitations of a fractional certificate from limitations of actual tours.

## Reproduce

Use Bash, Python 3.10 or later, and a TeX Live installation providing pdflatex, amsart, amssymb, lmodern, mathtools, microtype, needspace, booktabs and hyperref. The PDF build uses pdftotext from Poppler. No third-party Python packages are required.

```bash
bash build.sh
bash test.sh
```

The check programs do not depend on a numerical LP solver. The accompanying text files in checks/ are expected outputs. Each diagnostic checks only the properties described below.

- check.py uses rational arithmetic for the spectral envelopes, the K4 enumeration, 1,763 terminal cases, pointwise payment bounds and the repeated cycle calculation.
- hierarchy.py enumerates all four-regular loopless multigraphs on labelled vertices at orders 3 through 7 that pass the connectivity test. Multiplicity above two is impossible at these orders by the cut of the two endpoints. It computes all tight sets on the side away from vertex 0 and checks the representation by uncrossed sets and intervals.
- outcomes.py explicitly constructs small hierarchies of degree pieces based on K5 and chains. It enumerates local trees and coins, checks connectivity and expected edge bounds and evaluates every odd tight cut on each outcome. Non-tight cuts are checked by the size bound and the correction floor.
- wheel.py gives two additional examples based on the octahedral graph. For each adjacent pair of rim vertices, the 2-factor consists of that pair with the exterior vertex as a triangle and the opposite pair with the centre as another triangle. A uniformly sampled pair gives half marginals. The prescribed pairs are opposite at the centre and exterior, and group the spoke with the exterior edge at each rim vertex. Conditional on this factor, the inner triangle must be spanned by two tree edges. Use a uniform tree of that triangle. After its contraction, choose a uniform tree on the three remaining vertices and choose labels uniformly in each selected bundle. This is a limiting product-weight tree law, obtained by giving the inner triangle diverging weights and each remaining edge the reciprocal of its bundle size. The tests check its conditional marginals and then the joint certificate.
- obstruction.py reconstructs the eight-city instance, verifies the cut data and recomputes the exact parity distribution and the price formula on representative floors.

The scripts are supplementary checks. The proof of the general assertion is the argument in the manuscript.
