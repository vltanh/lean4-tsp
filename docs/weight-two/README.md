# Weight-two TSP with few odd frequencies

[Manuscript](main.pdf) · [AMS source](main.tex) · [Novelty review](novelty.md) · [References](references.tex) · [Checks](checks/validation.txt)

Take a two-column table with distinct rows and each value occurring four times in its column. Assume its graph of pairs is connected. An Euler circuit orders the rows so each step changes one field, including wraparound. Delete one row. Cutting the circuit gives an optimal open order. **Can some order still achieve one change per step cyclically?** The paper proves NP-completeness even with the original circuit supplied. Figure 2 gives two tables with identical frequencies and different answers.

## Results

For a connected support graph with $2k>0$ odd degrees, Euler trails give at most $k$ cyclic breaks and $k-1$ linear breaks. A break is a transition between disjoint pairs. The two lower bounds below have different scales.

- For every fixed $k$, distinguishing zero from the full Euler loss is NP-hard for cycles, and for open orders when $k\ge2$. This holds at any fixed minimum girth with only two degrees allowed, one odd and one even of size at least four. For $k=1$ this is a single additive break.
- With unrestricted $k$, a separate reduction gives a linear gap on connected bipartite supports with arbitrarily large fixed minimum girth. For a fixed finite set of allowed positive frequencies, both orders are easy if all are even or all are at most two. Every other set admits this gap.
- The paper also addresses Munaro’s approximation question for feedback vertex set in line graphs of cubic bipartite graphs. It gives NP-hardness below $1+1/12768$ and a polynomial $6/5$ approximation. The gap between those bounds is open.

## Reading guide

Each proof sketch links to the detailed proof and the proof headings link back to the statements.

| Topic | Main text | Full argument |
| --- | --- | --- |
| Additive bounds, row deletion and the exact algorithm | [Few odd degrees](sections/parity.tex) | [Ends of trails, small cuts and chains](appendices/parity.tex) |
| Frequency classification | [Relative gap](sections/frequency.tex) | [Directed paths and alternating choices](appendices/frequency.tex) |
| Exact path counts and feedback vertex set | [Cubic graphs](sections/cubic.tex) | [Directed construction](appendices/frequency.tex) and [subcubic transfer](appendices/transfer.tex) |
| Polynomial approximation | [Cubic graphs](sections/cubic.tex) | [Matching, Hall’s theorem and girth](appendices/algorithm.tex) |
| Supplied subtour points and compression | [Applications](sections/applications.tex) | [Optimal faces](appendices/relaxation.tex) and [runs, blocks and probes](appendices/compression.tex) |

The reductions are independent of the Lean library on the main branch. The [companion paper](https://github.com/vltanh/lean4-tsp/pull/2) overlaps on the directed source normalization and one triangle case. The present manuscript contains its own proofs. The new results have no Lean formalization in this PR.

## Reproduction

Run these commands from this directory. The LaTeX build uses a standard full TeX Live installation, with TikZ sources in [figures](figures/). The checks use Python 3.12 and NetworkX 3.7.

```sh
latexmk -pdf main.tex
python3 -m pip install -r checks/requirements.txt
sh checks/run.sh
```

Alternatively, run `pdflatex -halt-on-error main.tex` three times. [Recorded output](checks/validation.txt) includes the environment. Matching choices may vary.

- [test_parity.py](checks/test_parity.py) builds the formula graphs for girth bound four, checks degrees, connectivity and regular completions, and checks whether assignment subgraphs are even and connected. It does not decide arbitrary orders on those graphs.
- [ordering.py](checks/ordering.py) returns exact edge orders by shortening chains and expanding a subset-DP solution. It targets the parameterized case. The reduced problem is exponential.
- [test_structural.py](checks/test_structural.py) checks both types of order against unreduced exact computations, both local switch traversals and LP feasibility by global minimum cut.
- [gadgets.py](checks/gadgets.py) and [test_transfer.py](checks/test_transfer.py) exercise the 38-vertex construction, including local forest enumeration and 111 subcubic graph atlas inputs.
- [paths.py](checks/paths.py) implements the cubic bipartite algorithm. [test_paths.py](checks/test_paths.py) and [test_girth.py](checks/test_girth.py) check its outputs, including small Hall obstructions and girths six, eight and ten. Trials can repeat isomorphic graphs.

For a small example, run the following in [checks](checks/). The two large cycles meet the connecting edge at odd vertices. The solver works on nine edges after shortening.

```python
import networkx as nx
from ordering import optimal_order, breaks

H = nx.disjoint_union(nx.cycle_graph(200), nx.cycle_graph(300))
H.add_edge(0, 200)
for cyclic in (False, True):
    order = optimal_order(H, cyclic=cyclic)
    print(len(order), breaks(order, cyclic))  # 501 edges, then 0 or 1 break
```

The finite checks supplement the mathematical arguments. They are neither a proof of the universal claims nor an external review.
