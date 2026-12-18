# A cycle-length dichotomy for Hamiltonicity of half-integral subtour supports

A perfect matching in a cubic graph leaves a union of cycles. When all those cycles are squares, Boyd and Sebő showed how to find a Hamiltonian cycle. For every other fixed length $k\ge3$, Theorem 1.1 transforms any simple 3-connected cubic graph into a support with induced $k$-cycles, preserving the minimum number of nonedges in a cyclic order exactly. The specified half-integral solution is a vertex of the subtour polytope.

[Manuscript (PDF)](main.pdf) · [Main source](main.tex) · [Statements and proof sketches](sections/) · [Full proofs](appendices/) · [Figures](figures/) · [References](references.tex) · [Finite checks](checks/)

Theorem 1.2 separates Hamiltonian supports from those requiring a linear number of jumps. The two metrics charge one on support edges. On nonedges one charges two and the other uses shortest-path distance. The unique-optimum theorem changes the edge lengths and the positive threshold. In the mixed case the gap is linear in the number of vertices outside squares, which can be sublinear in the order of the graph.

## Reading the paper

Each linked proof sketch gives the page of the full argument. The number in the proof heading links back to its statement.

| Topic | Main text | Detailed argument |
| --- | --- | --- |
| Exact transfer and the dichotomy | [Introduction](sections/introduction.tex) | [Blocks](appendices/blocks.tex) and [gap calculation](appendices/hardness.tex) |
| Square switching and extreme points | [Squares and tight cuts](sections/squares.tex) | [Signed equations](appendices/squares.tex) |
| Traversals, including orders with jumps | [Transferring cyclic orders](sections/transfer.tex) | [Projection and connectivity](appendices/replacements.tex) |
| Gap on 3-connected cubic graphs | [From paths to a gap](sections/hardness.tex) | [Splitting](appendices/splitting.tex), [completion](appendices/completion.tex) and [normalization](appendices/hardness.tex) |
| Mixtures of squares and other cycles | [Exceptional vertices](sections/hardness.tex) | [Inserting squares](appendices/padding.tex) |
| Approximation, uniqueness and sparse coordinates | [Metric consequences](sections/metrics.tex) | [Bounds and edge lengths](appendices/metrics.tex) |

## Reproduction

Build from this directory with `latexmk -pdf main.tex` or run `pdflatex -halt-on-error main.tex` until cross-references settle. The bibliography and figure PDFs are included. To regenerate the diagrams, run `pdflatex pair.tex`, `pdflatex cuts.tex` and `pdflatex host.tex` in [figures/](figures/) with TikZ and the standalone class installed.

Run the [finite checks](checks/README.md) with Python 3.10 or later. They require only the standard library.

```sh
python3 checks/verify_cycles.py
python3 checks/verify_matching.py
python3 checks/verify_base.py
```

This paper has no Lean formalization yet. The [parity paper](../paper/) and its [Lean result map](../results.md) are separate.
