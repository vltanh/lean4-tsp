# Finite checks for the cycle-length dichotomy

Run from this directory with Python 3.10 or later and assertions enabled. The programs use the standard library.

```sh
python3 verify_cycles.py
python3 verify_matching.py
python3 verify_base.py
```

## What the programs verify

- [verify_cycles.py](verify_cycles.py) enumerates spanning paths and disjoint path pairs in the graphs of Lemma C.1. It checks the terminal paths of the three-terminal replacements, the marked edges used in extensions and the local connectivity conditions. It then constructs 112 examples from the complete graph on four vertices and the Petersen graph with 14 lengths and four choices of square padding. Each example is checked for order, induced cycles, perfect matching, disjoint shores and rank of the cut equations by sign propagation.
- [verify_matching.py](verify_matching.py) repeats the Lemma C.1 computation independently. It reads literal edge lists and enumerates choices of deleted cycle edges. It imports neither the generator nor the path counter.
- [verify_base.py](verify_base.py) checks both forbidden-edge hosts of Lemma F.2. It compares minimum path-cover numbers for the 3- and 4-vertex splits of all loopless labeled digraphs on two through four vertices and checks the two cubic skeletons on all admissible inputs with designated source and sink on two through five vertices.

The first two programs must agree on the following counts. In the final three columns the two paths together cover every vertex.

| Order | ab | ac | ad | bc | bd | cd | ab and cd | ac and bd | ad and bc |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 0 | 3 | 1 | 1 | 3 | 0 | 15 | 0 | 0 |
| 30 | 0 | 7 | 7 | 3 | 7 | 0 | 15 | 0 | 0 |

Deleting vertex zero in the hosts of orders 14 and 70 gives 6 and 2,560 spanning paths between the ordinary terminals, respectively. Neither host permits a spanning path from the forbidden terminal to an ordinary terminal after deletion.

## Constructing an example

[construction.py](construction.py) implements the transformation of Theorem 1.1. Supply a simple 3-connected cubic graph on consecutive integers starting at zero, together with a perfect matching. The function assumes these input conditions. The last argument below specifies the required fractional cycle length.

```python
from itertools import combinations
from construction import edges_of, transform

cycles, matching, pairs = transform(
    4, list(combinations(range(4), 2)), [(0, 1), (2, 3)], 6
)
fractional = [e for cycle in cycles for e in edges_of(cycle)]
assert len(cycles) == 24 and len(matching) == 72
assert len(fractional) == 144
```

An entry `((a, b), (c, d))` of `pairs` identifies a tight cut on four vertices. The two indicated fractional edges have values summing to one. Passing `padding=p` inserts a chain of $p$ squares in each designated three-terminal block as in Appendix D.

These checks cover the finite data and sample instances. The arguments for arbitrary order and length are in the [paper](../main.pdf). The checks do not reproduce the published path-cover hardness theorem or the optional order-34 enumeration.
