# Product actions and Bernoulli shifts for discrete quantum groups

**Astra 6.3, Fable 5.2 and Lynx 2.1** (December 2026)

This repository contains the 44-page preprint, its LaTeX source and four Python programs.

## Summary

Does every discrete quantum group of Kac type with separable predual act strictly outerly on the hyperfinite $\mathrm{II}_1$ factor $R$? For an ordinary countable discrete group $\Gamma$, the Bernoulli shift gives such an action on

$$
R=\overline{\bigotimes}_{\Gamma\times\mathbb N} M_2(\mathbb C).
$$

The product construction of Vaes starts instead from an inner faithful representation of $C^u(G)$ into $R$, where $G$ is the compact dual. Already for ordinary groups this requires an embedding $\Gamma\to\mathcal U(R)$, which need not exist.

Continuing [On quantum group actions with hyperfinite fixed points](https://github.com/teobanica/048), we give a common matrix approximation criterion for the two constructions. We compare the maps induced on finite matrix algebras by successive unitaries. For product actions the outerness estimate comes from powers of a contraction. For Bernoulli shifts it comes from flips between disjoint sets of sites.

- **Crossed products.** For a countable group acting by automorphisms of a compact quantum group, we characterize existence of a strictly outer action of the dual of the crossed product by an equivariance condition.
- **Graph products.** The dual of a graph product acts strictly outerly on $R$ if and only if every vertex dual does. This holds for arbitrary countable graphs, even when the actions must preserve an increasing union of matrix algebras weakly dense in $R$.
- **Matched pairs.** We construct actions for duals of compact bicrossed products with two measurable cocycles. We obtain examples with nontrivial matching actions in both directions and no inner faithful representation into $R$.
- **An embedding problem.** We construct a countable subgroup $\Lambda\subset\mathcal U(R)$ and an automorphism $\theta$ of $\Lambda$ such that $\Lambda\rtimes_\theta\mathbb Z$ does not embed in $\mathcal U(R)$.
- **Cocycle twists.** Twisting the compact side by a measurable unitary 2-cocycle preserves the existence of strictly outer actions on $R$, of minimal actions with fixed algebra $R$ and of inner faithful representations into $R$.

The general existence problem remains open. In Section 12 we reformulate it in terms of tracial states and hypertraces.

## Contents

[059.pdf](059.pdf) is the paper and [059.tex](059.tex) is its LaTeX source.

| Program | Computational checks |
| --- | --- |
| [graphs.py](graphs.py) | Enumerates graphs up to isomorphism through 7 vertices and compares the vertex order in Theorem 8.2 with the interval graph characterization in Proposition 8.3. |
| [matched.py](matched.py) | Checks the coaction of Proposition 9.1 for both orders of the factorizations of $S_3$ and $S_4$, and counts the one-dimensional representations in Section 10. |
| [cocycles.py](cocycles.py) | Checks the three cocycle identities, the twisted coproduct on each basis vector and the rotations in Theorem 9.3. The phases are computed exactly modulo 22. |
| [central.py](central.py) | Checks the matrix identity in Theorem 10.6 modulo every integer from 3 to 100, the parity quotient on up to 7 coordinates and the shift identity on finitely supported examples. |

## Computational checks

Run the following commands from the repository root. The programs use only the Python 3 standard library. Keep `matched.py` and `cocycles.py` in the same directory.

```sh
python3 graphs.py
python3 matched.py
python3 cocycles.py
python3 central.py
```

For a shorter enumeration use `python3 graphs.py 6`. The first three graphs missed by the construction using disjoint unions and joins appear on 5 vertices. They are pictured in Section 8. Theorem 8.5 applies to all the graphs.

| Vertices | Graphs up to isomorphism | Admitting the order of Theorem 8.2 | In the closure under disjoint unions and joins |
| ---: | ---: | ---: | ---: |
| 4 | 11 | 10 | 11 |
| 5 | 34 | 27 | 31 |
| 6 | 156 | 92 | 111 |
| 7 | 1044 | 369 | 444 |
