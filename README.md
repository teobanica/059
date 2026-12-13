# Product actions and Bernoulli shifts for discrete quantum groups

These finite checks use only the Python 3 standard library. Run each command in this directory.

- `python3 graphs.py` enumerates graphs on at most 7 vertices up to isomorphism. It compares the order in Theorem 8.2 with the interval graph characterization in Proposition 8.3, counts graphs with no induced path on 4 vertices, and lists the minimal graphs outside the closure of the ordered graphs under disjoint unions and joins. Theorem 8.5 applies to all the graphs. Use `python3 graphs.py 6` to stop at 6 vertices.
- `python3 matched.py` checks the formulas in Section 9 for both orderings of the factorizations of S3 by Z2 and Z3 and of S4 by S3 and Z4. It tests the coaction of Proposition 9.1 on functions on the ambient group and counts the 1-dimensional representations as in Section 10.
- `python3 cocycles.py` checks the 3 identities of Section 9, the twisted coproduct on every basis vector and the rotations in the proof of Theorem 9.3. It uses both factorizations of S4, 2 cyclic groups of order 2 and the example with 2 Klein four groups at the end of Section 9. It tests the 2 asymmetries of this last example. Phases are computed exactly modulo 22. Keep `matched.py` in the same directory.
- `python3 central.py` checks the elementary matrix product in Theorem 10.6 modulo every integer from 3 to 100. It tests the central parity quotient on up to 7 coordinates and the shift identity on finitely supported examples. The compactness and nonembedding arguments are given in the paper.
