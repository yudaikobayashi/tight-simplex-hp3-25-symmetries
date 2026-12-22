# Symmetries of a tight simplex of 25 points in HP³

Cohn, Kumar and Minton (arXiv:1308.3188) conjectured, from numerical searches, that HP³ has no tight
simplex of N points for 22 ≤ N ≤ 28. For N = 28 this is false: an explicit example was published in December 2026
([blog post](https://github.com/itstorque/itstorque.github.io/tree/main/_blog_posts/2026_12_21_hp3_tight_simplex)). This note restricts the symmetries of a hypothetical tight simplex X
of 25 points. **Whether X exists remains open.**

**Theorem.** Let K be the group of symmetries of X that fix every element of its Jordan frame.

- (a) X has no symmetry of order 5 of type (0,0,1,2). The only type left is (1,1,2,2).
- (b) K has no element of order 3 or 4; an element of order 2 in K fixes exactly one point of X.
- (c) |K| is 1, 2, 4, 5 or 10.
- (d) |Aut(X)| divides 96 or 240. (Improved to 48 or 80 in
  [quaternionic-simplices-fano-planes](https://github.com/yudaikobayashi/quaternionic-simplices-fano-planes), Corollary 7.)

The proof does not use a computer. It uses results of
[endpoint-tight-simplices-flat](https://github.com/yudaikobayashi/endpoint-tight-simplices-flat):
X is flat with respect to a unique Jordan frame, |Aut(X)| = 2^a 3^b 5^c with c ≤ 1, and there are only two
possible types of symmetries of order 5.

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed.

## Contents

- `paper/main.tex`, `paper/main.pdf`: the note.
- `code/`: Python 3 scripts and their outputs (`*.out`). The proof does not depend on them.

| Script | Checks | Arithmetic |
|---|---|---|
| `check-order-five.py` | the six solutions (up to sign) of the equations for type (0,0,1,2), and their inner products ±1, ±5 | exact in Q(√5) |
| `check-sixteen-points.py` | the 16 common points of the four quadrics, Jacobian rank 4 at each | integers; rank and complex points modulo a prime |
| `check-orbit-identities.py` | the identities in the orbit lemma at random quaternions (needs NumPy) | numeric |
| `search-type-1122.py` | 62 random starts for the remaining type (1,1,2,2); no solution found (not a proof) | numeric |

## License

Text and paper: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
