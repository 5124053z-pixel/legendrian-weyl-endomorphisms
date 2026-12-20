# Non-surjective endomorphisms of the second Weyl algebra from rational Legendrian curves

Paper and verification scripts.

Archived on Zenodo: [doi:10.5281/zenodo.25408765](https://doi.org/10.5281/zenodo.25408765) (all versions).

S. Petkov (Hexagon 2612.01605) gave an injective, non-surjective endomorphism of the second Weyl
algebra `A_2` whose four images are differential operators of order two, and stated that it arises
from a cuspidal rational Legendrian curve. The paper in this repository works out a construction of
this kind with two integer parameters `n` and `j`.

To a polynomial Legendrian immersion `γ : A^1 → K^4` and a polynomial `m` attach the family
`f_y(c) = ω(γ(c), y) − m(c)`, `y ∈ K^4`, and the variety of triples `(y, c, x)` with `f_y(c) = 0`
and `x^n f_y'(c) = 1`.

- **Theorem A (quantization).** If this variety has Darboux coordinates `(x, q, p, z)` with
  `c = x^j q + 1/x + R(x)` in which `y` is polynomial, then `y` lifts to four elements of `A_2` with
  the same constant commutators. The lift is explicit: divergence form for the quadratic part,
  symmetrization of the linear part, plus the scalar `κ_{n,j} x^{2j+2} A` with
  `κ_{n,j} = (3n² + (n+1−j)(5n+1−j))/4`. For `j = 0`: `κ_{n,0} = (2n+1)(4n+1)/4`; Petkov's
  example has `n = 4`, `j = 0` and the constant `153/4`.
- **Theorem B (non-surjectivity).** For `n ≥ 2` the endomorphism is not surjective.
- **Theorem C (existence).** Such coordinates exist whenever the functions `ω(γ(c), y)` have
  degrees `n+2`, `n−j` and two degrees below `n−j`, and `m` has degree `n+1`. Consequently there is
  an endomorphism of this kind for every `j ≥ 0` and `n ≥ 2j+3`.
- **Proposition 4.3 (the cusp is necessary; added in version 1.1).** If the two highest degrees
  differ by one, i.e. the curve has no cusp at infinity, no Darboux coordinates of this kind exist.
  So for curves with `deg v_0 < deg v_1 < deg v_2 < deg v_3 = n+2` and `m` monic of degree `n+1`,
  such coordinates exist if and only if the point at infinity is a cusp. Its proof has been read
  once by an independent AI reader.

## Status

- The proofs are written proofs. Nothing is formalized. The text was read three times by
  independent AI readers (their corrections are incorporated); no human expert has read it.
- The ideas that the source is a Legendrian curve and that non-surjectivity comes from a
  gauge-conjugated symmetry are Petkov's. The form of the quantization for his example (divergence form,
  symmetrization, the scalar with constant `153/4`) is in Petkov's paper, equations (7)–(12); new
  here are the general `κ_{n,j}` and its derivation from the frame map. We do not know whether Petkov has the same construction;
  we did not find it in his paper or in the repository accompanying it.
- The description of the source by a root of a polynomial and the derivative at the root is the
  mechanism of the counterexamples to the Jacobian conjecture in dimension three (A. Gallagher,
  doi:10.5281/zenodo.21479195; D. E. Speyer's tangent sweep; S. Gao, arXiv:2608.00222); see the
  last remark of the paper.
- For nine curves with `3 ≤ n ≤ 7` and `j = 0, 1, 2` the commutation relations were checked by
  exact rational arithmetic (`run_all.log`). In all of them `R = 0`; the case `R ≠ 0`, which
  occurs for `j ≥ 2`, rests on the written proof of Theorem C alone.
- Non-surjectivity was checked directly only for the example with `n = 3`, `j = 0`.
- We have not examined whether the endomorphisms for different `n`, or for different curves with
  the same `n`, are related by automorphisms of `A_2`.

The proofs and the computations were developed with the assistance of Claude (Anthropic).

## Contents

| Path | Content |
|---|---|
| `paper/legendrian.pdf`, `paper/legendrian.tex` | the paper (8 pages) |
| `scripts/solve_h.py` | solves the linear conditions for the coordinates of Theorem A on a given curve |
| `scripts/check_commutators.py` | builds the classical map and the operators of Theorem A and computes the six commutators |
| `scripts/check_frame.py` | checks Lemma 2.1, formula (2.3) and Proposition 3.1 symbolically on a curve |
| `scripts/run_all.sh` | runs the nine examples of Section 5 (Python 3 with `sympy`; about one hour) |
| `run_all.log` | output of `run_all.sh` |

The rows of the table of Section 5 correspond, in order, to the models `n3`, `n4even`, `n4odd`,
`n5a`, `n5odd`, `n6a`, `n5b` (with `j = 1`), `fam_5_1`, `fam_7_2`.

## Licence

The paper (`paper/`) is licensed under CC BY 4.0 (`LICENSE-PAPER`); the scripts under the MIT
licence (`LICENSE`).
