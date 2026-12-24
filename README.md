# The one-loop vacuum energy of broken maximal supergravity at fixed loop momentum

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Some gaugings of maximal supergravity in four dimensions have classical vacua with zero vacuum energy and no supersymmetry left. The one-loop correction to the energy of such a vacuum is finite, and in all known examples without tachyons it is negative. Dall'Agata and Zwirner asked for a proof in 2012. This paper looks at the integrand of the loop, Str log(k² + M²), at each Euclidean momentum k.

## Results
1. **Four charges on a line.** For the vacua of Cremmer, Scherk and Schwarz, with four arbitrary masses, Str log(k² + M²) = 2 log F(k), where F is the squared overlap of two states of eight free fermions on a half-line. So the integrand is negative or zero by the Cauchy-Schwarz inequality. It is zero only if one of the four masses vanishes, that is, if supersymmetry is left.
2. **A conjecture.** At every flat vacuum with all supersymmetry broken and without tachyons, (a) Str log(k² + M²) < 0 for every k ≠ 0, and (b) the product of s + m² over the 128 fermionic states minus the product over the 128 bosonic states has no negative coefficient as a polynomial in s. (b) implies (a), and (a) implies a negative one-loop energy.
3. **Where (a) holds.** At all explicit vacua without tachyons that are treated in the two earlier papers [quantavane-n8-vacuum-energy](https://github.com/arhancanli/quantavane-n8-vacuum-energy) and [quantavane-n8-flat-vacua](https://github.com/arhancanli/quantavane-n8-flat-vacua). For most of them it follows from results in these two papers (for one type of vacua computer-assisted) or from a theorem of Micchelli. For the vacua with two SU(2) factors and a modulus it is shown here (computer-assisted). At some of these vacua Str exp(-tM²) and Str 1/(M² + s) take both signs.
4. **Where (b) is proved.** For all vacua of Cremmer, Scherk and Schwarz, for charges on orthogonal axes, for a part of one family with a torus of rank three (y = b = 0 in the paper), and for the vacua with two SU(2) factors. These proofs are computer-assisted. In the other known cases it was tested in exact arithmetic at 1000 random points of each kind.
5. **A warning.** The natural extension of (b) to two sets of n points in a Euclidean space is false for n = 3, although the extension of (a) is true.

## What was known
- The question, the finiteness of the one-loop energy, numerical evidence for the sign, and the idea to look at Str 1/(M² + x²) for all x: G. Dall'Agata, F. Zwirner ([arXiv:1205.4711](https://arxiv.org/abs/1205.4711)). Their condition implies (a). It holds for the vacua that they studied, and it fails at one of the vacua in 3.
- More vacua and the same sign, numerically: F. Catino, G. Dall'Agata, G. Inverso, F. Zwirner ([arXiv:1307.4389](https://arxiv.org/abs/1307.4389)).
- For charges in a Euclidean space (a) is contained in a theorem of C. A. Micchelli (Constr. Approx. 2 (1986) 11-22), which extends work of I. J. Schoenberg (1938). Cauchy's determinant and the overlap formula for determinant states are classical.
- The sign for M-theory on flat manifolds: M. Aparici, I. Basile, B. Valeixo Bento, M. Montero ([arXiv:2610.27058](https://arxiv.org/abs/2610.27058)).
- The order of two lists of numbers by all elementary symmetric functions: W. Pompe, P. Neff ([arXiv:1410.2706](https://arxiv.org/abs/1410.2706)), S. Sra ([arXiv:1509.05902](https://arxiv.org/abs/1509.05902)).

The search for earlier work was short and is not complete; the paper says what was searched.

## What is not shown
- The conjecture for general flat vacua, (a) as well as (b). A complete list of flat vacua is not known.
- (b) for charges in a plane or in space at general angles, for the second type of Gram matrix, and for general members of the family with a torus of rank three. Points were tested there; that is not a proof.
- A reason for (b). The proofs in 4 are computations with explicit lists of masses.
- Anything beyond one loop.

## Programs
See [`programs/README.txt`](programs/README.txt). The proofs in 4 depend on programs: integers only for charges, floating point with rigorous error bounds for two SU(2) factors; for each of the three computer-assisted theorems there are two programs that were written separately. The case with full SU(2) x SU(2) symmetry is one exact computation. The workflow *Checks* runs all of them, with controls that must fail.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content.

Text: CC BY 4.0. Programs: MIT License.
