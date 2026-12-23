# Can spreading out the bases buy a cheaper 50% search?

## What the model can resolve

For a full slate with the current marginal rate, one more independent
test adds 2.18418 × 10⁻⁷ to gross discovery probability. After a
common screen through 82 bits, local root overlaps on a shared
affine family of generalized Fermat bases can increase the modeled
gross probability by less than **3.426 × 10⁻¹¹** under the tuple
assumption through order 12. This is less than .000157 of a test.
It applies to every slate with the same marginal rates, even one
designed after examining the overlaps. Choosing between two slates
can gain the difference between their respective deviations.

The [earlier moment calculation](gfn_prime_dependence.md) prices
assumed errors on factorial moments. Here we derive the error
from the polynomials' remaining local root sets. The joint
prime-rate assumption is separate from all the inequalities below.
The objective is to test whether deliberately separating roots
could improve discovery at fixed individual yields. A predictor
of the individual yield can still change the answer.

### Joint rate assumption

Fix all information used to choose a list, including the deep
screen. Supply a model probability pᵢ for each prime flag, with
sum λ ≤ .71. Let fᵢ be distinct, pairwise coprime over the
rationals, nonconstant primitive integer polynomials of degree
at most D and coefficient magnitude at most 2ᴴ, H = 340,000,000.
We can use fᵢ(t) = (Cᵢ + t)ᴰ + 1 or (Cᵢ t)ᴰ + 1 with the actual
positive distinct bases and D = 2²¹. The first family has roots
of real part strictly between −Cᵢ−1 and −Cᵢ+1 and the bases are
distinct even numbers. The second has distinct root radii. Both
satisfy the height bound since Cᵢ < 2¹⁵⁹, so their coefficient
magnitudes are at most (Cᵢ+1)ᴰ < 2^(160D). Both are irreducible
by invertible linear substitution in the cyclotomic polynomial.

Let X = 2⁸². At every prime q above the cut write Rᵢ for the
root set modulo q, rᵢ its size and U for the size of the union
in a subset S. For every S of at most m labels assume that the
probability of all its prime flags is

    (∏ᵢ∈S pᵢ) L(S),     L(S) = ∏q [(1−U/q) / ∏ᵢ∈S (1−rᵢ/q)].

Use only untested primes in this product. This is the normalized
local multiplier suggested by a common random parameter in
complete periods after conditioning on all earlier screens.
The one-dimensional marginals already absorb their individual
corrections. This prescription is consistent as a probability
model by the inversion below. Applying it to the prime flags of
the fixed grid remains a heuristic.

## Two unconditional bounds for the local multipliers

1. Write W for the sum of |Rᵢ ∩ Rⱼ| / q over untested q for any
   fixed pair. Hadamard's inequality on the Sylvester matrix gives
   log₂ |Res(fᵢ,fⱼ)| ≤ 2D(H+15), since D+1 ≤ 2³⁰. Each common
   residue supplies a row evaluation annihilating the image of
   the Sylvester map modulo q. For h common residues the h
   evaluations are independent by interpolation. The determinant
   is divisible by qʰ, including primes at which degrees drop.
   The resultant is nonzero by coprimality. Thus W ≤ P =
   2D(H+15)/(82X). Primitivity ensures each reduction is nonzero.
2. Let J bound the sum of rᵢrⱼ/q² per pair. For arbitrary
   polynomials with D ≤ 340,000,000 take J = 4D²/(82X). Every
   prime in (Y,2Y] divides binom(2Y,Y) ≤ 2^(2Y). Summing
   2D²/(Y log₂ Y) over Y = X,2X,4X,… gives the bound. For
   the affine generalized Fermat families with D = 2²¹, each
   prime with a root is 1 mod 2D by the multiplicative order.
   The same holds for any primitive (aᵢ t+bᵢ)ᴰ+1 in this class.
   A prime dividing aᵢ leaves a nonzero constant. Spacing and
   the integral of x⁻² give J = D²(1/X² + 1/(2DX)).

For any S set h(S) = Σq(Σᵢ rᵢ−U)/q and
j(S) = Σq Σᵢ<ₗ rᵢ rₗ/q². Then h ≤ cP and j ≤ cJ, with
c = binom(|S|,2). Every residue belonging to d root sets
contributes max(d−1,0) to the numerator of the first sum, at
most binom(d,2). For k = |S| ≤ m, a = mD/X, and
F(u) = −log(1−u), all local arguments are in [0,a].
Set s = Σᵢ rᵢ/q. The log multiplier at q equals

    F(s) − F(U/q) − (F(s) − Σᵢ F(rᵢ/q)).

The first difference lies between s−U/q and (s−U/q)/(1−a).
For the parenthesis, add the rᵢ/q in sequence. Each increment
F(x+y)−F(x)−F(y) is the integral of F''(u+v) over a rectangle
of sides x and y. Since 1 ≤ F'' ≤ (1−a)⁻² this term sums over
q to between j(S) and j(S)/(1−a)². This also gives absolute
convergence. With b = c max(P,J)/(1−a)² < 1, the exponential
series and the geometric tail imply

    |L(S) − 1 − h(S) + j(S)|
      ≤ c [P a/(1−a) + J ((1−a)⁻²−1)] + b²/(2(1−b)).

## Cancellation across the candidate list

Put p(S) = ∏ᵢ∈S pᵢ. Let Z be an auxiliary set of independent
Bernoulli successes at these marginals. For one residue let I
be the labels vanishing there. Expand max(d−1,0) as
d−1+1[d=0] with d = |S ∩ I|. The signed sum over all subsets is

    ΣS (−1)^|S| p(S) max(|S ∩ I|−1,0) = Pr(Z ⊆ I and |Z| ≥ 2).

Indeed the three terms respectively subtract the chance of a
singleton in I, subtract the empty probability and add the
chance that every success is in I. Summing with weight 1/q gives
a nonnegative number at most P λ²/2. For any realized Z with
at least two entries, choose one pair in Z. Its total weighted
intersection controls every common root of the whole set.
Likewise the signed sum for j is a weighted sum of the chances
that Z consists of exactly one specified pair, between zero and
J λ²/2. Thus for discovery, whose inclusion-exclusion signs
are reversed, common roots have a nonpositive first-order effect.

Use the even Bonferroni truncation m below and odd m−1 above.
Bound the independent alternating remainder by λⁿ/n! at first
omitted order n. Charge the displayed exponential error through
m using Σ|S|=k p(S) ≤ λᵏ/k!. Extending only h−j to all orders
costs at most max(P,J) (λ²/2) Σᵤ≥ₙ₋₂ λᵘ/u!. Both series bounds
are elementary and use no hypothesis above order m. The code
also computes a separate interval by charging each subset without
the signed cancellations.

## Exact arithmetic and controls

The [rational replay](gfn_discovery_tuple42.py) gives the following
outward-rounded absolute changes compared with independence.

| Family | Joint orders through | Lower change | Upper change |
| --- | ---: | ---: | ---: |
| General, D ≤ 340 million | 12 | −1.489 × 10⁻¹⁰ | 3.282 × 10⁻¹⁰ |
| Affine generalized Fermat | 12 | −2.778 × 10⁻¹² | 3.426 × 10⁻¹¹ |
| Affine generalized Fermat | 20 | −9.065 × 10⁻¹³ | 5.510 × 10⁻²⁰ |

The improvement in the last row needs additional moment assumptions.
These numbers give the precision of the local calculation. Errors
in the prime-rate model can easily dominate them. The current
1,591,069 primaries have nominal λ = .699387822, gross odds
.503110681 and delivery .500088989 after the existing allowances.
The calculation above concerns gross discovery. A decision using
binary success or failure alone follows its predetermined all-miss
list up to the first hit. Other feedback can require a different
conditional law. Selection on unknown individual prime information
and nonlocal correlations lie outside this analysis.

## What would it take to save 1% of the tests?

At the nominal marginal p, reducing the list to 1,575,158 jobs
costs .003487433226 in independent gross probability. Keep p fixed
but allow each joint probability of orders 2 to 12 to be p(S)
times L(S)+δ(S), where |δ(S)| ≤ ε. To restore the original gross
probability, the smallest feasible ε lies between **.01139312806
and .01139312819**. This measures deviations from the local model
in units of the independent joint probability.

Let A(j) = Σ from i = 2 through j of binom(1575158,i) pⁱ.
The odd upper bound gives a necessary error of at least
(gap − upper change)/A(11). Set the errors to +ε on odd orders
≥3 and −ε on even orders. The even lower bound then covers the
gap at (gap − lower change)/A(12). These errors systematically
favor discovery. The construction proves feasibility in the
probability model. A mechanism producing them in real prime
flags remains unknown.

Let M(S) be the specified joint probabilities with M(empty) = 1
and M(S) = 0 above the truncation. Assign mass Σ over supersets
T of S of (−1)^(|T|−|S|) M(T) to the outcome with successes
exactly S. Subset inversion recovers all inclusion probabilities.
For |S| ≤ m factor out p(S). With all normalized multipliers
replaced by one through m, the remaining alternating sum is
at least 1−λ. Indeed, the consecutive elementary symmetric
sums on the complement decrease by a ratio at most λ/(j+1)
from order j. The replay bounds |L(T)−1| by 10⁻⁷ throughout
the table. Even with ε = .02 the absolute perturbation is
at most (.02+10⁻⁷) exp(λ) < 1−λ. Thus every mass is nonnegative.

The two error endpoints use rational alternating bounds through
orders 19 and 20 for the independent gross gap. A separate
224-bit Arb recurrence for the binomial sums reproduced both
endpoints to 15 significant digits.

## Reproduction

The independent check used the Sylvester nullity and a
prime-counting bound in place of the binomial estimate. The
script checks 128 subset identities with unequal marginals,
then enumerates complete periods of two small modulus pairs
at powers four and two. All 248 direct subset counts, including
coincident roots, match the normalized local law for survival.
These are arithmetic controls. Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
and run `python -B gfn_discovery_tuple42.py`. The final replay used
.79 M4 CPU seconds and 78,544,896 peak resident bytes.
