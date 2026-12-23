# Forward and reversed carries in a binary trace

## Protocol · December 21, 2026

Can the [small-residue correlations](gfn_carry_correlation.md)
give the [prime trace](gfn_rotation_trace.md) by cancellation
between forward and reversed tripling? Compare three proposals.

1. Symmetrize a polynomial of the same permutation. Test whether a
   diagonal bit which kills the generalized eigenvalue-one subspace
   can survive symmetrization. Seek examples where every binary
   two-point response is the same and the diagonal differs. Compare
   complete higher correlations too. Use long and split cycles with
   the same mask size, odd phase, full periods on individual cycles
   and equal weight. Check periods and every lag, including decimation.
   Use the Mersenne prime axes 7, 31, 127 with dyadic lengths 4 and
   8. Verify symbolic cancellations by direct small decks at 7 and by
   finite-field arithmetic on all three axes. These are controls for
   the algebra, separate from the arithmetic carry mask.
2. For the actual mask allow arbitrary independent multiplicative
   lags at a prime. Predict that a bounded number of points witnesses
   every failure of a shift to preserve the mask. Bound the number
   uniformly for the physical grid by a binary sum of powers lifting
   from the small prime axes. Test the bound on all 304 allowed
   individual axes, mixed examples, and by direct enumeration of
   short binary words. Check which true tripling autocorrelations
   lose period at the unsieved literal inputs in the third test.
   Distinguish existence of a lag from the cost of finding it.
3. Instead of symmetrizing in the permutation algebra, use a Fourier
   matrix to reverse tripling and two diagonal quadratic phases.
   Predict the original rational trace exactly on a half interval
   with no unit test. Test coefficients by cyclic polynomial
   arithmetic, direct reduction to binary extension fields on tiny
   inputs, and independent fixed-point counts using the short prefix.
   Include zero phase, negative returns, repeated prime factors and
   both choices of the threshold P. Challenge the construction by
   dropping the phase correction or one of the two Fourier forms.

Use even B coprime to three through 256, 20 and 4 at L equal to
2, 4 and 8. Use every row for the carry period, the eligible rows
with \(A\operatorname{rad}B\mid P\) for the corresponding trace.
Use trial division, no ranking, and no inference about prevalence.
Compare the first 32 positive coefficients on every eligible row,
with literal polynomial work confined to small cases. Require zero
discrepancies and include proper prime powers of the modulus in
separate Gauss identity tests. Use a single low-priority M4 thread.
Avoid target powers and take no cost credit for an identity without
an affordable evaluator and a matched total bill.

### Follow-up after the literal panel

The first 33 prime rows lost no autocorrelation periods. Test
whether a *decimated* response can be constant even when the
carry changes. At L two and four take \(B=2^s d\), s from 2
through 40, odd d from 5 through 31 coprime to three. Check all
primes by FLINT and compute the exact order by stripping the
known predecessor. For each odd prime r dividing the quotient
order, take the stride giving period r. Also check each nominal
trace stride of period at most 127. Record a strict loss only
with an explicit witness to a changed bit. Use floor sums for
entire correlations and verify the smallest examples directly
when N is at most one million. Search for the first independent
third multiplier through 64 separating the first such small
example. This is a support test with no incidence estimate.
Check positive and negative returns of the half-exponent formula
on the small literal panel as an additional control.

## What symmetric kernels discard

Let Q be a permutation, w a binary mask and W its diagonal
matrix. For symmetric C, \(w^t Cw=\operatorname{tr}(WC)\)
in characteristic two. Equality for every mask also implies
symmetry, by using the sums of pairs of distinct basis vectors.
On a cycle of length \(Dm\) with D dyadic and m odd write
\(C=\sum_{j<Dm}c_j Q^j\). Suppose C kills the vectors of
period dividing D. Then
\[
                   \sum_{i<m}c_{Di}=0 .
\]
Under symmetry the nonzero indices cancel in pairs, hence
\(c_0=0\). This proof also covers a different polynomial on
each cycle. On D-periodic vectors \(Q^d=I+U\) with U
nilpotent. The inverse at \(X=1+Y\) restricts there to
\[
 \sum_{j\ge0}Y^{-j-1}(1+Y)^j U^j .
\]
All its terms have strictly negative degree. Thus a symmetric
combination of the nonnegative Laurent coefficients used by
the [binary certificate](gfn_rotation_trace.md#a-single-binary-coefficient-at-one)
has zero diagonal. The obstruction concerns a symmetric
function of Q. A matrix intertwining Q and its inverse can
leave that algebra.

### Even the complete two-point data can agree

The following examples supplied by a prime-researcher also
test the use of nonlinear functions of the correlations.
On one cycle \(C_D\times C_r\), take \(D=4,8\) and
\(r=2^h-1=7,31,127\). Put \(A(i)=1\) for
\(0\le i<D/2-1\), zero elsewhere. Set E to one except
at the last position in each half. For a primitive element
\(\xi\) of the field of size \(2^h\), use
\[
 w(i,j)=A(i)+E(i)\operatorname{Tr}(\xi^j).
\]
Compare r disjoint D-cycles each with mask A. Each complete
cycle has odd weight, so its mask has full dyadic period.
The long mask also has full odd period since the trace is
nonconstant and r is prime. Both populations have weight
\(r(D/2-1)\). For threshold \(H=Dr\) and divisor list
\(1,2,r,2r\) the [filtered trace](gfn_rotation_trace.md)
on the long cycle has first positive local coefficient at
\(2^{v_2(r+1)}-2\) equal to one. On the short cycles the
r-pairing gives zero. These are abstract permutation controls.

A t-point correlation is the binary sum over starting positions
of the product of t translated copies of w. Through order h
the two populations agree for **all** lags. Expand the product.
The all-A term agrees. A term containing just E and trace
factors cancels between opposite dyadic positions. Every
remaining term with a trace has fewer than h trace factors.
Summing over j kills it, since fewer than h powers of two
cannot sum to zero modulo r. To see this, combine pairs of
equal powers cyclically until distinct powers remain. A
nonempty sum of fewer than h distinct powers is strictly
between zero and r after reducing exponents modulo h.

At order \(h+1\), take all dyadic lags zero and the odd
lags corresponding to \(1,\xi,\ldots,\xi^{h-1},1+\xi\).
Where E is one and A is zero, trace values on the basis
cannot all be one and also one on the sum of the first two.
Where A is one, trace values all zero would require the
nonzero input to the trace pairing to vanish. The long
response is zero, the short response one. The [replay](gfn_carry_reverse.py)
verified all six separations, 1,980 pair lags and all 3,920
triple lag pairs on the two r=7 examples.

## A bounded number of factors suffices with free lags

At a physical prime N consider the *whole* multiplicative
quotient \(G=\mathbb F_N^\times/\langle B\rangle\).
Write it as \(C_D\times C_m\), where \(m=d^L\) is odd
and \(B=2^s d\). The true mask w has odd total weight and
[trivial stabilizer on G](gfn_carry_period.md#separating-rotations-by-additive-shifts).
Allow every lag independently in G. The following result
shows that for any shift moving w some correlation of
**at most 74 points** changes when one lag is translated
by that shift. The number of choices for those points
remains large.

For each odd-coordinate frequency a use
\(f_a(i)=\sum_j w(i,j)\zeta^{aj}\) in characteristic
two for a primitive m-th root. Translation by \(g=(b,c)\)
changes some \(f_a\), meaning
\(\zeta^{-ac}f_a(i+b)+f_a(i)\) is not identically zero.
All Frobenius conjugates \(f_{2^k a}=f_a^{2^k}\) are
active. Suppose a list of t such frequencies sums to zero
modulo m and contains a itself. Take a correlation of
\(t+1\) points with one unshifted anchor. Difference the
lag assigned to a by g. Fourier transformation in the t
independent odd lags at the listed frequencies gives
\[
  \sum_{i\in C_D} f_0(i)
  \big(\zeta^{-ac}f_a(i+h_1+b)+f_a(i+h_1)\big)
                \prod_{j=2}^t f_{a_j}(i+h_j).
\]
Choose the dyadic lags to make the product including
the difference nonzero at some i. Translate those lags
together. Convolution against \(f_0\) is invertible on
\(C_D\), since its augmentation is one and
\(Z^D+1=(Z+1)^D\). Thus some translation gives a nonzero
sum and some actual choice of odd lags detects the shift.
If a is zero a one-term list suffices. In particular, with
the other lags free, the common period along the first lag
in the direction of a chosen stride equals its order in G.

For the length bound put \(T=\operatorname{lcm}_{r\mid m}(r-1)\)
over distinct prime axes and \(c_0=\gcd(m,2^T-1)\).
The powers of \(2^T\) modulo m are all the units congruent
to one modulo \(c_0\). Indeed at each prime power the order
is its part of \(m/c_0\) by lifting, and these orders are
coprime across primes. In the binary expansion of \(c_0\),
replace the final one by a power \(2^{Tj}\equiv1-c_0\bmod m\).
This gives a sum of powers vanishing modulo m. Rotate all
powers by a common power of two to put some exponent at
zero, then multiply the frequencies by a.

Write \(R_0=\operatorname{rad}(d)\le56,583,591,575\).
The lift checks through 2,017 give
\(v_r(c_0)\le 1+v_r(T)+[r=1093]\). Assign each
\(r^{v_r(T)}>1\) to a prime s in the set attaining
the valuation in \(s-1\). The product assigned to s
divides the part of \(s-1\) coprime to six and is at most
\(s/2\). Without 1093 this gives \(c_0\le R_0^2\).
With 1093 the product assigned to 1093 is at most 91.
If at most two other primes receive any assignments their
product of assignments is bounded by \(1008^2\). Otherwise
it is at most \(R_0/(1093\cdot5\cdot8)\) since the smallest
prime receives nothing and is below 1093 in this case
(four primes at least 1093 would already exceed the product
bound). Thus
\[
 c_0\le\max(1093\cdot91\cdot1008^2 R_0,\ 91R_0^2/40)
            <2^{73}.
\]
The number of terms is at most 73 before adding the anchor.
The small replay verified the lifting orders on all 304
single axes and five mixed groups. Of 4,095 odd-weight
words through length 12, 170 had a shift invisible to
pairs, all of which were detected by triples.

## Two quadratic forms give the exact prime trace

Use the [full-residue trace](gfn_rotation_trace.md#an-equivalent-short-prefix-with-no-phase-weights)
with tripling \(T e_x=e_{3x}\) on all residues, including
zero. Write
\[
 C(X)=\sum_{e\mid R}(I+XT^{P/e})^{-1},\quad
 f(x)=[1\le x\le(N-1)/2].
\]
In characteristic two take a primitive N-th root z,
\(F_a(x,y)=z^{axy}\), \(D_a(x,x)=z^{-a x^2/2}\),
using the inverse of two in the exponent. A prime-researcher
derived
\[
 \boxed{\quad S(X)=\sum_{a\in\{1,3\}} f^t D_a F_a C(X) D_a f .\quad}
\]
Every \(F_aT^j\) is symmetric. Thus for a power with
multiplier h the off-diagonal terms of the two forms cancel
and the result is
\[
 G(h-1)=\sum_{x=1}^{(N-1)/2}
           (z^{(h-1)x^2}+z^{3(h-1)x^2}).
\]
Selecting any one member of each sign pair works.

For any d put \(g=\gcd(d,N)\), \(m=N/g\). Then
\(G(d)=[(3/m)=-1]\), with the Jacobi symbol at 1 equal
to one. One proof uses an ordinary complex primitive N-th
root. Its complete Gauss sum at d is g times the primitive
sum at \(d/g\) modulo m. Multiplication by three changes
this by the factor \((3/m)\), by the quadratic Gauss sum
identity for odd moduli. Hence the difference of the two
*half* sums equals \((1-(3/m))/2\) times the complete
sum. Reduce these algebraic integers modulo a prime over
two with the root mapped to z. The complete sum reduces
to one by sign pairing. All division by two preceded
this reduction.

Alternatively work in characteristic two. Reduction to
sign classes modulo m repeats nonzero classes g times
and zero cancels. Two or more nonzero prime-power
components cancel by an extra independent sign. On a
single component \(q^v\), separate inputs of valuation j.
Those with \(2j\ge v\) cancel between the two forms.
The rest reduce to unit sign classes modulo \(q^{v-2j}\)
with odd multiplicity. At exponent at least two, lifting
a unit through the last digit gives a full sum of q-th
roots, hence zero. At exponent one, the two unit-square
sets agree if three is square and cover every nonzero
residue once otherwise. The latter contributes one.
This gives the same Jacobi expression including repeated
factors and zero phase.

For our N every divisor is one modulo four and N is two
modulo three. Consequently \(G(d)=1+[g=2\bmod3]\).
The constant dies in the divisor sum. Also
\([g=2\bmod3]=\lfloor g/3\rfloor\bmod2\).
Compared with the short prefix, the difference is
\((g-1)/J\bmod2\). Expand this as
\(\sum_{v\mid g,\ v>1}\varphi(v)/J\). Mixed orders
give even terms, and prime powers cancel by pairing e
unless \(P\mid q-1\), forcing N prime by the threshold
proof. Then \(2J\mid N-1\). This proves equality
coefficientwise and hence as rational functions, including
for the local coefficient after cancellation.

### The sign quotient

Let U be tripling on sign classes with positive representatives
\(x<N/2\). Let \(\epsilon(x)=[N/6<x<N/3]\) record the
outgoing negative sign. On the positive fixed points for
a multiplier h, with \(g=\gcd(h-1,N)\), this mask has
sum \(\lfloor g/3\rfloor-\lfloor g/6\rfloor\) modulo two.
As \(g=1,5\bmod12\) this is exactly \([g=2\bmod3]\).
For \(h=3^{2j}\) the two coprime factors \(3^j\pm1\)
split g, so their two contributions add. This includes
both signs at the half exponent, giving the exact identity
\[
 S(X)=\sum_{e\mid R}\operatorname{tr}\left(
    \operatorname{diag}(\epsilon)(I+XU^{P/(2e)})^{-1}\right).
\]
Halving an exponent removes one binary digit. The earlier
B-orbit version already divides by \(2L\). Neither change
by itself computes a diagonal cheaply.

## An actual prime loses a trace stride

Take
\[
 B=7\cdot2^{33},\quad L=2,\quad
 N=3{,}615{,}561{,}838{,}447{,}072{,}116{,}737,\quad
 M=2^{66}7^2,\quad P=2^{66}7 .
\]
Three has full order M. The [replay](gfn_carry_reverse.py)
checks \(3^M=1\bmod N\) and the two gcds of
\(3^{M/r}-1\) with N for \(r=2,7\) are one.
This proves primality by the complete predecessor criterion.
For the actual e=1 stride \(j=P/4\) of the full-two-part
trace let \(h=3^j\bmod N=3296334640839786722196\).
Then \(h^7=B\bmod N\). The mask changes at \(x=2\),
from zero to one. Its time period on that start is seven.
Yet for **all seven** lags
\[
       \sum_{x\bmod\langle B\rangle} w(x)w(h^i x)=1\bmod2 .
\]
The two [floor-sum terms](gfn_carry_correlation.md)
are \((1,0),(1,0),(0,1),(1,0),(0,1),(1,0),(0,1)\).
A second calculation used the area below a rational
line on each of the two complete prefixes separately.
This rejects automatic preservation of an odd period
even at a prime with one original quotient cycle. The
example uses a reduced length and a different shift
from the physical inventory.

At \(B=20,L=4,N=160001\), three also has full order.
The stride 4,000 has period five in the quotient, changes
the bit at one, and also has constant correlation one.
Literal enumeration verified all five lags. There are
4,998 orbits with \(w(x)=1,\ w(3^{4000}x)=0\).
The sum of \(w(3x)\) over them is odd, so a third point
detects this change. Both examples have exact predecessor
proofs. The follow-up panel of 89 prime rows had seven
losses in 89 axis tests and one in 138 distinct
within-row trace strides of period two through 127.
No loss lacked a direct changed-bit witness.

### Checks and cost

On the first panel 33 prime inputs with 37 cycles lost
no individual or aggregate periods. Among 62 composite
inputs, 17 of 892 individual cycles and one aggregate
lost period. The latter occurred at \(N=65\), dropping
from 12 to 6. Eight of 180 composite stride comparisons
lost period, versus zero of 98 on the primes. These
comparisons use the common period of all carry starts
before projection by the mask, and can include a loss
already present before taking a stride. A prime retains
the two-part whenever it is nontrivial. At lag zero
the total weight is odd, whereas the half turn pairs
all positions, giving zero.

The two-form check passed 11,093 phases over primitive
roots including 909 phases with a repeated prime in
the modulus. Explicit binary-field multiplication
checked 2,080 matrix entries in 20 paired forms.
The fixed-point, Gauss and middle-third versions agreed
on 2,528 coefficients across 79 threshold rows, including
144 nonzero prime values and zero nonzero composite values.
The literal subset of 416 coefficients had 84 nonzero
values. Dropping the diagonal correction failed on all
84, since the uncorrected paired value is constant before
filtering. A single form failed as a uniform identity over
primitive roots on 186 coefficients. Dropping negative
returns at half exponent broke 144. A second calculation
by a prime-researcher counted fixed positions directly,
iterated signed returns and checked 159 complex Gauss
ratios, recovering all 416 bits.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_reverse.py
~~~

Three local runs and a witness check took 5.00 CPU /
5.54 wall seconds, peak RSS 74,088,448 bytes on a
low-priority M4 thread. The independent check used .04
CPU / .05 wall seconds and 16,400,384 bytes. No GPU,
cloud or target powers. The paired readout is exact,
but explicitly summing its terms, representing the
extension, or obtaining the powered permutation remains
expensive. The bounds on the number of lags in a product
do not supply the lags themselves. Additional discovery
savings **0%**, **1.0000×**. Retain the [pooled projection](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 T4-years at about 50% including screening,
retries, proof and independent verification. The [pointwise
gap](gfn_carry_gap.md) considers replacing aggregate parity
with a search for a single change.
