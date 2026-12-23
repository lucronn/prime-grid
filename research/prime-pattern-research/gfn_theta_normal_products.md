# Normalized product addresses at the fixed physical multiplier

## Protocol before testing · December 21, 2026

Fix \(K_0=2^{44},\ L=2^{22},\ C=2^{24}\) on the
[2,766 by 2,766 grid](gfn_theta_rectangle_arms.md).
After taking out \(K_0^L\), remove the common low
residue of the odd powers as well. Use
\(J(D)=(D^L-1)/C\) at the actual D equal to xy.
Seek binary Hasse coefficients for all products
of any pair of axis subsets without enumerating
all entries or changing the multiplier.

* Predict a single product of two axis polynomials
  through degrees below C, additive first nonzero
  Hasse order, and an explicit first failed term
  of that approximation even when each axis is
  restricted to powers of high two-adic order.
  Find the exact maximum Hasse order on each
  physical axis over nonempty binary masks by
  recursive pairing. Check a maximizing mask by
  direct parity transforms. Compare all nonempty
  subset pairs on two disjoint small boards at
  exponents 64 and 256 to direct product powers.
  Include failure of simply adding exponents.
* Test whether 33 normalized low bits separate
  all 7,650,756 physical addresses. Require an
  actual collision at 32 bits, preferably among
  survivors, and bound exactly the rank of the
  position mask separating lower and upper bits.
  Also try a nonlinear change to additive signed
  unit coordinates before restoring full indices.
* At precision \(2^{33}\) in the Hasse variable
  predict exactly 128 outer products over the
  truncated polynomial ring for the entire axis
  kernel. Check coverage of all 128 low classes
  on both axes. Test Gaussian binomial factorization
  on complete dyadic domains up to 32, with binary
  elimination of the expanded linear maps, and
  direct selected-entry replay at physical width.
  Reject on any discrepancy in product, order,
  rank, saturation or folded address uniqueness.
  Keep these three representation costs separate.
  Charge candidate generation, extraction, proof
  and replay. One low-priority offline M4 thread,
  at most 1.5 CPU seconds. No GPU, cloud, new
  physical primality labels or fitted predictors.

### Simultaneous alias before the second run

The first replay confirmed every folded address is
distinct at 33 bits. Test whether preserving far more
low bits nevertheless loses actual theta information.
Keep \(K_0\) fixed. Apply **one common additive shift**
\(h\) to all normalized addresses, with
\(\nu_2(h)\ge147000000\). Predict that every translated
ordinary coefficient can be forced zero simultaneously
while the displacement is below \(2^{-256}\) times the
smallest norm. The auxiliary addresses need not be
ordinary powers. Make no prediction of a physical one.

* In norm units take the displacement to be one modulo
  nine and minus two modulo the squares of 5, 17, 257
  and 65537. Count survivors after removing all simple
  three strikes and all double distinct simple split
  strikes. For residuals use consecutive fresh primes
  three modulo four in ascending order. Choose the
  most common displacement residue modulo p and then
  its least-colliding lift, breaking ties downwards.
  Require all residuals covered below 100,000 and
  a total CRT modulus below \(2^{100000}\).
* Construct the common shift symbolically with the small
  odd CRT multiplier stored exactly. Require direct
  verification of every residual witness and of each
  initial prime's simple-valuation rules on a spread of
  actual products. Include a failure of counting one
  split prime, and matching Hasse prefixes with a changed
  aggregate in a scaled ordinary series. Stay within
  the original total local budget.

### Preserving the early sieve after the first CRT replay

The first pass used a 1,216-bit modulus. Add zero
displacement modulo the squares of the 44 actual
screening primes. Also require that every translated
norm stays within the original **binary and decimal
digit counts** at the endpoints. Use rational logarithm
enclosures to sharpen the admissible shift valuation
and to establish those two width constraints. Predict
at least 147,638,000 low normalized bits still agree
under the enlarged wheel. Retain the original and
the strengthened comparison. The translated norms
remain auxiliary indices, including when their sieve
status and digit counts coincide with the originals.

## The first exact product and its first error

Put \(S=44L=184549376\). Define
\[
 A_j=[z^{1+2^S(1+Cj)}]\Delta(z)T(z)^4,\qquad
 Q(z)=\sum_{x\in I,\ y\in J}z^{J(xy)} .
\]
Here J in a subscript denotes the selected y set.
The required binary sum is the dot product of
the coefficients of Q with A. This normalization is
valid because every odd D has \(D^L=1\bmod C\).
The coefficient of degree i in \(Q(1+t)\) is its
ith binary Hasse coefficient at one. Write v for
the least occupied i, and \(Q_I,Q_J\) for the
individual axis polynomials.

With \(a=J(x), b=J(y)\) the product law is
\[
 J(xy)=a+b+Cab,\qquad
 (1+t)^{J(xy)}=(1+t)^{a+b}(1+t^C)^{ab}.
\]
Thus one ordinary product \(Q_I(1+t)Q_J(1+t)\)
gives the first **16,777,216** Hasse coefficients
for every rectangular mask. For any nonempty axis
subset the addresses are distinct modulo \(2^{18}\).
Indeed choose the sign of odd d giving \(d'=\pm d=1\bmod4\).
The map from \((d'-1)/4\) to \(J(d)\) is a
[dyadic isometry](gfn_theta_tensor_order.md#exact-order-in-polynomial-work),
and the signed coordinates on either axis occupy
an interval shorter than \(2^{18}\). A nonzero
binary polynomial on distinct residues has order
below that precision since the binary Pascal matrix
is invertible. It follows that
\[
              v(Q)=v(Q_I)+v(Q_J)<2^{19}.
\]

In fact the approximation has a sharp error rule.
Let \(h_I\) be the minimum valuation of the addresses
in I, and \(I_*\) the entries attaining it. Use the
same notation for the second axis. There are no
zero addresses here. Writing \(W=C2^{h_I+h_J}\),
the difference \(Q+Q_IQ_J\) at \(1+t\) equals
\[
    t^W Q_{I_*}(1+t)Q_{J_*}(1+t)\pmod {t^{2W}}.
\]
Only the minimizing pairs have their first correction
below \(2W\), by Frobenius. The exact order is therefore
\(W+v(Q_{I_*})+v(Q_{J_*})\). For the two complete
axes the orders are 1 and 8, the minimum valuations
both zero, and the two restricted orders 0 and 12.
The full mask has order **9**, and the first wrong
coefficient of the product is **16,777,228**.

To maximize v over every nonempty binary mask of
one axis, pair residues separated by half the current
dyadic length. If a pair exists the maximum reaches
at least the half length. Reaching it forces the
two projected masks to coincide, so only paired
residues remain. Selecting both lifts contributes
exactly the half length to v and the problem recurses
on their projections. With no pair, all orders are
below the half length and projecting is injective.
The dyadic isometry preserves v, since each address
bit changes only by a function of lower bits and the
Pascal products transform triangularly by Lucas.
This computes the following sharp axis maxima, each
also checked on its witness by direct Hasse expansion.

| Axis | Maximum | One attaining subset |
| --- | ---: | --- |
| x | 18,433 | 417161, 434807, 441737, 410231, 410141, 441827, 434717, 417251 |
| y | 17,024 | 98051, 98557, 100099, 96509, 96515, 100093, 98563, 98045 |

The maximum is consequently **35,457** over all
nonempty Cartesian masks. This exact initial-order
result uses the two axis lists only. The [earlier
cyclic approach](gfn_theta_interval_sum.md) requires
a much larger span for exact coefficient extraction.

## Thirty-three bits and two ways to fold the product

The normalized residues \(J(D)\bmod 2^b\) coincide
exactly when \(D=\pm D'\bmod 2^{b+2}\). For b equal
to 33, distinct products cannot coincide, since
their differences are below \(2^{33}\) in magnitude
and their sums lie strictly between \(2\cdot2^{35}\)
and \(3\cdot2^{35}\). The threshold is sharp even
among 32-bit survivors. The products
\[
  409237\cdot101635,\quad429431\cdot103175
\]
sum to \(5\cdot2^{34}\), and their J difference
has valuation 32. Neither is struck at any of the
44 progression primes. Product uniqueness follows
from the [axis construction](gfn_rectangle.md#census-and-proof).

An additive coordinate gives one cyclic product at
this length. Let \(\lambda(d)\) be the integer modulo
\(2^{33}\) satisfying \(5^{\lambda(d)}=d'\bmod 2^{35}\).
Since \(\nu_2(5^{2^i}-1)=i+2\), each bit is selected
uniquely by one lift. Then
\(\lambda(xy)=\lambda(x)+\lambda(y)\bmod2^{33}\).
After a single length-\(2^{33}\) cyclic multiplication
of the binary axis lists, permute index i to
\(J(5^i)\bmod 2^{33}\). The smaller of the two signed
representatives of \(5^i\bmod 2^{35}\), plus \(2^{35}\),
recovers the actual D on this board. The output alone
would need 1 GiB if stored densely. Direct generation
of the occupied addresses may be cheaper.

### Exact number of terms before the coordinate permutation

Consider the entire axis matrix
\[
  M_{xy}=(1+t)^{J(xy)}
       \quad\text{in }R=\mathbb F_2[t]/(t^{2^{33}}).
\]
Its least number of outer products of vectors **over R**
is **128**. Removing the two invertible axis weights
leaves \(u^{ij}\) with \(u=1+t^C\) and i, j equal
to \(J(x),J(y)\bmod512\). Indeed \(u^{512}=1\).
The Gaussian binomial identity gives the decomposition
\[
   u^{ij}=\sum_{r\ge0}
     {i\brack r}_u {j\brack r}_u
     D_r,\qquad D_r=\prod_{h=0}^{r-1}(u^r-u^h).
\]
For example expand \(Y^j\) in the polynomials
\(\prod_{h<r}(Y-u^h)\). Multiplication by Y gives the
Gaussian Pascal recurrence. Evaluation at \(Y=u^i\)
gives the other factor and \(D_r\) by the polynomial
Gaussian binomial formula, so there is no division
by a nonunit in R.

The valuation of \(D_r\) before truncation is
\[
   C\sum_{j=1}^r 2^{\nu_2(j)}.
\]
The sum is 448 at 127 and 576 at 128. Exactly the
first 128 diagonal entries survive. Every residue
modulo 128 occurs on both axes, with minimum counts
15 and 20. On a representative from each class, the
first 128 Gaussian columns reduce modulo t to the
invertible Pascal matrix indexed in class order.
The corresponding minor is therefore equivalent by
invertible row and column operations to the diagonal
of those 128 nonzero entries. Its image needs 128
generators, as is seen by taking the image modulo
t times itself. Any factorization through \(R^k\)
would require at most k generators of this image
because a submodule of \(R^k\) over this principal
ideal ring has at most k generators. This proves
the lower bound. The logarithmic permutation is
linear on binary coefficient vectors and need not
preserve multiplication over R.

## The high address left after folding

Every two distinct physical D satisfy
\[
 |J(D')-J(D)|\ge 2L D_{\min}^{L-1}/C
    >2^{35(L-1)-1}=2^{146800604}.
\]
The lower bound follows from their spacing of at
least two and the binomial theorem. Across **every**
cut from 33 through 146,800,604, the normalized
coefficient mask with low bits indexing rows and
high bits indexing columns has at most one nonzero
in each row and in each column. Its exact rank over
any field is the number of occupied addresses. It
is 7,650,756 for the full grid, 6,664,809 restricted
to its 32-bit survivors and 3,822,399 on the
1,743 by 2,193 first arm. These ranks refer to
pairing high and low coefficient indices. They do
not measure the rank of the matrix of unknown marks
or the complexity of the final scalar in general.

## One simultaneous zero after an additive translation

There is a common positive shift h and a common
negative shift h, each with \(\nu_2(h)=147639286\),
such that
\[
             A_{J(D)+h}=0
\]
for **every physical product D**. Both preserve each
original norm modulo the squares of all 44 screening
primes. The multiplier \(K_0\) is fixed throughout.
The shifted indices are auxiliary coefficients of
the same series. They need not be ordinary powers.
This distinction matters for a reader specific to
the actual powers.

To prove it put \(\delta=2^{S+24}h\). For an odd
positive integer congruent to one modulo eight, a
simple inert prime \(p=3\bmod4\) forbids a sum of
two squares. Two distinct simple split primes also
force the ordinary parity to vanish. If all inert
valuations are even, the number of signed ordered
representations divided by four is then divisible
by four by the Gaussian formula. The norm is a
nonsquare and odd, so counting positive odd-even
representations divides this latter number by two.

Initially set \(\delta=1\bmod9\) and
\(\delta=-2\bmod p^2\) for \(p=5,17,257,65537\).
Every axis x is a unit there. Join all \(y^L\)
against \(-(1+\delta)(2^{44}x)^{-L}\) modulo p,
subtracting all matches modulo \(p^2\). There are
5,100,504 simple three strikes and 7,648,450 cells
with two distinct simple split strikes. The union
leaves only **784** positions. For each successive
fresh prime three modulo four choose the most
frequent value of \(-N_D\bmod p\) on what remains,
then its lift modulo \(p^2\) with least frequency
among those positions. Break ties by the smaller
residue. All positions in the first class outside
that lift have a simple inert strike. After 72 such
primes through 823 the residual is empty. Adding
\(\delta=0\bmod p^2\) at the 44 screening primes
is consistent with every previous constraint.

Let W be the product of the squared guard primes,
B its bit length and \(b=147643497-24-257-B\).
Solve \(\delta=2^{S+24+b}t\) for t by ordinary
CRT modulo W. Take the odd representative in
\((0,2W)\), and also that representative minus
\(2W\). This gives two signs with exact valuation b
in h. The [checker](gfn_theta_normal_products.py)
constructs the odd numbers exactly.

| Guards | B | b | Positive t modulo \(10^{12}\) | Negative t modulo \(10^{12}\) |
| --- | ---: | ---: | ---: | ---: |
| 77 | 1,216 | 147,642,000 | 747850790073 | 328085702023 |
| 121 | 3,930 | 147,639,286 | 332157367457 | 320897009007 |

Since the least unshifted \((K_0D)^L\) exceeds
\(2^{332192873}\), the bound \(|t|<2^{B+1}\)
gives \(|\delta|<2^{-256}(K_0D_{\min})^L\).
Both signs keep every translated norm in the
original ranges of 332,192,874 through 333,192,697
bits and 100,000,020 through 100,300,997 decimal
digits. To check the endpoints, write
\(\log(K_0D)=79\log2+\log(D/2^{35})\).
Approximate each log on \([1,2]\) from below by
the odd terms through degree 49 in twice the
inverse hyperbolic tangent series at
\((x-1)/(x+1)\). The omitted tail is less than
\(3^{-50}\). The logarithmic change from the unit
constant and the displacement together is below
\(2^{-253}\). All comparisons used rational numbers.

### Consequence for a mask-only reader

For any chosen mask with physical answer one,
both translated masks have answer zero. Their
Laurent polynomial difference from the original
has order exactly \(2^b+v(Q)\), by Frobenius
and oddness of t in the CRT representation.
Thus even the Hasse coefficients through index
\(2^b+v(Q)-1\), together with the 44 original
screening residues modulo squared primes, cannot
determine a correct answer on this extended domain.
Equivalently a binary Newton interpolation in the
common additive translation needs degree at least
\(2^b\) if it includes zero and the positive shift.
The [first odd-sided masks](gfn_theta_first_slice.md)
give a positive answer with probability at least
.07661713430672 on the 1,743 by 2,193 design
whenever any physical mark exists. These statements
do not assert that a physical mark exists.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_normal_products.py
~~~

All 450 nonempty subset pairs at exponents 64
and 256, the latter on disjoint held-back axes,
gave the predicted first order, first error and
full split rank. All 450 would fail at some
coefficient under plain addition of J addresses.
The expanded binary map sizes 2, 4, 8, 16 and 32
gave ranks 3, 8, 24, 80 and 256. Subtracting the
rank after multiplying by the local variable gave
2, 3, 4, 8 and 15, matching the nonzero diagonal
counts. Direct multiplication checked the Gaussian
formula on every small entry and 36 physical residue
pairs. The signed-coordinate product check covered
380 physical entries. There were 1,280 direct
initial-guard checks and every residual witness
passed for both shifts and both wheels. At the
scaled addresses 0 and 39, the norms 17 and 10,001
give total one. Translating by \(7\cdot2^8\) gives
two simple three strikes, total zero and first
different Hasse coefficient 257.

The final low-priority Apple M4 run used .60 CPU
and .80 elapsed seconds. With both earlier partial
runs, 1.13 CPU and 1.36 elapsed seconds, peak RSS
26,853,376 bytes. No fitted labels, new physical
verdicts, GPU or cloud. The [annual budget](gfn_theta_balanced.md#conditional-price-and-checks)
leaves 26,074,737.385 seconds after the slower
fixed setup, deterministic proof, retries and
independent replay. The mask computations still
require a reader of A on the matched high addresses.
Credit 0% saved and 1.0000× against the
[matched 124,636.58 T4-year projection](gfn_rectangle.md#matched-cost-results).
The next test is whether alias divisibility can
be imposed directly during a coefficient extraction
to discard all unwanted translates simultaneously,
including the cost of building that filter.
