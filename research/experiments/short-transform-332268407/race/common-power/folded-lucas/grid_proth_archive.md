# What can the entire Mersenne archive recover from a binomial test?

Even granting complete residues modulo all **3,536** archived Mersenne
numbers, the largest ordinary binomial index recoverable by size across
the Proth list is **3,821**. Every coefficient through that index gives
the prime prediction on all eligible inputs. The same ceiling holds for
a common linear combination of up to 4,798,678 coefficients with
arbitrary integer weights, including negative weights.

For a single batch of 3,840,000 inputs, a separate bound allows every
coefficient in the proposed index range, with weights as large as the
archive modulus raised to power 1,004. Even the first nonconstant
binomial is too large to reconstruct by this method.
[Offline replay](grid_proth_archive.py) · [Signed-binomial test](proth_eta_one.md)

## What the reconstruction assumes

Write \(M=332192807\), \(W=2^M\), \(n_i=1+(2+3i)W\) for
\(0\le i<2^{26}\). The [screen through \(2^{34}\)](proth_eta_band34.md)
retained \(L=4798678\) labels whose prime divisors all exceed that
cutoff. Use the [December 19 PrimeNet reports](grid_census.md#completed-results-and-reuse).
Let A be the product of \(2^p-1\) over the distinct archived exponents p.
These exponents are prime, so the moduli are pairwise coprime. The replay
checks the report digests and finds
\[
 S=\sum p=1269611234012,\qquad 2^{S-3536}<A<2^S.
\]

Give the method a free residue of its requested integer modulo every
archive modulus. The published test words provide far less information.
The method uses the Chinese remainder theorem to recover the integer,
using its size to select the representative. In particular recovery in
\([0,A)\) or a signed interval centered at zero requires magnitude below A.
A fixed known offset can be subtracted by including a constant term.
These bounds concern direct integer recovery. They leave open computation
modulo a target label, exploiting extra information about the quotient,
or recovering multiple smaller pieces separately.
[Earlier power reconstruction](principal_archive_crt.md)

## Arbitrary cancellation in a common formula

Fix a positive integer t. Allow
\[
 F(n)=\sum_{j=1}^{s} c_j \binom{tn-1}{k_j},\qquad
 0\le k_1<\dots< k_s=D\le 2^R,\quad R=166116418,
 \qquad 1\le s\le L .
\]
The same integer weights, positions and t apply to every label.
Combine duplicate positions and discard zero weights, so \(c_s\ne0\).
A nonzero constant counts as one position at index zero. This includes
subtracting the predicted prime answer. The zero combination has no
discriminating power. R uses the [full single-probe range](proth_eta_one.md).

Take any s distinct eligible labels in increasing order. Write
\(x_i=t n_i-1,\ x_0=0\). Each successive gap is at least \(2tW\)
and every \(x_i<t2^{M+28}\). Form the Pascal submatrix
\(B_{ij}=\binom{x_i}{k_j}\). Then
\[
 \det B\ \ge\ \prod_{j=1}^s\binom{x_j-x_{j-1}}{k_j}
 \ \ge\ \prod_{j=1}^s \frac{(tW)^{k_j}}{k_j!}.
\]
Indeed each entry counts paths from \((-x_i,0)\) to \((0,k_j)\)
with steps \((1,0)\) and \((1,1)\). In the determinant expansion the
families with an intersection cancel by exchanging the two tails at
the first intersection, choosing the first pair there in a fixed order.
Any permutation other than the identity forces an intersection because
height differences between two paths change by at most one per step.
An explicit nonintersecting family has path j complete all its rises in
its first \(x_j-x_{j-1}\) steps, then run horizontally. Counting these
families gives the first inequality. The second uses \(D<tW\).

The same path interpretation bounds each minor deleting the last
column and one row by
\(\prod_{j<s}(t2^{M+28})^{k_j}/k_j!\), since it counts only
nonintersecting paths with the ordered pairing. Let H be the largest
absolute value of F on the s labels. Replacing the last column by the
values of F multiplies the determinant by \(c_s\). Expanding that column
and using \(|c_s|\ge1\) yields
\[
 H\ge \frac{(tW)^D}{sD!\,2^{28\sum_{j<s}k_j}}
 \ge\frac{2^{(M-R-28(s-1))D}}{s}
 \ge\frac{2^{31713433D}}s .
\]
At \(D\ge2^{34}\) at least one value therefore needs more than
544,832,630,315,548,649 bits, over 429,133 times S. Equivalently
at most \(s-1\) eligible inputs can have \(|F(n)|<A\) in this case.

## Sharp ceiling across the list

Suppose \(|F(n)|<A\) on all L labels. The previous inequality
gives \(D\le40033\), so there are at least \(D+1\) labels.
On any \(D+1\) of them, the coefficient of \(n^D\) in the Lagrange
interpolation formula satisfies
\[
 \frac{|c_s|t^D}{D!}
 \le\frac{A}{(3W)^D}\sum_{i=0}^D\frac{1}{i!(D-i)!}
 =\frac{A\,2^D}{(3W)^D D!}.
\]
The spacing of labels is at least \(3W\). Thus \(A\ge(3tW/2)^D\)
and \(3822M>S\) forces \(D\le3821\). This ceiling is attained by
each single coefficient through index 3,821 at \(t=1\), since
\(3821(M+28)<S-3536\).

For all \(k\le2^{34}\), every denominator below is invertible modulo n,
so each eligible n satisfies
\[
 (-1)^k\binom{tn-1}{k}
 =\prod_{i=1}^k(1-tn/i)=1\bmod n .
\]
Consequently \(F(n)\equiv\sum_j(-1)^{k_j}c_j\pmod n\) throughout
the recoverable range. The signed comparison eliminates zero labels.

## A single product covering 3,840,000 labels

Let P be the product of any \(b=3840000\) eligible labels. Put
\(x=tP-1\), and now allow a different choice of integer weights
for this one batch. Use any \(1\le D\le2^R\) and any subset of the
indices \(0,\ldots,D\), with nonzero weight at D. Include any constant
offset at position zero. Assume every weight has magnitude at most
\(C=A^{1004}\). Since \(bM-R\ge1004S+2\), all successive ratios obey
\[
 \binom{x}{j}/\binom{x}{j-1}=(tP-j)/j
 \ \ge\ 2^{bM-R}\ \ge\ 4C,\qquad 1\le j\le D.
\]
Here \(P>2^{b(M+1)}\). Even choosing every lower sign to oppose the top
term, all lower terms total at most \(C/(4C-1)<1/2\) times the
unweighted top binomial in absolute value. The whole combination has
magnitude above \(\binom{x}{D}/2\ge x/2>A\). A constant alone is known
without an archive. The factor 1,004 refers to the size of allowed
weights and has no interpretation as a speedup.

## Checks

FLINT determinants verified 3,750 reduced systems and 11,610 deleted
minors. Exact expansion verified 11,250 weighted combinations.
Another 3,066 interpolations checked the spacing inequality. Four
smaller Mersenne moduli recovered 15 low-index coefficients exactly
and wrapped all 30 higher ones tested. The last check used 4,206
dense sums with maximally opposing lower coefficients. The run took
1.29 CPU seconds on one low-priority thread, including the archive
and survivor mask checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_archive.py
~~~
