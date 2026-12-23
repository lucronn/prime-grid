# Which coefficients survive summing over the field?

## Protocol · 2026-12-19

The [digit-count formula](quadratic_line_radius_strip_singular_grid_tracelift.md)
shows that many individual factors occur before taking
a field trace. Test whether dropping one of them has any
effect on the full group word. For \(n\) odd and an odd
\(1<i<2^n-1\) write \(r=\operatorname{popcount}(i)\).
Predict that a change of valuation \(v\) in \(c_i\)
with \(2^v>r\) changes the corrected word first at
\[
                     2^v+n-r.
\]
Prove or reject the exact order, including the true
coefficient deletion. Check a perturbation at its
lowest bit and at each higher observable bit. Before
summing over the field the predicted order would be
\(2^v\). Require a discrepancy with that control.

Use the eight-bit series and complete small-field sums
at \(n=3,5,7\), then 9 and 11. For each \(n\) also
check all odd indices up to 127 or \(2^n-2\), whichever
is smaller, using a displacement of 16. Test an even
extension and the change on a complete dyadic child
word of half the width. Record how many individual
addresses move, including the zero address. Separate
any full-word consequence from a fixed-address claim.
Use tiny one-thread checks and no production powers.

## Exact first change for one perturbation

Use the [trace matrix splitting](quadratic_line_radius_strip_singular_grid_tracewitt.md),
with \(q=2^n\) and \(F_n=\sum_a[\alpha_a]\). Changing
\(c_i\) by any 2-adic integer of valuation \(v\)
introduces one additional factor per conjugate
\[
       \overline E(\pi a^{i2^j}),\qquad
       \pi=z^s+O(z^{s+1}),\qquad s=2^v.
\]
Here \(E\) is the Artin–Hasse series. These multiply
the old factors \(B(a^{2^j})\). Assume \(n\) is odd,
\(0<i<q-1,\ r=\operatorname{popcount}(i)\), and
\(s>r\). Then
\[
     \boxed{v_z\left(F_n^{\rm changed}+F_n\right)=s+n-r.}
\]

Indeed let \(b_j\ge0\) denote the exponents chosen
from the old factors in their arguments, and let
\(t_j\ge0\) be the exponents from the added factors.
Put \(b=\sum b_j,\ t=\sum t_j>0\), since the constant
choice cancels. The cost in \(z\)-degree is at least
\(b+st\). To survive the sum over \(a\), the exponent
\(\sum_j(b_j+it_j)2^j\) must be a positive multiple
of \(q-1\). Place \(b+rt\) individual binary ones
on the circle of \(n\) positions, expanding every
copy of \(i\) into its bits. Carrying two ones at a
position to the next reduces the count by one while
preserving the residue and positivity. The only
positive reduced multiple is the all-ones word.
Consequently \(b+rt\ge n\) and
\[
                      b+st\ge n+(s-r)t .
\]
Equality at the first possible degree requires \(t=1\)
and no carries. The rotated bits of \(i\) determine
the unique complement, so every old exponent is zero
or one. The corresponding leading coefficients are
one by \(b_0=1,\ b_1=z+O(z^2)\) in the matrix
notation. There are \(n\) choices for the new factor,
giving coefficient one when \(n\) is odd. For even
\(n\) they cancel at that degree.

At the [lag-21 root](quadratic_line_radius_strip_singular_grid_allproof.md)
take \(B=166096398,\ R=2^B,\ n=332192845\).
For every nonconstant index \(i>1\) surviving in the
[folded series](quadratic_line_radius_strip_singular_grid_tracelift.md), \(i<2^{B-3}\)
and \(s=2^{v_2(c_i)}>i\). Deleting it alone changes
the corrected row, since \(s+n-r\le R/2+n<R\).
In particular the \(i=3\) change starts at \(n+14\).
Thus even **after** summing the field, more than
\(2^{77227916}-1\) individual nonlinear factors each
affect the complete row. Several changes can cancel,
and any particular address may be unaffected. This
sensitivity statement does not require evaluating
the factors separately.

## One address at the last bit

For a change of valuation \(B-1\), reduce the whole
word modulo \(z^R\) and put \(Y=1+z\). The only new
term possible is linear, and
\[
   \Delta F_n=(1+Y^{R/2})\sum_{a\ne0}
                    [\alpha_a]\operatorname{Tr}(a^i).
\]
Thus the two sibling addresses change together or
both stay fixed. For a particular parent let \(C\)
be the parameters it contains. Frobenius permutes
\(C\), so \(\sum_{a\in C}a^i\) is binary. For odd
\(n\) that binary sum is also its absolute trace.
It is **exactly** the response bit at either child.
This provides a smaller question for a fixed address:
evaluate power sums on its parent fiber, including
all multiplicities. Knowing just the first nonzero
degree in the boxed formula does not determine this
bit. For even \(n\) the absolute trace of a binary
sum vanishes.

## Checks and cost

At width 256 the [replay](quadratic_line_radius_strip_singular_grid_traceresponse.py)
used Teichmüller traces and Frobenius orbits, computing
two entire words per change and doing the binary
binomial substitution independently of the proof.
All 264 changes at odd \(n=3,5,7,9,11\) gave the
predicted order, including 18 deletions. All 264
disagreed with the pre-sum order. All 60 changes at
\(n=4,6\) lost the predicted leading term as required.
Among 22 odd-height final-bit operations there were
440 individual address flips in paired positions,
including three flips at zero, all at height nine.
The counts include both signs of 128 when a deletion
and a positive test agree modulo 256. None of the
eight even-height final-bit operations changed a
single address. These are exact tests of the algebra,
with no measured prime enrichment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_traceresponse.py
~~~

One M4 run used .15 CPU seconds, .19 wall seconds
and 29,687,808 bytes peak RSS. No production powers,
cloud or accelerator. Acquisition within 8.24–8.52
projected T4-days per answer remains an open problem.
