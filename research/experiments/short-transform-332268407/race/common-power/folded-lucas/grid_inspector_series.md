# Marked parity from one Laurent coefficient

The [quartic grid](grid_inspector_union.md) has an exact series for
bit 12 of its marked product W. The coefficient also contains an
integer weight for each marked prime. If there is any mark, a linear
recurrence for the entire series requires at least \(2^{82589933}-1\)
states. Evaluating its final sample by modular powers still requires
a full-length test. [Replay](grid_inspector_series.py)

## The simple pole

Write \(P=2^{82589933}-1,\ D=4096(U/P)^4,\ g=3w^2\). Over
\(\mathbf F_P\), take any subset of the labels and form

\[
 R(z)=\sum_A\sum_{m\ge0}[g^m=1\bmod N_A]z^m,\qquad
 S=(\Lambda^4-\Lambda)R,\qquad
 \Lambda\sum a_m z^m=\sum a_{Pm}z^m.
\]

Each nonunit contributes only its constant term, which cancels.
For a unit write the first positive return length as \(\ell=P^j h\)
with \(P\nmid h\). The contribution to R is \(1/(1-z^\ell)\).
The operator \(\Lambda\) divides the period by P if possible.
At a composite the divisor exclusion in the grid proof implies
\(j\le1\), so the two subsequences cancel. At a prime, \(j\le4\),
\(h\mid D\), and \(D/h\) is odd because g is a nonsquare.
Exactly the marked labels have \(j\ge2\).

A mark contributes to S the difference

\[
 \frac1{1-z^h}-\frac1{1-z^{P^{j-1}h}} .
\]

In characteristic P, at \(z=1+x\) its negative powers are precisely
\(h^{-1}(x^{-P^{j-1}}-x^{-1})\). The replay bounds D at 2,077,188
bits, so \(2^{27}D<P\). Taking the least nonnegative residue gives

\[
  \big(-D[x^{-1}]S(1+x)\bmod P\big)=\sum_{\rm marks}D/h .
\]

The parity is exactly bit 12 of W. This counts marked primes for
the chosen seed. A prime missed by the seed contributes zero.

## What survives compression

For any nonempty group of marks with the same j, their positive
integer weights sum to less than P. The corresponding high pole
therefore survives all cancellations. In particular a rational
representation of S has denominator degree at least P as soon as
one mark occurs. A constant-coefficient linear recurrence over the
field, even one valid only after a finite prefix, needs at least
that order because its characteristic polynomial bounds the reduced
denominator degree.

For \(1\le t\le D<P\) the compressed samples have an exact shorter
description

\[
 [z^t]S=\sum_{\rm marks}[h\mid t].
\]

Summing these D samples gives the same integer as the simple pole.
The last sample alone is the unweighted count. Testing it directly
compares \(g^{P^4D}\) and \(g^{PD}\) separately to one at each label.
Halving both exponents and testing for minus one recovers the
original pooled sign calculation. The exponent \(P^4D\) has
332,436,920 bits.

There is a long gap even on this sample interval. Put
\(D_0=4096(B/P)^4\), a 1,833,088-bit integer. For a uniform w modulo
a prime label, conditional on w being a unit, the probability that
h misses any full odd prime power of \(D_0\) is at most the sum of
the reciprocals of its distinct odd primes. Indeed g is uniform among
nonsquares and its exponent relative to a generator is uniform modulo
each odd prime dividing the group size. Each of the five fixed odd
primes exceeds \(2^{2220}\). A common uniform seed modulo the label
product thus gives probability below \(2^{-2187}\) of any marked
h missing this stride, by a union bound over \(2^{27}\) labels.
Off that exceptional event, all positive samples before \(D_0\)
vanish, and only positions divisible by \(D_0\) need consideration.
The shortened interval still has \(\prod_i r_i^4\) positions.
These bounds concern linear recurrences and sample enumeration.
Direct computation of the Laurent coefficient remains open.

## Controls

At \(P=31\) the scaled labels \(1+2P^4,1+6P^4\) are composite
and prime respectively. Starting with seven and raising the base
successively to P, literal first returns at the composite stayed at
18,630. At the prime they were 5,541,126, 178,746, 5,766, 186, 6.
With D equal to six the returned weights were 1, 1, 1, 0, 0.
The sample powers agreed with the explicit orbits throughout.

On the two three-index quartic cubes from the grid replay, taking
\(w=0,1,2\) and one prime label gave marked counts 0, 2, 2, 1 on
each cube. The last sample agreed with the original product for every
choice. These small cubes test the endpoint formula, which holds
also for \(D\ge P\) when \(P\nmid D\) and \(h\mid D\) for each mark.
The no-wrap bound on the Laurent sum uses the prize-size parameters.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_series.py
~~~
