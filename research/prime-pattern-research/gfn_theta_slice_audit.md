# Independent edge and projected parity checks

## Protocol · December 21, 2026

Audit the [edge cover](gfn_theta_slice_power.md) on all
7,650,756 shift-44 products at stride \(2^{23}\). Predict
that each has at least one simple strike at an ordinary
multiplier in the original width after excluding a single
boundary coordinate away from the position. Predict failures
on the first row at \(2^{24}\). Test all four choices by
direct extreme-product inequalities. Use logarithms in the
small power image and additive Fermat quotients in place
of the original inverse powers and masks. Check sample
certificates by direct powers modulo the prime squared
and cross-check every first-row failure directly. Reject
the obstruction for any unsupported cell at stride 23.

Independently derive the restricted slicing constant from
the complete balanced slices. Check which mask distribution
it actually bounds and which variables support a degree
conclusion. Use less than 1.5 M4 CPU seconds, no device,
cloud or physical primality tests.

### Extension after the 32-bit check

Six first-row positions lacked a guard through 32 bits at
stride 24. Recheck the full rectangle there and allow
additional certified progression primes up to \(2^{40}\)
on every residual position. The minimum 2-adic valuation
of the Pell coordinate is \(24\cdot2^{21}\). Predict
zero uncovered positions by 40 bits. Require a fresh
direct exact first-power check of every deep hit including
square avoidance, and reject the claim on any gap.

## Exact edge and lift certificates

Set \(L=2^{22},\ K_0=2^{44}\). For each of the four
boundary deletions let \(d_-,d_+\) be the extreme
remaining products. Increase the distance j from one
until the first failure of
\[
   K_0D_{\min}\le (K_0\pm j2^a)d_-,\qquad
   (K_0\pm j2^a)d_+\le K_0D_{\max}.
\]
Deleting a minimum permits negative steps only. Deleting
a maximum permits positive steps only. Monotonicity
makes the accepted distances initial segments. In order
of deleting the first x, last x, first y, last y, the
limits are **112, 18, 43, 40** at \(a=23\) and
**56, 9, 21, 20** at \(a=24\). A position on the
deleted boundary cannot use that choice.

For each prime p below \(2^{32}\) in the progression
\(1\bmod 2L\) the [independent implementation](gfn_theta_slice_audit.cpp)
constructs an element of order \(h=(p-1)/L\) by testing
successive Lth powers. For each axis or multiplier value
t, let \(\ell(t)\) be the logarithm of \(t^L\) in this
group and \(Q(t)=(t^{p-1}-1)/p\bmod p\). All are
units because the axes are smaller than p and the
multiplier after removing the stride is smaller than p.
A position has a simple strike exactly when
\[
 \ell(x)+\ell(y)+\ell(K)=h/2\bmod h,\qquad
 Q(x)+Q(y)+Q(K)\ne0\bmod p.
\]
Indeed Q converts products to sums. If
\((xyK)^L=-1+bp\bmod p^2\), raising to even h gives
\(Q(xyK)=-hb\bmod p\), which vanishes precisely on
a square strike. In each of the nine pairs of boundary
categories, storing two different Q values per logarithm
when available suffices. At most one can make the sum
zero. A direct modular power cross-check used the first
match per occupied category and prime.

At stride \(2^{23}\) the 28 successive uncovered counts
match [the original mask calculation](gfn_theta_slice_power.md#edge-witnesses-at-stride-23)
exactly, ending at zero. There were 44 direct checks.
At stride \(2^{24}\) the 44 counts were

~~~text
766398 331890 183488 105910 65302 41073 28707 20386
15335 11559 8927 6848 5584 4635 3936 3342 2878 2488
2140 1820 1580 1408 1252 1111 988 883 781 697 613
547 487 432 395 355 328 301 280 256 231 215 199 191 178 169
~~~

There were 127 direct checks and six first-row misses,
starting at \(y=98299\). Every permitted choice at
these six positions was rechecked directly against
all 44 primes, giving 13,200 negative controls.

### Closing the 169 gaps at stride 24

Continue testing \(p=1+2Lk\) above the original cutoff.
Accept a guard when a base among 3, 5 and 7 has
\(a^{(p-1)/2}=-1\bmod p\). Each prime factor of p
then has order of a divisible by the full 2-part of
\(p-1\), hence exceeds \(2L\). Since \(p<2^{40}<(2L)^2\)
this proves p prime. Skipping other possible primes is
permitted when seeking a witness.

The [checker](gfn_theta_slice_audit.cpp) first tests
\((xy)^LK^L\bmod p\). For each hit check the complete
base to exponent L again with two digits in radix p.
Squaring \(r+sp\) updates the digits to
\[
     r^2\bmod p,\qquad
     \left(\left\lfloor r^2/p\right\rfloor + 2rs\right)\bmod p.
\]
Require the low digit \(p-1\) and high digit different
from \(p-1\). After **403** accepted primes through
**54,911,827,969**, all 169 remaining positions had a
simple strike. These are witnesses at changed multipliers.
The physical information set still ends at 32 bits.

For any such K, \(X=(Kxy)^{L/2}\) satisfies
\(\nu_2(X)\ge24\cdot2^{21}\). A positive ordinary bit
with a simple strike p would force \(X^2+1=pY^2\).
The [elementary negative Pell argument](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
would then imply
\[
 24\cdot2^{21}\le\nu_2(X)<\log_2\epsilon
 \le 2^{19}(40+2/\log 2)<24\cdot2^{21}.
\]
Every cell therefore has an alternative proved zero in
width when its chosen edge is removed. The stride-24
extension needs an independent reproduction.

## Mask distribution and degree

Write \(b=1382/2765\). On a 1,383-subset of 2,766
coordinates, the nonconstant sign biases strictly
between weights 0 and 2,766 have magnitude at most
\(1/2765\) by the [balanced calculation](gfn_theta_balanced.md#half-subsets-and-detection).
Conditioning on the absence of a fixed coordinate
adds the complete-slice bias at weight \(k+1\) to
the one at k. One is zero, so the same internal bound
holds on 2,765 coordinates. The all-ones bias is
minus one in both cases. A nonzero difference matrix
after deletion therefore produces a changed sum with
probability at least \(b^2\), by applying the one-axis
bound to a nonzero row and then to the row-parity vector.
An arm avoids the chosen line with probability \(1/2\).

Consequently a single positive physical cell furnishes
one fixed alternative K before masks are drawn, giving
a change on at least \(b^2/2>.12490960043687\) of all
balanced square masks while preserving width. The
[conditional second-arm derivation](gfn_theta_slice_power.md#conditional-on-the-actual-first-reply)
also transfers. For odd physical total fix orientation
first, select a positive cell in an odd row, and require
odd intersections with both that row-parity vector and
the selected difference column. Their common one precludes
an all-ones xor. The joint lower bound is
\((1-3/2765)/4\) after edge avoidance. The cost of avoiding
the edge cancels against the half probability of reaching
the arm, giving a conditional fraction at least
\(b(1-3/2765)/4>.12481921722382\). A witness can depend
on orientation. In a 2 by 2 array with three ones, the
odd row and odd column intersect at the zero.

The common product gcd of every such mask is one.
The x values are distinct primes. A prime dividing
every selected y would be at least five, and divide
at most \(\lfloor8294/10\rfloor+1=830\) odd integers
in the interval, fewer than 1,383. Hence the gcd of
the shifted indices \((Kxy)^L\) is exactly \(K^L\).
Both multipliers share 24 low zero bits and their Lth
powers share at least \(24L=100663296\). By Lucas'
theorem the binary Newton degree of a changed sum on
its valid domain is at least \(2^{24}\) in K,
\(2^{23}\) in K/2 or \(2^{100663296}\) in \(K^L\).
Normalization by a common power of two can remove
these bits. The degree conclusion concerns interpolation
across multipliers. No campaign saving follows for an
algorithm specialized to \(K_0\).

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O2 -std=c++17 -Wall -Wextra gfn_theta_slice_audit.cpp -o /tmp/gfn_theta_slice_audit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn_theta_slice_audit
~~~

The final M4 build and run took .46 CPU and .46 elapsed
seconds. The run alone took .36 CPU seconds, peak RSS
4,767,744 bytes. Including the first-row audit and an
intermediate declaration error, the total was .85 CPU
and .89 elapsed seconds, peak RSS 55,050,240 bytes in
compilation. No GPU, cloud or target primality tests.
Credit 0% savings and 1.0000× against the matched
[124,636.58 T4-year projection](gfn_rectangle.md#matched-cost-results)
including proof and replay. Next seek a witness for
the same arm at the two inputs with a prescribed
first-answer history at both.
