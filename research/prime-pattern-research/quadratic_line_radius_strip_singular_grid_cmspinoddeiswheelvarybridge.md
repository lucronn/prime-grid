# From exceptional centers to the actual signed projection

## Protocol · 2026-12-19

Transfer the [prime plus square bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycircle.md)
to the [signed starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Check the multiplicities of the real norms, the number
of primes after [square-class grouping](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfold.md),
and cancellation at a fixed **square position**, after
all scales and all rows have been added. Require an
actual term of value one in the final square projection.
Give free removal of duplicate centers, identically zero
inputs and all exact cancellations at a given position.
Reject a lower bound if it merely counts formal addresses.
The conclusion concerns an explicit list of positions.

For the finite test compare direct Ramanujan averages
with prime factors for all denominators through 48.
Check the projected-center multiplicity and circular
spacing at dyadic blocks through 64 and moduli through
64. Compare exact Fourier convolution to direct prime
counts. At small inverse-Euler scales use trial division
for squarefree parts, positive conic counts for ground
truth and an omitted valuation correction as the negative
control. Check isolation near the upper square endpoint
with several rows and all their active scales.
These finite tests concern exact identities and bounds,
without a prediction of toy rates by asymptotic formulas.

## Finite supply for the neighboring-row construction

The [witness](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryneighbor.md) uses 53,092 distinct
primes congruent to 17 modulo 24 above the wheel.
The following scan uses only one residue class, sieving
by the primes through the square root of the endpoint.

~~~python
from math import isqrt
from structure import primes_through
lo, hi = 1 << 23, 1 << 24
first = lo+(17-lo) % 24
flags = bytearray([1])*len(range(first, hi, 24))
for p in primes_through(isqrt(hi-1)):
    if p > 3:
        offset = -first*pow(24, -1, p) % p
        flags[offset::p] = bytes(len(range(offset, len(flags), p)))
values = [first+24*i for i, flag in enumerate(flags) if flag]
print("17 mod 24", len(values), values[0], values[53091], values[-1])
prime = 8389039
assert all(prime % p for p in primes_through(isqrt(prime)))
print("centered", [(h,t) for t in range(1,isqrt(prime//2)+1,2)
                   if (h := isqrt(prime+2*t*t))**2-2*t*t == prime and h>2*t])
~~~

It gave 64,359 primes, first 8,388,617, 53,092nd
15,281,369 and last 16,777,121. The trial division
passed and the centered positive pair was \((2967,455)\).
The isolated snippet used .04 CPU and .05 wall seconds,
peak 21,102,592 bytes on Apple M4, Python 3.14.6, one
low-priority thread with bytecode writes off.

## Transfer without a worst-case divisor bound

Use \(K=166490646,\ d=111490646,\ D=2^d,\ T=2^K,\ X=T^2\)
and \(Z=X/D\). A retained norm has \(X/2^{133}<N<X/2\)
and \(N=-1\bmod D\). For any fixed row width the start
population is \(H_i>2^{-29}Z\), by the signed area formula
with \(T'>T/4,\ \delta>.1,\ C>.6,\ n\le53092\).
Each norm occurs at most \(2\tau(N)\) times over all
start-slot pairs at that width. Indeed each corresponding
principal ideal of norm \(N\) has at most one centered
positive-height generator up to the boundary choices,
and the unit action has step \(3+2\sqrt2\) on generators
of positive norm. The interval \(|2t|<h\) has exactly
one such step in the log embedding. There are at most
\(\tau(N)\) ideals, by the local ideal counts. Allow
both endpoint choices. The slot and start are fixed
by the signed coordinates and strip division.

For every \(N<X\), remove a prime larger than \(T\)
if present, then merge the remaining prime factors
in blocks of product at most \(T\) until no two blocks
can be merged. At most three blocks remain, since
four would have product greater than \(T^2\) by pairing.
By submultiplicativity,
\[
 \tau(N)\le2\max_{b\mid N,\ b\le T}\tau(b)^3 .
\]
Also \(\tau(b)^6\le d_{64}(b)\), the ordered 64-fold
divisor count. For each prime, the six exponents of
the six divisors specify six initial segments of the
list of copies of that prime. Counting the copies with
each membership vector recovers the six exponents.
This gives an injection. Since a contributing \(b\)
is odd and \(T<Z\), the progression contains at most
\(Z/b+1\le2Z/b\) multiples of \(b\). Thus
\[
 \sum_{N<X,\ N=-1\bmod D}\tau(N)^2
    \le 8 Z\sum_{b\le T}d_{64}(b)/b
    \le 8 Z(1+\log T)^{64}<2^{1731}Z .
\]
For each \(L=1\bmod24,\ L<2^{24}\) and dyadic
\(J\le1024\) use the center \(n=LN\) in the class
\(-L\bmod D\). This cap includes \(8\cdot1024^2+17\),
just above \(2^{23}\). The [circle theorem](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycircle.md)
still has \(n<2^{24}X\). Each exceptional center
corresponds to at most one norm for that scale.
The union costs less than \(2^{27}\) over \(L,J\).
By Cauchy the bad start-slot count per width is below
\[
  2\sqrt{2^{1731} Z\cdot 2^{-500000+27}Z}
                 =2^{-249120}Z.
\]
Divide by \(H_i\) and union over 172 independent draws.
Except with probability below \(2^{-249080}\), every
retained norm satisfies the small-shift result at all
these scales simultaneously. In the regime of the
[square-class bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfold.md) more than
\(2^{K-221}\) singleton classes per distinct retained
norm at a maximal scale have ordinary bit one.
All probabilistic conclusions here assume Dirichlet GRH.

## Move the interval to isolate an actual projected position

The same circle estimate holds in every fixed bin
\([bY,(b+1)Y]\subseteq[0,T]\), \(Y=2^{K-320}\),
when the residual \(n-24J^2s^2\) is positive throughout
that bin. Only odd integer \(s\) are counted. Use a
half-open bin for the actual counts. The endpoints are
even. The following changes detail the uniformity.

* The differencing estimate depends on length alone.
  The oscillatory integral estimate still follows by
  splitting at the same small-derivative threshold.
  For (2) partial summation now uses total variation at
  most \(2\pi\cdot24J^2 X|\beta|\) on the whole range.
  Use \(2^{33}\) in place of \(2^8\). Bound (3)
  still holds. In (5) the separate main-term error per
  numerator increases from \(2^{63}X\) to \(2^{88}X\),
  absorbed in the same constant.
* Use \(2^{-420}T\) as the absolute Fourier tolerance.
  The minor exception count is below \(2^{970}X/P\),
  and (8) becomes
  \(2^{8001840}(P^2/D+P^4/X)<2^{129000000}\).
  The extension loss is below this tolerance by the
  same \(2^{30-500000}T\) bound before summation.
  Keep the dimensionless \(2^{-60}\) tolerance in (9).
* The integral equals \(Y/2=2^{K-321}\) on the stated
  centers by positivity. The log weight exceeds
  \(2^{-34}Y/2-3\cdot2^{-420}T\). Since
  \(\log(2^{24}X)<2^{29}\), more than \(2^{K-385}\)
  distinct primes occur, in particular more than
  \(2^{K-400}\). The minor bound, modified (8) and
  unchanged (9) still sum to less than
  \(2^{-500000}Z\) even after multiplying by \(2^{320}\)
  for **every** bin. Thus the preceding transfer applies
  to the bin chosen after seeing the largest center.

We also need separation of norms in different rows.
For a fixed norm in one row consider the open interval
of radius \(W=X/2^{256}\) around it. The divisor
hyperbola, summing divisors through \(T\), bounds the
sum of \(\tau\) in this interval on the fixed class by
\(2((2W/D)(1+\log T)+T)\). Multiply by two for
occurrences and divide by the independent second
row population \(H_i\). The probability of **any**
close slot there is below \(2^{-196}\). Union over
fewer than \(2^{23}\) original slots and 172 second
rows costs less than \(2^{-165}\). In one row,
all addresses have the same sign and the stride
\(S_i>2^{K-38}\) gives gap at least \(2S_i^2>W\).

In any nonempty retained query let \(N_*\) be its
largest norm. Use the same dyadic \(J\le1024\) for
all rows and the [full inverse Euler expression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
with maximal scale \(m=8J^2+17\), of weight one.
Every center has the form \(LN/e^2\) with \(L\le m\)
and \(e\mid(L,N)\). Other norms have centers at most
\(mN_*-mW\). At \(N_*\), lowering \(L\) costs at
least \(24N_*\) and a nontrivial divisor \(e\)
costs at least \((1-1/25)mN_*\) from the top.
This covers the common-divisor corrections too.
Consequently every center except the top is below
\(mN_*-W\).

Set
\[
 s_*=\sqrt{mN_*/(24J^2)},\qquad
 b=\lfloor s_*/Y\rfloor-2 .
\]
Then \(2^{-68}T<s_*<T\), and on this bin the
distance to \(s_*\) is between \(Y\) and \(3Y\).
By difference of squares,
\[
  2^{-390} X < mN_*-24J^2s^2 < 2^{-292}X < W .
\]
At each such \(s\) only the top center has a positive
residual. At more than \(2^{K-400}\) of those positions
the residual is prime. **The combined coefficient at
each of these square positions is one**, after summing
all rows, scales and corrections. The result holds
simultaneously for all nonempty retained queries
except on a set of draws of probability below
\(2^{-164}\). An adaptive bisection requires no extra
union. This rules out explicitly visiting every nonzero
projected position within the budget. It gives no
lower bound on an implicit evaluation of their parity.

## Replay

Run the [control program](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarybridge.py) with
\(\texttt{python3 -B}\) under the same single-thread
settings as the scan. The 1,296 local-factor tests and
26,219 projected gaps passed, with 2,047 coincident
images beyond the first. Exact length-512 Fourier
inversion modulo 12,289 returned all 96 representations
on 92 distinct outputs without wrapping. At 111 small
words, 1,571 addresses and 59 additional divisor terms,
the corrected square-class rule matched every conic
answer. Omitting the valuation changed 14 addresses
and six answers. The upper bins isolated the maximal
center at all 60 tested positions, including 20 ones
and 19 primes, even with 105 additional divisor terms.
Cost .31 CPU, .36 wall seconds, peak 37,666,816 bytes.
These checks validate the finite arithmetic operations.
The large-input result depends on the displayed estimates.
