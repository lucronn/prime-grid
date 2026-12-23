# Both signs on the short reciprocal panels

## Protocol · December 20, 2026

Use the [previous physical ladder](prime_norm_window_wheel_exponentfold.md)
of exponents, field pairs, positive magnitudes \(a=3,9,\ldots,315\)
and widths \(2n\) of 6.3125M and 6.375M. Add \(u=-a\).
On positives alone 6.3125M reached only .3873 under the
TF14 model. Test whether admitting the other sign funds the
.50 crossing. The target is lower **total** time at equal
odds and resources. Keep the direct overlapping projection
as the comparison across methods.

1. Require a proof of field, cap, size and Euler-witness
   validity for both signs. Check the algebraic exclusions
   \(5\mid r,\ |u|=123\) and \(u=-a,\ 2\mid r,\ a-2\)
   square. Count overlaps once. For the negative exponent
   correction test division by 3 and 6 using the sparse
   modulus and rebalancing. Compare signed powers with
   independent modular powers, an intermediate-power
   comparison and direct primality for all \(9\le r\le13\)
   with \(a\le225\). Require controls at both half-residue
   ties and negative inputs, and exhibit errors from the
   wrong correction. Include a negative signed transform,
   alternating signs of top trit, endpoint and random inputs
   and independent direct integer checks.
2. Perform a second census with ordinary modular doubling
   and halving on small primes, using one shared strike
   pass for both signs and lengths. Reproduce all previous
   positive counts. Test the prime-researcher agent's
   trace gate for orders through 192, comparing to direct
   gcd scans on a subset and its signed list of additional
   hits. Record actual unique removals, including the
   negative sign. Extend the ordinary wheel to \(2^{15}\),
   \(2^{16}\) and \(2^{17}\). Check all counts are nested
   per 4,096-exponent interval. Verify sample flags at
   the last depth separately. Charge each scan, even
   when it removes no positions.
3. At TF14 repeat the earlier prime law, reserve and
   execution allowance. For the deeper comparison use
   one model of independent prime flags on **only the
   last list** with probability \(17e^\gamma/(2r+1)\).
   On earlier lists every confirmed later strike has
   zero probability. Compare equal whole intervals
   in increasing \(r\) at the first .50 crossing, so
   each arm covers exactly the same possible primes.
   Use the largest \(r\) in each bin. Report the last
   failing bin, attainable probabilities at half rate
   and the opposite price endpoint. Include sieve,
   preprocessing, I/O, checks, one independent replay,
   75 days and negative correction costs. Use .002/.003
   s per positive product and .010/.015 s per negative
   division, plus a 100× negative-price sensitivity.
   Report the break-even extra price for screening.
   Compare the dimensions only on identical labels.
   Keep actual kernel throughput, the short-line prime
   law and correlations open. No evidence from raw
   survival alone is a discovery speedup.
4. One low-priority M4 thread. Aim under five CPU seconds
   for the initial builds and checks. No production powers,
   training, GPU or cloud. Recheck EFF publication, proof
   and priority terms before a claim.

## Result

The smaller geometry now crosses the modeled .50 threshold.
It has **11,152,124** survivors through \(2^{17}\), of
which 5,669,977 have negative multipliers. Through the
same final exponent interval, screening to this depth
avoids 1,629,182 required full powers versus stopping
at \(2^{14}\). The same possible primes are present in
both workloads. The projected saving is 17.48% (1.212×)
at the smaller geometry. The conditional price of
531,179 years still exceeds the [overlapping direct
projection](prime_norm_window_queueprice.md).

### Signed proof and field arithmetic

Write \(L=2^r,\ N=L^2+uL+1,\ u=\pm a,\ a=3\bmod6\)
with \(3\le a\le315\). Both signs give \(N=17\bmod24\)
and \(\nu_2(N-1)=r\). Even the lower bound \(L^2/2\)
has \(99,999,999.25081575\) as its base-ten logarithm
at the first exponent. The labels are distinct because
\(\nu_2(N-1)\) determines \(r\) and then \(N\) determines
\(u\). At a prime both 3 and 6 are quadratic nonresidues.
An Euler pass forces each prime factor to be one modulo
\(L\). For a negative multiplier a product of two such
factors exceeds \(L^2>N\). For the positive sign use the
[previous split proof](prime_norm_window_wheel_exponentfold.md).

Each field splits for both signs together, since
\(u^2-4\) is the same. Negate the two roots when changing
sign and regenerate the twists. All absolute-value bounds
on raw and folded coefficients use \(a\), so the previous
parity recovery, two centered passes and outgoing trit
still apply. The previous field pairs support the same
8.25M and 10M controls. The largest actual \(a\)'s are
111 and 225. The price cap is applied identically before
the algebraic skips.

For the negative sign, the exponent is
\(2^{2r-1}-a2^{r-1}\). Start with base \(b=3\) or 6.
After each of the same \(2r-1\) squares, divide by
\(b\) at a nonzero subtracted bit. Since \(N=-1\bmod b\),
for a represented integer \(Y\) choose \(j=Y\bmod b\)
of least magnitude, with ties opposite in sign to \(Y\).
Then
\[
 Z=(Y+jN)/b,\qquad bZ=Y\bmod N .
\]
The division is exact and also works in the scale \(L\).
For \(|Y|<.51L^2\), nonties at 3 give at most
\(1.51L^2/3\), and those at 6 at most \(2.51L^2/6\).
A tie gives at most \(N/2\), using the opposite sign
and \(N>.99L^2\). Thus the same magnitude invariant
applies. In this interval only \(-L\) represents the
final minus one, since \(N-L>.51L^2\).

Evaluate the residue by a high-to-low pass. The highest
nonzero signed digit determines the sign. Inject \(j\)
at digit zero and the top trit, and \(ju\) at the middle
digit. Divide the adjusted expansion by \(b\) from the
top down. At each radix the incoming remainder is in
\([0,b)\), so the intermediate numerator has magnitude
below \(7\cdot2^{53}+315\cdot3\). Carry the quotient
back to balanced digits once. The previous balanced
sum bound and the bound on \(Z\) imply a remaining top
trit in \(\{-1,0,1\}\). A parallel implementation can
compose the affine maps on remainders modulo \(b\)
and then apply the same carry treatment. The per-division
prices below include these passes.

Of 380 toy candidates, 79 were prime by direct trial
division. All 760 powers agreed with independent modular
powers and the prime labels. For negative \(u\) also
check \(b^{2^{2r-1}}=-(b^{2^{r-1}})^a\bmod N\) at a
pass. On 216 root channels the tests matched 108 complete
signed square-and-division steps to integer arithmetic.
The tie controls reached both signs 30 times in total.
Using the opposite correction convention broke divisibility
36 times. Omitting the frequency adjustment broke 432
pair checks. The prime-researcher agent independently
verified the sign changes, bounds, ties and comparison.

### Exact exclusions

For \(5\mid r,\ a=123\), both signs have the factor
\(X^2\pm3X+1\) at \(X=2^{r/5}\), by the fifth trace
identity. With \(u=-a\) additionally remove even \(r\)
when \(a-2=v^2\), since
\[
 L^2-aL+1=(L-1-v2^{r/2})(L-1+v2^{r/2}).
\]
Both factors are greater than one at the target size.
The latter rule occurs at 3, 27, 51, 123, 171, 291
through the full cap and only where widths permit.
At 123 the two sets overlap for \(10\mid r\).
For the negative sign the quadratic root is positive
so the negative-fourth-power case cannot arise. For
a square root of the unit, the norm is \(1\) or \(-1\),
giving squared trace \(a+2\) or \(a-2\). The former
is impossible modulo three. The earlier odd-power
argument gives only the fifth above. This classification
concerns polynomial factors. The actual exclusions use
the displayed factors. Ten square examples and two
fifth-power examples passed exact small checks.

For an additional small-order test, divide \(2^d-1\)
by the cyclotomic values at every proper divisor of
\(d\), then strip all primes up to \(2^{14}\). Every
remaining prime \(q\) has the order of 2 equal to \(d\)
for \(d\le192\), since \(q>d\) and \(X^d-1\) has
distinct roots modulo \(q\). Call the remaining integer
\(M_d\). For a divisor of \(N\), \(L+L^{-1}=-u\)
in that field, so its trace polynomial must obey
\(D_d(-u)=2\). Write \(S_{-1}=0,S_0=1\),
\(S_{k+1}=aS_k-S_{k-1}\). Factoring the trace gives
\[
\begin{aligned}
 D_{2m}(a)-2 &=(a^2-4)S_{m-1}^2,\\
 D_{2m+1}(a)-2 &=(a-2)(S_m+S_{m-1})^2,\\
 D_{2m+1}(a)+2 &=(a+2)(S_m-S_{m-1})^2.
\end{aligned}
\]
Substitution of \(a=z+z^{-1}\) proves these identities.
The factors \(a\pm2\) are below the wheel. Use a gcd
with \(S_{m-1}\) in the even case, and with
\(S_m-\operatorname{sgn}(u)S_{m-1}\) in the odd case.
Only a nontrivial gcd needs a direct scan of the tiny
period. Confirm each strike by its actual polynomial
value, reflecting the residue \(j\) to \(-j\).

The [order replay](prime_norm_window_wheel_signedfold.py)
tested 16,536 gates after skipping \(M_d=1\), leaving
seven contacts, 364 half-period evaluations and 14
signed residue classes. An additional 106,614 direct
phase checks audited skipped gates. The independent
agent found the same contacts by a separate calculation.

| \(u\) | Period | Residues up to sign | Divisor | Effect after TF14 |
|---:|---:|---:|---:|---|
| 51 | 66 | 18 | 20,857 | 12,726 / 23,673 fresh |
| −51 | 66 | 15 | 20,857 | Already struck by 7 |
| 255 | 68 | 25 | 26,317 | Outside both caps |
| −255 | 68 | 9 | 26,317 | Outside both caps |
| −315 | 119 | 30 | 20,231 | Outside both caps |
| −9 | 155 | 54 | 73,471 | 8,464 fresh in each |
| −27 | 175 | 28 | 39,551 | Already struck by 7 or 151 |

For the last row, \(3\nmid r\) implies \(L^2+L+1=0\bmod7\).
Otherwise \(r=\pm3\bmod15\), and \(8^2-27\cdot8+1=-151\)
with \(2^{15}=1\bmod151\). At \(-51\), the contact
requires \(3\mid r\), so \(L=1\bmod7\). All listed
divisors are themselves below \(2^{17}\).

### Census

The [compiled sieve](prime_norm_window_wheel_signedfold.c)
doubles \(2^j\) and halves \(2^{-j}\) modulo each wheel
prime, comparing their sum with both signs at once.
Stop at \(2^j=-1\) or \(2^{j+1}=2^{-j}\) for the first
time. These give respectively periods \(2j,2j+1\).
Reflection supplies all remaining contacts. Use one
bitmap per signed row with the shorter geometry a
prefix of the longer one. The positive TF14 counts and
all positive order-screen counts matched the earlier
trace recurrence. All bins were nested. Separate
modular powering and division on 304 final positions
agreed, including 36 survivors.

| Width and sign | Raw | After algebra | TF14 | Plus orders | TF15 | TF16 | TF17 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6.3125M + | 38,117,398 | 38,117,398 | 6,641,545 | 6,628,819 | 6,196,114 | 5,816,474 | 5,482,147 |
| 6.3125M − | 38,117,398 | 33,388,648 | 6,865,616 | 6,857,152 | 6,402,455 | 6,010,546 | 5,669,977 |
| 6.375M + | 76,550,735 | 76,251,413 | 13,316,347 | 13,292,674 | 12,426,725 | 11,662,355 | 10,986,815 |
| 6.375M − | 76,550,735 | 69,291,738 | 13,858,385 | 13,849,921 | 12,936,391 | 12,147,106 | 11,454,866 |

TF15 and TF16 include the earlier order strikes even
when the divisor lies beyond the ordinary cutoff.
Through TF17 the pass used 12,249 primes from five,
218,784,306 phases and 376,563 contacts before reflection.
The sign differences describe sieving alone.

### Equal-odds calendars

With the previous TF14 rate on the order-screened lists,
the signed 6.3125M reaches .500093629 after 9,337,945
tests at whole-bin resolution. At 6.375M it reaches
.501057379 after 9,337,274. For the comparison below
use the **same TF17 prime flags** for every earlier list.
The conditional probability assigned to each last-list
position is \(17e^\gamma/(2r+1)\), independent across
positions, and all additional earlier positions are
verified composite. Test complete bins in order. Thus
even for fixed arbitrary primality labels the whole-bin
success events coincide between all screening depths.

Through bin 483 at the smaller size, the probability
after .002002 loss crosses .499672057 to .500108327.
Through bin 192 at the larger size it crosses .499447992
to .500926761. These estimates use the largest exponent
per 4,096-wide bin. Every matched comparison includes
all rejected positions in generation, plus every charged
proof on the respective survivor list.

| Screening | 6.3125M tests | Years | 6.375M tests | Years |
|---|---:|---:|---:|---:|
| TF14 | 9,319,372 | 643,711.55 | 9,304,456 | 647,202.56 |
| TF14 and orders | 9,302,645 | 642,555.36 | 9,297,616 | 646,726.71 |
| TF15 and orders | 8,690,440 | 600,268.23 | 8,688,310 | 604,344.62 |
| TF16 and orders | 8,157,374 | 563,447.93 | 8,155,790 | 567,303.58 |
| TF17 | 7,690,190 | 531,178.68 | 7,686,553 | 534,664.26 |

Use one T4 and a single M4 thread. Charge 1,000 s
setup, .001 s per raw slot including marking and
publication, \(4^k/4\) microseconds for the TF\(k\)
phase budget, 20 s for the extra orders where used,
eight bytes per raw slot and reply at 320 GB/s and
one second per handoff. Include all \(2r-1\) squares
per primary and one separate base-six replay at the
largest priced exponent, with 75 days for reserve.
Scale the historical 6.6899224 ms by the ratio of
128-bit spectral storage to the 9M 92-bit reference.
Charge nine corrections at the protocol prices per
power, using the negative price for the replay.

Relative to TF14, TF17 saves 17.48% and 17.39%
respectively, or 1.212× and 1.210×. After the stated
charges, the extra cost before breaking even is another
46,583 and 23,197 seconds per **raw** position under
the projected power price. On the smaller frame, 8.25M
at TF14 would cost 841,286 years on the same possible
primes. The measured counts and joint cost model give
a 36.86% reduction or 1.584× there. No hardware speed
has been measured at these geometries.

Using the lower exponent endpoints gives 531,165.65
and 534,651.11 years. Charging 100 times the assumed
division prices adds only about 1.10 years to each
upper-endpoint projection. At half the assumed rate
the smaller supply reaches .393748 even if exhausted.
The larger reaches .500181 with 15,384,557 tests in
1,073,234 projected years. Actual prime density and
dependence at these heights remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_signedfold.c -o /tmp/prime_norm_window_wheel_signedfold
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_signedfold.py
~~~

Build and replay used 1.42 CPU and 1.47 wall seconds
on one M4 thread. Peak RSS was 54,050,816 bytes including
compilation and 23,904,256 for the timed replay. No
GPU, cloud or production powers.
