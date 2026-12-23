# How much independence does a screened scan need?

## Protocol · 2026-12-19

For the [2048-bit sparse family](quadratic_line_radius_strip_singular_grid_shortscan.md)
use a uniform start before the TF45 wheel. Do **not**
condition on a particular bitmap. Compare the averaged
one- and two-position Bateman–Horn predictions using all
local factors. At distance \(0<h<2^{26}\), predict
relative inflation below \(3\cdot10^{-12}\) from primes
above the wheel. Bound the average contribution below
the cutoff by the complete wheel variance identity.
State one-sided hypotheses for the first and second
factorial moments of actual prime counts. Test the
resulting half-odds floor for one complete scan and
the price of testing its survivors. Compare with the
fully independent median.

For localization try independent starts of three and
four shorter blocks. Use the [prefix schedule](quadratic_line_deep.md)
with \(2^{21},2^{20},2^{20}\) or
\(2^{21},2^{20},2^{19},2^{19}\) screened positions.
Choose each raw length as its capacity divided by the
upper wheel density, rounded down. On overflow sample
a uniform subset, charging any lost singleton. Query
oddness in order, taking the last block by default.
Descend by parity and allow one proof plus replay.
Require at most 22 answers and conditional success
above 50%. Include a control with two blocks, a 1%
error in each prime moment in the adverse direction,
and a nonzero budget for incorrect answers. Give the
maximum mean cost per answer including every scan,
proof and overhead. State which operation would still
have to be invented.

Check the overlap formula on every odd prime through
257 above the toy span where 18 is invertible, using
widths 3, 5, and fresh 8. Require failures on dropping
the factor four in the collision condition. Compare
the even/odd and thinning bounds with direct subset
counts. No learned ranking, unproved exclusions, long
powers, or full sieving.

## Two moments before seeing the sieve

Write \(T\le2^{26}\) for the raw length, \(X\) for its
screened count, \(Z\) for its prime count, and \(P\) for
the full-period survivor fraction through \(B=2^{45}\).
All randomness here is over the 2040-bit start and any
later sampling. In the [short scan](quadratic_line_radius_strip_singular_grid_shortscan.md)
the forbidden roots in the start coordinate at two slots
distance \(h\) apart are translates by \(h\).

For \(p>B\), distinct slots are distinct modulo \(p\).
A shared root requires the two values of \(w\) to be
opposites, with difference \(18h2^{d-1}\). Equivalently
\[
                 p\ \bigm|\ (18h)^2-2^{2W+7}.
\]
Indeed squaring the difference gives \(4\cdot2^{2k+3}\).
Conversely half the difference and its negative give the two
values. In this case the prime splits and there is just one
overlap. The nonzero integer on the right has magnitude
below \(2^{4103}\), permitting at most 91 such primes.
The ratio of joint survival to the product of the two
survival fractions is exactly one at inert primes. On a
split prime the ratio is \(1-4/(p-2)^2\) when disjoint,
and \(1+(p-4)/(p-2)^2<1+1/p\) with an overlap. The
entire ratio from primes above the cutoff is therefore
bounded above by \((1+1/B)^{91}<1+3\cdot10^{-12}\).

Through \(B\) use the full joint survival factor \(F(h)\)
in the wheel proof, divided by \(P^2\). Counting ordered
pairs and discarding the diagonal gives
\[
 \sum_{i\ne j<T}F(i-j)/P^2\le T^2+T/P^2.
\]
The Bateman–Horn pair main term is the two one-slot
main terms multiplied by these local ratios. The identity
also holds when a local obstruction forces zero. This
bounds the **predicted** sum over all pairs.

Let \(A_-=3.6999/(H\log2)\),
\(A_+=3.7003/(H\log2+\log(31/32))\) and
\(P_-=.0665848\). The unverified assumptions for each
chosen length are only
\[
 \mathbb E Z\ge a=(1-\epsilon)T A_-,\qquad
 \mathbb E[Z(Z-1)]\le b=(1+\epsilon)A_+^2
                  (T^2+T/P_-^2)(1+3\cdot10^{-12}).
\]
They concern two aggregate prime counts on the actual
family. Neither follows from the local products. No
individual pair estimate, independence of neighboring
prime flags or assumption conditional on a fixed wheel
bitmap is needed.

### Paid overflow

Cap the list at \(m\). If \(X>m\), retain a uniform
\(m\)-subset. A uniformly rotated run of \(m\) among
the ordered survivors has the same inclusion probability
for each slot. Even in the worst dependence with \(Z\),
the chance of losing a singleton, or a designated first
prime, is bounded by \(\mathbb E(X-m)_+/m\). Use the
order-40 upper polynomial also for a single slot. The
finite-start errors give
\(\mathbb E X\le T(.0666197+10^{-18})\) and
\(\operatorname{Var}X\le v=T+T^2\,10^{-18}\).
With \(\Delta=m-T(.0666197+10^{-18})\ge0\), the loss is
at most
\[
             e_m=(\sqrt{v+\Delta^2}-\Delta)/(2m).
\]
This uses \(2x_+=|x|+x\), Cauchy–Schwarz, and monotonicity
in the gap. No scan needs to be repeated for overflow.

For a full scan and \(m=4470773\), use
\(6[Z>0]\ge4Z-Z(Z-1)\), exact at 0, 2 and 3. The
resulting lower bound \((4a-b)/6-e_m\) is .5241306 at
zero tolerance and .5150032 at 1% adverse error in
each moment. Exhausting that cap plus replay, 9.235
sieve days and 75 reserve days costs **314,854–361,921
T4-years**. This is a conditional sufficient budget under
two moment inequalities. The lower 202,324–232,570
median estimate uses independent equal-rate trials.

## Twenty-two parity answers

Use independent starts and independent sampling coins for
each block, so events defined entirely within separate
blocks are independent even when the prime labels are
fixed. If necessary pad the retained list with known zeros.
A block has odd retained prime count with probability at
least \(a-b-e_m\) since \([Z=1]\ge Z-Z(Z-1)\). Multiply
the upper failure probabilities of the blocks. Query the
whole blocks in order, stopping on the first odd answer.
Treat the final block as odd by default. Bisect the
chosen list using one parity answer per split and the
known parent parity. Whenever any block is odd and all
answers are correct this finds a prime. On an all-even
outcome the final attempted proof can fail.

| Blocks | Screened capacities as powers of two | Zero tolerance | 1% tolerance |
| ---: | --- | ---: | ---: |
| 2 | 21, 21 | .4353547 | .4238488 |
| 3 | 21, 20, 20 | .5033797 | .4944267 |
| 4 | 21, 20, 19, 19 | .5137113 | .5052909 |

For the four-block plan the raw lengths were 31,479,457,
15,739,728, 7,869,864 and 7,869,864. The maximum path
length is \(1+21=2+20=3+19=22\). In a refinement after
independent review, slightly reduce those lengths to
31,320,000, 15,660,000, 7,830,000 and 7,830,000.
The overflow debits fall to .0003300, .0006257, .0011465
and .0011465. At 1% tolerance the respective block floors
exceed .2420368, .1845234, .1074195 and .1074195. The
combined floor is **.5075589**, or **.5055589** allowing
.002 total probability of an erroneous answer anywhere
on the actual adaptive path. A guarantee on that error
is still required.

Charge the full 9.235 sieve days per block despite the
shorter lengths. With 36.94 sieve days, 75 reserve days
and 51.45–59.14 days for one proof and replay, the
remaining total is 193.92–201.61 days, or **8.81–9.16
days per answer** on average including all acquisition
and decoding. This requires the parity of actual prime
flags on each specified screened sublist. The [ordinary
marker](quadratic_line_radius_strip_singular_grid_squareloss.md)
admits square cofactors and its large-square tail is
uncontrolled on these sparse addresses. The one-year
calculation is a cost target for a missing algorithm.

## Checks and cost

Direct root enumeration on 50 primes per width and
ten differences verified 1,500 overlap identities
with 21 actual collisions. Omitting the factor four
failed 39 times, 14 at fresh width eight. All 572
tiny list, population and cap combinations passed the
subset and integer inequalities. An independent analytic
review reproduced the residual bound, the thinning debit
and the refined four-block floor. The [replay](quadratic_line_radius_strip_singular_grid_pairscan.py)
used two nice-19 M4 runs totaling .06 CPU, .10 summed
wall seconds and peak RSS 16,449,536 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_pairscan.py
~~~
