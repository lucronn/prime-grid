# Does a prime at one power identify a better base at another?

## Protocol before joining the public panels · December 23, 2026

Write $C=4z^4$, $P_k=C^k+1$ and $N=2^{21}$.
The previous [pilot study](gfn_discovery_pilots.md) varied a multiplier.
Here keep **exactly the same base**. A confirmed small prime might
identify a persistent excess of primes or a better chance of reaching
the next screen. Both comparisons are retrospective. Individual
counts and screen digests were already public.

1. Use the [reduced proof panels](gfn_family_four_yield.md) on
   every eighth sorted survivor (zero-based) of the public 40-bit
   target census. Condition on both $P_2$ and $P_4$ surviving all
   primes below $2^{14}$. Count $P_4$ primes on the $P_2$ prime
   rows. Compare with a direct extension on $P_4$ through 16 bits.
   Rebuild the joint counts with separate gcd screens and proof
   code. Verify the public positive digests.
2. Start with **all** [32-bit survivors](gfn_family_four_even_census.md)
   of $P_N$, including every subsequent loss. Among rows passing
   the same 14-bit $P_2$ filter, score $P_2$ prime first. Count how
   many of those reach 40 bits on $P_N$. The control uses the known
   40-bit filter directly. This endpoint measures survival only.
   Also report the unfiltered and pilot-screen-only survival rates
   to show what the conditioning removed. Keep all other powers,
   the 43-bit target outcomes and the historical holdout sealed.

Match within $(v_2(z),\lfloor z/2^{30}\rfloor)$. Use the prime
pilot count in each stratum as the quota. Estimate control hits
by random tie breaking within the quota, stopping if direct
survivors run out. Compute the conditional mean and variance,
a one-sided upper tail with 19,999 stratified label shuffles
and a 95% interval for the ratio to the conditional mean using
9,999 resamples of entire height bins across valuations. Use
PCG64 seeds 20261223810 and 20261223811. Check odd-part
uniqueness. Height bins can share axis primes. The shuffles assume
exchangeability and the resampling assumes representative blocks.

Require at least 1.10 times expected prime yield on the small
panel, positive survival lift on the target, both one-sided
tails below .025 and both interval lower endpoints above one.
For a practical win also require matching or exceeding the direct
control and a net saving after charging the pilot. Failure retires
this ranking for deployment. Even success needs independent
confirmation at larger powers. Run on one low-priority M4 thread.

## Reverse direction fixed before an external check

The reduced joint count was 170 against 192.01, with a
block interval ending just below one. The target survival
ratio was .99818. Test whether the apparent *deficit*
repeats. This direction was chosen after seeing both panels.

Use 64 fresh intervals $z=2^{30}j+i$, $600\le j<664$,
$0\le i<65536$. Omit multiples of 3 and 128. These inputs
are larger than every grid z. Even the combined range spans
less than a factor two, so no odd part repeats. This changes
the supply mechanism and drops target conditioning. Test the
general same-base hypothesis on $P_2$ and $P_4$ only. Leave
the other grid ranks and all reserved target results alone.

Use the same two 14-bit screens, conditioned margins, direct
control, strata and resampling counts. Use seed 20261223812.
Compute a one-sided **lower** tail for joint primes. Require
a ratio below .90, tail below .025 and upper block endpoint
below one for replication. With roughly 330,000 eligible pairs,
the original rates suggest about 1,025 joint hits and a null
standard deviation near 30. The original deficit would cost
about 117 hits. Verify the positives by a second order proof
if the result clears the threshold. Also report the conditional
yield of prioritizing the composite pilot group. Only exact
divisibility can remove a candidate in this comparison.

## Two follow-ups fixed after the reversal test

The two reduced screens jointly kept 61,849 of 511,670 grid
inputs and 275,704 of 2,774,357 external inputs. Decompose
their ratio into the cumulative screen excluding 17 and 97,
then 17 and 97 in that order. Exchange their order as a
sensitivity. Within each of these last two prime filters
separate multiples of the screening prime, which always pass,
from the survival of the nonzero classes. Also check the full
40-bit grid. Use actual residues and reproduce the frozen
joint digests on the two labeled samples. This is a post hoc
decomposition. No new labels.

Bound the possible benefit of the divisibility information
from **all** smaller powers of two under independent uniform
residues. Check every root on small examples and exhaust all
selection rules for two small screening primes. Evaluate the
bound at the actual 40-bit supply and the projected 84.375-bit
job count. Keep actual prime-rate transfer separate.

## Results

A smaller prime on the **same base** failed as a priority
rule in both comparisons. The reverse signal disappeared on
the fresh inputs. Most of the large difference in *early*
survival between the two sources comes from 17 and 97.
At the prize exponent the possible divisors start above
both of them.

| Endpoint | Eligible | Pilot prime | Both | Matched expectation | Ratio | 95% by block | Directional p |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Grid, $P_4$ prime | 61,849 | 4,854 | 170 | 192.013 | .88536 | .77275–.99459 | .96035 upper |
| Grid, $P_N$ passes 40 bits | 1,452,270 | 114,350 | 92,470 | 92,638.560 | .99818 | .99575–1.00049 | .91000 upper |
| External, $P_4$ prime | 275,704 | 21,908 | 873 | 852.975 | 1.02348 | .96496–1.08260 | .77545 lower |

The [grid replay](gfn_family_four_transfer.py) recovered the
frozen 92,470 and 8,713 prime lists on the original panels.
For each stratum of size m with a pilot positives and b endpoint
positives the conditional overlap has mean $ab/m$ and variance
$ab(m-a)(m-b)/(m^2(m-1))$ for $m>1$. Singleton variance is zero.
The three summed standard deviations were 13.000, 127.281
and 27.441 over 330, 340 and 448 strata. The first two panels
share inputs and use 49 height blocks. The external test uses
64. The original negative fluctuation is about 1.69 conditional
standard deviations and illustrates sensitivity to the error model.

The [independent replay](gfn_family_four_transfer_check.py)
reconstructed the first row by screening $P_4$ first with a
product gcd and using base-two checks with Pocklington proofs.
It agreed on all four sorted z digests and obtained expectation
192.0130690968007 from exact rational stratum sums.
The [external replay](gfn_family_four_transfer_reverse.py)
used 2,774,357 eligible inputs before the joint screen. Selecting
the composite pilot group gave 1.00978 times its matched
expectation on the original rows and .99797 on the external
ones. Changing the direction does not rescue the pattern.

### How much work would each rule save?

| Endpoint | Total positive | Missed by prioritizing only pilot primes | Direct survivors | Expected direct hits at the same quota |
| --- | ---: | ---: | ---: | ---: |
| Grid, $P_4$ | 2,442 | 2,272 | 54,312 | 218.69 |
| Grid, $P_N$ screen | 1,176,536 | 1,084,066 | 1,176,536 | 114,350 |
| External, $P_4$ | 10,709 | 9,836 | 241,889 | 972.07 |

Extending the small $P_4$ screen from 14 to 16 bits removed
7,537 and 33,815 composites respectively while retaining
every proven prime. The two extensions used .099 and .195
CPU seconds. On the fresh joint sample the pilot proofs
alone took 4.42 CPU seconds versus 17.16 for all $P_4$ proofs.
Even with free cached pilot labels the observed ranking
lost to the direct control. The expectation uses uniform
tie breaking among survivors within the same strata.

On actual $P_N$ inputs from 100,000,048 to 100,300,478 digits
the [existing 32 to 40 bit screen](gfn_family_four_even_census.md)
removed **958,594 of 5,051,947** candidates. The survivor rates
were 81.0253% overall, 81.0136% after the small pilot screen
and 80.8658% for a proven pilot prime. The matched expectation
for that last group was 81.0132%. The 114,350 pilot primes
cost .82 CPU seconds for their screen and 26.74 for their proofs
on the full starting set. The earlier complete 40-bit census
including setup took 6.98 CPU seconds. The 40-bit filter is an
oracle for its own endpoint, used here to price certain exclusions.
These exclusions already appear in the inventory.

The 92,470 survivors with a prime pilot cover 2.259% of the
4,093,353 remaining rows. Even granting no further losses,
this covers only 5.97% of the [1,548,532 primary jobs](gfn_family_four_roots.md#would-the-lower-price-eliminate-tests)
at the projected 84.375-bit cut. For scale, a constant
independent hazard giving 50% over that many jobs would give
$1-2^{-92470/1548532}=4.05\%$ over the pilot group. Reaching
50% on it alone would require 16.75 times the hazard.
This illustration excludes retries, delivery costs and later
attrition. The full search estimate keeps those charges.

## Where the visible advantage comes from

The [residue audit](gfn_family_four_transfer_model.py) repeated
the joint screen on the full public grid. The last two columns
put the two special primes back in the indicated order.

| Source | Inputs | All filters except 17 and 97 | Then 17 | Then 97 | Joint pass |
| --- | ---: | ---: | ---: | ---: | ---: |
| Every eighth | 511,670 | 129,546 | 80,806 | 61,849 | 12.0877% |
| Whole grid | 4,093,353 | 1,036,420 | 645,252 | 494,647 | 12.0842% |
| External | 2,774,357 | 691,288 | 366,257 | 275,704 | 9.9376% |

The whole-grid survival ratio to the external inputs is
**1.216005**. With 17 and 97 omitted it is **1.016155**.
Their combined multiplier of 1.196673 accounts for 91.8%
of the log ratio. Applying 97 first left 795,324 and 520,188
respectively, with the same final sets. This describes these
specific populations and the other filters applied first.

For any q dividing z, both small numbers are 1 modulo q.
At 17, $P_2\equiv1-z^8$ and exactly eight of the sixteen
nonzero classes fail. $P_4$ always passes. After the other
filters 24.488% of grid inputs and 5.906% of external inputs
were multiples of 17. Among the remaining units, 49.982% and
49.969% failed. At 97 the two polynomials together strike
24 of 96 units. Multiples made up 6.803% and 1.010% of the
two groups reaching this filter. The observed unit losses
were 25.044% and 24.976%. The advantage comes primarily
from how the grid was constructed out of small primes.

For $P_N$, a possible odd prime divisor satisfies
$q\equiv1\bmod 2^{24}$ by the [root condition](gfn_family_four_yield.md).
The largest grid seed prime is 431. Moreover every z is
below $2^{40}$. No remaining screening prime can divide z
even if its factorization is ignored.

## Do the same small divisors predict the next target screen?

After tracing the small-panel gap to 17 and 97, fix one more
retrospective check on actual target losses. Use **all**
5,051,947 inputs from the open 32-bit census. The endpoint
is reaching the open 40-bit census. Score multiples of **17
or 97** first. As a second score take passage of both reduced
14-bit screens. Include the fraction for multiples of 17 alone
as a check against the [13-row placement counts](prime_thirteen_four_grid.md).
Report the same matched means, upper tails and block intervals
as above with seeds 20261223813 and 20261223814. Require at least
1% relative improvement, upper tail below .0125 and a lower
endpoint above one to motivate new testing of either score.
The existing counts on 40-bit survivors make this descriptive.
Use no new target band or prime labels.

### Result on all 5,051,947 candidates

The 21.60% raw advantage on smaller numbers disappears on
the target screen. Each comparison uses 343 matched strata
and 49 height blocks. The [same audit](gfn_family_four_transfer_model.py)
reconstructs these counts from the complete 32-bit starting
set and the frozen 40-bit list.

| Priority | Rows selected | Reached 40 bits | Matched mean | Relative survival | 95% by block | Upper p |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| 17 or 97 divides z | 1,520,860 | 1,232,287 | 1,232,294.32 | .999994 | .999333–1.000651 | .50895 |
| Both smaller numbers pass 14 bits | 610,501 | 494,647 | 494,658.42 | .999977 | .998800–1.001197 | .51185 |

The original groups retained 30.105% and 12.084% of all
survivors. The direct 40-bit control could fill 1,520,859
and 610,501 slots with survivors under the same stratum
quotas. The first rule left one slot unfilled in the control.

Of 1,237,085 multiples of 17 at the start, 1,002,352
survived. That is 81.02531%, compared with 81.02526%
for the entire pool. The complementary 3,091,001 survivors
match the eligible placements in each of rows 10 and 11
of the 13-row study. In that geometry the residue at 17
limits the available position of a line. It gave essentially
no preference for which center would pass the later screen.

## Limit on using all the smaller powers together

Consider a fixed finite extension beyond the 40-bit screen.
For each eligible prime $q=8Nt+1$ in that extension assume
independent uniform z residues, using either $M=q$ classes
or $M=q-1$ nonzero classes. The selector may observe which
of $P_1,P_2,P_4,\ldots,P_{N/2}$ are divisible by q, at all
these q. Allow arbitrary functions of these indicators.
Assume that any additional observations, including records
on other rows, give no extra information about the target
conditional on those indicators. Assume the same baseline
survival probability for each row. These are assumptions
about a local probability model. The finite grid has shared
factors and an actual z fixes all its residues.

Since $q\equiv1\bmod8$, write $4=(\sqrt{2})^4$ modulo q.
For each dyadic $k\le N$, the equation $(\sqrt{2}z)^{4k}=-1$
has exactly $4k$ roots in the cyclic unit group because
$8k\mid q-1$. Different k have disjoint roots since the
order of C would have to equal two different values $2k$.
There are $a=4(N-1)$ lower-power roots and $b=4N$ target
roots. A lower-power hit guarantees passage at that q.
With no such hit the relative chance of passing q is

$$
\frac{1-b/(M-a)}{1-b/M}
=1-\frac{ab}{(M-a)(M-b)}
>1-\frac{1}{4(t-1/2)^2}.
$$

Independence gives a product of those lower bounds for
any complete record. Averaging over records gives the
same lower bound for every subset selected from them.
Write $T=2^{40}/(8N)=65536$. The product is at least
$1-D$, where D can be bounded by the sum of the deficits.
In every block of $W=3\cdot5\cdot7\cdot11=1155$ consecutive
t starting from T, at most 480 yield prime q since $8N$
is invertible modulo W. Bound each term by the first in
its block. With $x=T-1/2+jW$, the inequality

$$
x^{-2} < \frac{1}{W}
\left(\frac{1}{x-W/2}-\frac{1}{x+W/2}\right)
$$

telescopes over $j\ge0$. Thus $D<480/[4W(T-(W+1)/2)]$,
or 1.59944 parts per million. If a fraction f is selected,
the rejected fraction has relative survival at least $1-D$.
The two conditional rates average to one, so

$$
\text{selected relative survival}\le 1+D(1-f)/f.
$$

| Fraction selected | Upper bound on relative gain in parts per million |
| ---: | ---: |
| 1,548,532 / 4,093,353 | 2.629 |
| 5% | 30.390 |
| 1% | 158.345 |

The first fraction uses the planned job count as an illustrative
quota on the current inventory. Real selection also requires
survival to the later cutoff. The bound concerns expected
**screen survival** under the stated model. Terminal primality,
full residue information and correlations outside the model
require separate evidence.

The audit verified the exact ratio on all 1,052 nonempty
selection rules in four small examples. For $N=2$ and primes
17 and 97, there were 704 target survivors among 1,536 pairs
of units. With no lower-power hit the minimum ratio was
168/253. For $N=4$ with 97 and 193 the corresponding counts
were 14,080 of 18,432 with minimum 5,576/5,775. Including
zero residues passed the same tests. Taking every row with
at least one lower-power hit attains the complement bound
using the exact product in all four cases.

## Reproduction

Generate the two [40-bit inventories](gfn_family_four_even_census.md#replay)
and use the [pinned run13 environment](prime_thirteen_survival.md#reproduction).
The programs use a single low-priority CPU thread.

~~~sh
run13 gfn_family_four_transfer.py live.bin
run13 gfn_family_four_transfer_check.py check-live.bin
run13 gfn_family_four_transfer_reverse.py
run13 gfn_family_four_transfer_model.py live.bin
~~~

| M4 experiment | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Grid | 45.43 | 46.14 | 439,140,352 |
| Separate proof | 6.16 | 6.25 | 96,518,144 |
| Fresh intervals | 23.88 | 24.32 | 223,952,896 |
| Residue and selection audit, including target check | 5.71 | 5.86 | 716,849,152 |

These are measured run costs. Replays and inventory generation
are extra. Neither rule warrants a change to the 93,490.705158
conditional T4-year estimate. A direct screen has to justify its
own cost at the planned depth. The [existing price calculation](gfn_family_four_depth.md)
accounts for the additional screening windows. No GPU time,
Colab credits or prize-sized primality tests were used.
