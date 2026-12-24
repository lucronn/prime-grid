# Does sharing the fourth-power screen save work on the device?

## Protocol before the combined build · December 24, 2026

The [grouped screen](gfn_family_four_roots.md) cut 159 starting
powers to 96. In serial replay it saved 23.92% of CPU time. A
device could lose the benefit to another 30,072 bytes of plan,
three barriers and partially occupied warps. Compare three arms
on the same supervised T4. Use 0 for the deployed fingerprint,
1 for the 159-power screen, 2 for the 96-power screen. Compare
1 and 2 to isolate grouping. Compare 0 and 2 to recalibrate the
fourth-power proposal against the existing search cost.

* Use the [earlier paired protocol](gfn_family_four_wave.md#device-comparison-frozen-before-requesting-hardware).
  Preserve the pinned control sources, 320-thread joins and all
  2,675 keys on each side. The fourth-power arms share the same
  gate. Use multiplier 20 in the synthetic controls and measurements.
  Keep the released small incumbent controls and 14 sets of
  independent reference results, including every probe count.
  Require the same passes, hits, probes and key digests for both
  fourth-power arms. Repeat all control builds in the serial
  sanitizer before requesting hardware.
* Warm each arm once at $3\cdot2^{57}$. Use windows(8), 16 distinct
  windows of $2^{22}$ positions, two visits per arm per window.
  Give the two fourth-power arms order (1,2) for zero-based
  indices 0 and 1 mod 4, (2,1) otherwise. Insert 0 before them
  when the schedule bit is zero, after them otherwise. Mirror the
  three visits. Record clocks and temperatures before and after
  each group. Retain every window. Flag readings below 74 °C
  when considering extrapolation to sustained service.
* Require the isolated worker build, 42 serialized controls,
  independent gate checks for the first full window and exact
  agreement within each scored window, including repeated
  positions on each arm. Require at least one probe per full
  window, two resident blocks per kernel and lower grouped
  elapsed totals overall, in each half and in both orders for a
  positive short device result. Report wins and each width.
  Use the existing zero-balance supervisor for a single 150-second
  work window. End this device study on unavailability or a failed
  check. Reserve windows(9) for a separate allocation.
* Price all 49 depths and both terminal yields against the
  [matched control](gfn_family_join_height.md) at .500089126765061
  modeled delivery. On each fourth-power arm use the maximum of
  pooled ratio to arm 0, worst width ratio, scored peak divided
  by 70.374079 ms and total setup divided by .353919623 seconds.
  Apply this multiplier to the timed late and setup charges.
  As a second sensitivity use the measured ratio of sums in
  each of the [14 strata](gfn_family_four_joint.md), preserving
  the two reserves and charging the greater of measured and
  .353919623 seconds per started 64 windows. Include retries,
  screening, proof and independent verification. Test static
  arithmetic, then the [cold mixed pilot](gfn_family_join_pilot.md)
  pooled and adverse transfers with setup overrun. Verify
  adjacent job scores, integer time totals and independent costs.
  The static case isolates screening. The pilot-based scenarios
  remain conditional on the transfer of short-run measurements.
* Use a single low-priority M4 numerical thread. No new target
  outcomes. A change in the working estimate requires replication,
  sustained performance and support for the prime-rate assumptions.

### Follow-up before inverting the price and testing statistical power

The group of 96 lost all 32 visits to the separate 159. The
159 version saved 1.1671% at nominal relative prime yield and
.1863% at .99 under the width-specific prices and pooled mixed
timing. The adverse timing reversed the saving at .99.
Compute what evidence could actually settle that difference.

* Use arm 1, both screen prices and the two measured mixed
  scenarios, with the existing fees. Find the lowest relative
  yield in parts per million that matches the terminal bill,
  and separately the lowest that saves 1%. Test all 49 depths.
  Verify both sides of each affordable job cutoff, the delivery
  threshold and all earlier quotas on the losing side. Include
  the two height and survival adjustments used in the original
  terminal model. Preserve the protected data and the original
  search budget.
* As an optimistic information check, condition on screening
  information and suppose independent prime labels with
  probabilities $y p_i$, fixed known $p_i$ bounded by the
  nominal rate for the shortest admissible job at 85 bits.
  Give the observer all 4,093,353 labels. Test .99 versus 1
  and the nominal rate against each break-even boundary, with
  size .05 and desired power .80. Bound power by reducing
  the observation to a binomial experiment, and bound the
  required sample by binary relative entropy. Check the
  binomial tails by independent summation. This tests a
  common yield multiplier under stated assumptions. Different
  predictors could target stronger variation among candidates.
  Use a single low-priority CPU thread and no new device trial.

### Dependence check before calculating the power bound

Extend the independent-label check to the existing conditional
gate model. Allow arbitrary dependence inside a single gate subject
to the two-row cap. Use the full vector of labels and compare the
probability of any randomized test before and after replacing
one gate, matching all single-row probabilities. Inflate the
nominal upper rate by 1.000251 for a possible 250 ppm log error
in this extension. Condition only on a fixed, yield-independent
screen history. Check the replacement estimate on finite laws,
including triple strikes.

## T4 result

**The separate 159 starts beat the grouped 96 on every timed
visit.** Combining starts reduced serial CPU time but increased
T4 elapsed time by 3.29958%. The incumbent ran fastest in
each of the 32 triples. These are two visits to each of 16
windows on one device. The 32 comparisons share data and
hardware.

The [driver](gfn_family_four_trio.py) built a single package
from the pinned original source and the grouped plan. The
[coordinator](gfn_family_four_trio.cuh) ran the unchanged
incumbent on its own grid. On the fourth-power grid the two
arms have identical screening semantics. Synthetic multiplier
20 replaces the physical 4 on these device windows to protect
unknown outcomes. The [public census](gfn_family_four_even_census.md)
contains the physical 40-bit screen of
$P=(4z^4)^{2^{21}}+1$. This timing experiment produced zero
new labels for those 4,093,353 candidates.

| Measurement | Incumbent | 159 starts | 96 starts |
| --- | ---: | ---: | ---: |
| Distinct positions | 67,108,864 | 67,108,864 | 67,108,864 |
| After small-prime mask | 8,355,864 | 8,354,985 | 8,354,985 |
| After gate | 2,505,897 | 2,440,735 | 2,440,735 |
| Exact probes | 37,109 | 52,747 | 52,747 |
| Scored time including both visits, s | 1.881438551 | 2.334205208 | 2.411224127 |
| Peak scored visit, ms | 64.675558 | 80.676155 | 82.414568 |
| Warm-up, ms | 102.748073 | 90.647517 | 71.107856 |
| Join registers per thread | 80 | 74 | 74 |
| Join shared bytes per block | 32,756 | 32,388 | 32,388 |

The join kernels had two resident blocks each, the gates
three. All had zero local bytes. The grouped penalty was
3.623% when 159 ran first and 2.975% when 96 ran first.
It was 3.306% in the first half and 3.293% in the second.
The two fourth-power joins had the same occupancy. Timing
alone cannot tell how much of the loss came from barriers,
memory access or scheduling.

| Physical fourth-power bits | 73 | 74 | 75 | 76 | 77 | 78 | 79 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Grouped time increase, % | 2.728 | 2.240 | 2.738 | 3.127 | 2.681 | 2.721 | 4.841 |
| Physical fourth-power bits | 80 | 81 | 82 | 83 | 84 | 85 | |
| Grouped time increase, % | 3.526 | 3.502 | 2.820 | 3.392 | 4.036 | 3.685 | |

All 42 small controls agreed with their independent results,
including 461 hits for each fourth-power arm on its first
control. The [scorer](gfn_family_four_trio_score.py) checked
the first full gate independently, repeated outcomes, probe
counts and the complete mirrored schedule. All full windows
made probes and had zero hits. The public log has 32 sensor
readings, 1,425–1,560 MHz and **45–52 °C**. Every reading was
below the 74 °C threshold for interpreting sustained performance.
Retire this grouping on the measured T4 path. Keep the other
schedule available for an independent test of a revised design.

## Repricing the search

The [price calculation](gfn_family_four_trio_price.py)
reads the [raw trial](gfn_family_four_trio.txt) twice. Integer
nanosecond sums matched the scored Decimal times. Relative
to the incumbent the 159 and 96 screens cost 1.240649 and
1.281585 times as much in the sample. Worst-width ratios
1.275325 and 1.309521 set both uniform prices. Counting warm-up
in the absolute peaks would raise the 159 peak ratio to
1.288081, a sensitivity outside the scheduled uniform price.
The shared setup was 359.126912 ms.

The width-specific calculation uses each stratum's ratio
of sums times 70.374079 ms, with the 25/16 time reserve and
359.126912 ms per started group of 64. It weights by actual
windows needed through the cutoff. At 84.3125 bits, 59.75%
of late windows are in the last two bit widths, which supply
four of 16 measured windows. Both comparisons use the same
[terminal control](gfn_family_join_height.md) of 1,578,848
primaries, 3,145,151 retry grants and 93,289.870675 conditional
T4-years. These prices include the early screen, ordering,
recovery, proof and independent replay. All 49 depths use the
same delivery target of .500089126765061.

| Mixed timing | Relative yield | Screen prices | Depth, 159 | Jobs, 159 | 159 years | 96 years | Years saved by 159 vs control |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Static | 1 | Width-specific | 84.3125 | 1,549,682 | 92,165.805 | 92,219.201 | 1,124.065 |
| Static | 1 | Uniform | 84.25 | 1,550,835 | 92,222.279 | 92,263.179 | 1,067.591 |
| Static | .99 | Width-specific | 84.375 | 1,564,182 | 93,080.403 | 93,134.517 | 209.467 |
| Static | .99 | Uniform | 84.3125 | 1,565,345 | 93,137.486 | 93,178.840 | 152.384 |
| Pooled | 1 | Width-specific | 84.3125 | 1,549,682 | 92,201.117 | 92,254.539 | 1,088.754 |
| Pooled | 1 | Uniform | 84.25 | 1,550,835 | 92,257.617 | 92,298.517 | 1,032.254 |
| Pooled | .99 | Width-specific | 84.375 | 1,564,182 | 93,116.041 | 93,170.181 | 173.830 |
| Pooled | .99 | Uniform | 84.3125 | 1,565,345 | 93,173.150 | 93,214.530 | 116.721 |
| Adverse | 1 | Width-specific | 84.375 | 1,548,532 | 93,081.678 | 93,135.700 | 208.192 |
| Adverse | 1 | Uniform | 84.3125 | 1,549,682 | 93,138.669 | 93,180.049 | 151.201 |
| Adverse | .99 | Width-specific | 84.375 | 1,564,182 | 94,005.043 | 94,059.834 | −715.172 |
| Adverse | .99 | Uniform | 84.3125 | 1,565,345 | 94,062.803 | 94,104.834 | −772.932 |

The [mixed arithmetic pilot](gfn_family_join_pilot.md) supplies
the pooled 0.641926% and adverse 1.691609% premiums and a
98.298656 ms setup overrun. Each uses the static premium on
other steps. Its thermal and drift checks failed. In the pooled,
width-specific nominal case, the 159 plan would avoid 29,166
primary tests, with 3,087,190 retry grants. Its adjacent scores
are .5000889082359542 and .5000891323864701. It would save
1.167065% or give a 1.011808× speedup. Grouping would add
1,153 tests and 53.422 years in this case. Across all cases
grouping saves zero tests at best and adds up to 1,164.

## How close must the prime yield be?

The [yield calculation](gfn_family_four_trio_yield.py) gives
the first passing relative rate on a one-part-per-million grid.
It charges the separate 159 starts. The entries describe the
prime probability per surviving candidate relative to the
assumed rate within this family. Every rate is conditional
on the [terminal assumptions](gfn_family_join_height.md#what-field-grh-changes),
including field GRH, the higher-coordinate model and the
last thinning probability.

| Arithmetic | Screen prices | Match control | Depth | Save 1% | Depth |
| --- | --- | ---: | ---: | ---: | ---: |
| Pooled | Width-specific | 98.8123% | 84.375 | 99.8284% | 84.3125 |
| Pooled | Uniform | 98.8739% | 84.3125 | 99.8906% | 84.25 |
| Adverse | Width-specific | 99.7728% | 84.375 | 100.7988% | 84.3125 |
| Adverse | Uniform | 99.8351% | 84.3125 | 100.8617% | 84.25 |

At each depth the price increases with quota. Class charges
are positive, retry grants are nondecreasing, and each extra
arithmetic charge is a nonnegative sum of largest costs up
to that quota. Find the last affordable integer by bisection.
Independent Decimal prices check that integer and the next one.
At fixed quota the height chord increases with rate $p$. Its
form is $F-(1-p)^k(F-u(p))$ with $0\le u(p)<F$ increasing,
where $F$ is the fill floor. For the alternative using the
tallest available jobs, the derivative is
$k r(1-pr)^{k-1}-10H/B_{\min}$, where $r$ is the maximum
height H divided by the mean height of the tallest k jobs.
It is positive on these recovery prefixes. Here $1\le r<1.004$,
$p<5\cdot10^{-7}$, and $700{,}000<k\le1{,}670{,}000$ allowing for gaps
up to 800,000. The recovery
weights are nonnegative. Thus the first passing ppm can be
found by bisection. On the losing side use the [earlier
quota exclusion](gfn_family_join_height.md#quota-and-scope-checks)
to cover grant jumps. Independent recovery sums and height
credits check both sides at all 392 cutoffs.

## Can the existing prime labels resolve this difference?

Consider a one-sided test with a 5% false-positive allowance.
At a true yield of 100%, its chance of rejecting a 99% yield
is **at most 5.167%** under the model below, even with every
primality result on the grid. This is statistical power to
distinguish two rates. The discovery probability is a different
event. For example, the nominal campaign targets about a 50%
chance of delivering at least one prime.

### Independent labels

Condition on a screen history whose law is the same at both
rates. Give an observer every binary prime label in a list
of $M=4{,}093{,}353$ distinct products. Assume the labels are
independent with probabilities $y p_i$ where $y$ is a common
relative yield and the known $p_i$ are in $[0,h]$. Allow zero
for any excluded candidate. Assume the optimistic cap

$$
h=1.781073\cdot85/332192807.
$$

This cap is an extra statistical assumption. It gives even
the full shallow inventory fewer than 1.87 expected primes at
nominal yield. A lower bound on a prime rate alone cannot
supply this assumption.

Draw $X\sim\mathrm{Binomial}(M,yh)$. Select X uniformly
random distinct positions and retain each selected i with
probability $p_i/h$ independently. The resulting labels have
the required distribution and both simulation steps are
independent of y. Hence the full count experiment is at least
as informative as any adaptive reading of the labels.

The likelihood ratio increases with X when testing the lower
rate against the higher. The optimal randomized test rejects
for $X>4$ and rejects with probability
$(.05-\Pr_0(X>4))/\Pr_0(X=4)$ on a tie. The script verifies
that the latter lies between zero and one for each comparison.
It cross-checks a direct sum up to 4 against regularized
incomplete beta intervals. For .99 against 1 the power ceiling
is .051662054085. At each of the eight thresholds above, using
the farther endpoint of the ppm bracket against 1 puts the
power ceiling below .052. Each test uses the lower rate as
its null, even when the higher rate exceeds 1.

To reach power .80 at size .05, binary relative entropy D
and data processing require, even for the cap experiment,

$$
M\ \ge\ \left\lceil
  D(.80\parallel .05)/D(h\parallel .99h)
\right\rceil=83{,}106{,}607{,}558.
$$

This necessary count concerns *estimating a 1% difference*
from independent yes/no labels. An interval calculation
encloses the quotient before rounding. A deterministic
composite rule, a stronger enrichment on a selected subset,
or additional evidence bearing on the yield can change the
experiment.

### Dependence inside a screening gate

Use the [conditional gate assumptions](gfn_family_four_adaptive_rank.md#synthetic-law-and-scope-of-adaptation)
after a common fixed screen in the range 82–85 bits. Raise h by
a factor 1.000251 to cover a 250 ppm log increase. Assume the
same marginal form $yp_i$ under this cap. Let $T=2^{58}$,
$B=256$, and $\rho=1-1/T$. Each remaining gate $t\ge T$
has one-row strike probabilities at most $1/t$ and two-row
probabilities at most $B/t^2$. Gates are independent across t.
The final independent row coins are independent of the gates.

Replace gates one by one by row-independent versions with
the same marginals. Freeze all other gates and the coins.
Take any test function with values in $[0,1]$ and let R
be the set of rows still eligible to succeed. Treat the
function as $f(S)$, where $S\subseteq R$ is the set struck
at this gate. Subtract

$$
 f(\varnothing)+\sum_{i\in S}(f(\{i\})-f(\varnothing)).
$$

The subtracted term has the same expectation before and after
replacement. The residual vanishes for size zero and one.
For size $s\ge2$ its absolute value is at most $s\le 2\binom{s}{2}$.
Thus a gate changes the expected test result by at most
$2(B+1)E\binom{|R|}{2}/t^2$. This covers arbitrary tests of
the entire label vector, including configurations where three
or more rows are struck together.

For any other gate j the pair survival probability divided
by the product of the single survivals is at most
$1+B/(j^2\rho^2)$, including already replaced gates.
Removing t costs at most $\rho^{-2}$ on the product of the
two marginal probabilities. Sum $1/t^2$ by the integral bound
$1/(T-1)$. For $y\le1.06$ the total variation distance to the
independent label law is at most

$$
 \frac{2(B+1)\binom M2}{T-1}
 \left(\frac{1.06 h}{\rho}\right)^2
 \exp\left(\frac{B}{(T-1)\rho^2}\right)<5\cdot10^{-15}.
$$

The code checks the one-gate inequality for 512 ordered triples
of equally weighted strike masks on three rows. Allow the
last error in the null size and add it again to the resulting
power. With the larger cap the .99 versus 1 ceiling is
.051662371694. This bound assumes a common screen history
distribution and the two-row gate model. It applies to the
terminal labels alone given that history.

## Research decision and replay

Keep **93,490.705158 conditional T4-years** as the working
estimate. The favorable comparison relies on two cold pilots
and an unverified prime-rate model. The [13-cell tests](prime_thirteen_four_alias.md)
also point in opposite directions at the two reduced powers.
The next device question is the cost of sustained mixed
squaring at full size. Existing independent reference work
could warm the device before scoring. The yield calculation
limits the evidence available from running full tests merely
to settle a small global yield difference.

The [EFF award](https://www.eff.org/awards/coop) for at least
100 million decimal digits is $150,000. Priority among valid
claims uses the earliest verifiable discovery. A claim needs
a specific integer, a deterministic proof, full disclosure
and prior publication in an accepted refereed journal.
[Official rules](https://www.eff.org/awards/coop/rules)

Use the [pinned environment](gfn_direct_sass.md#reproduction)
with google-colab-cli 0.8.1, Clang for the preflight and the
[three census files](gfn_family_four_even_census.md#replay).
Use a single numerical thread. These commands run offline.

~~~sh
nice -n 19 python -B gfn_family_four_trio.py
nice -n 19 python -B gfn_family_four_trio_price.py live.bin ranks.bin check-ranks.bin --trial gfn_family_four_trio.txt
nice -n 19 python -B gfn_family_four_trio_yield.py live.bin ranks.bin check-ranks.bin
~~~

The isolated worker, sm_75 frontend and serialized UBSan
controls passed. The scorer checked two simulated schedules
and rejected 74 damaged records. Encoded payload 819,440 bytes.
Source manifest SHA-256
**2a41dd197458108d1ee40c0318d256bacd6233a45f1789233594bd16552a4a32**.
The 17,454 public trial bytes match the verified report exactly.
Trial SHA-256
**1fd9d5d92bb599b1084ff29529f7db0d509229c28d4c42bc20f11810fb90a593**.

One supervised free T4 assignment used 11.063 s for the build
and 8.296 s for the trial. The local supervisor received the
report at 28.443 s and confirmed release at 28.993 s with
nine meter checks. Estimated usage .010631 CU, metered zero.
The final meter showed zero balance, rate and assignments.

| M4 task | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Preflight | 7.98 | 8.71 | 186,449,920 |
| Request including repeat preflight and verification | 15.02 | 41.29 | 186,712,064 |
| Separate report verification | 6.12 | 6.29 | 135,708,672 |
| Screen prices | 25.36 | 25.95 | 418,365,440 |
| Yield and statistical power | 28.87 | 29.15 | 431,587,328 |

Development runs and additional replays are extra.

From the public checkout, using the independently generated
check-live.bin and the two rank streams, the 145 price output
lines and 12 yield output lines matched exactly. These runs
used 25.04 CPU / 25.64 wall seconds and 28.82 CPU / 29.27 wall
seconds respectively. Both replays use the same T4 recording.
