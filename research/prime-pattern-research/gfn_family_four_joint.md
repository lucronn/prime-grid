# Joint screening and primality-test prices at supported widths

## Protocol · December 23, 2026

Test the 1% target from the [depth calculation](gfn_family_four_depth.md)
without extending the screen. Keep the [original 337-class
order](gfn_family_four_even_margin.md), [census and two sign
samples](gfn_family_four_even_census.md), all 49 depths, yield
1 and .99 and the same .500089126765061 delivery threshold.
Stress .99 on the proposed family alone. Include rounding,
retry, proof, verification, sorting and the original reserves.

* Split arithmetic between eligible mixed, eligible plain,
  fallback mixed and fallback plain rates. Charge the slower
  fallback on retries. Use running price maxima in the frozen
  order and justify the ten-job shortage debit. Require a
  separate Decimal replay of the costs and adjacent quotas.
* Test the [old 1.967854% stress](gfn_family_four_even_margin.md),
  a common 0.9% premium and a 0.7% premium on eligible mixed
  work alone with all other premiums at the old stress. Invert
  the last case for the largest mixed premium compatible with
  1% total savings, including the neighboring price check.
* Use the [worst wide/shared M4 panel ratio](gfn_family_four_mark.md#timing)
  applied to the old T4 window time solely as a sensitivity.
  Retain the larger proposal setup per started group of 64.
  Repeat with the portable width stress as a control.
* Reprice **both** plans from the two [archived T4
  comparisons](gfn_discovery_fingerprint.md) by source width.
  Split the last stratum at the sampler's actual boundary.
  Check on the third, separately instrumented allocation.
  Use the maximum scored time in each stratum and the original
  setup. Repeat with a full warmup per group and half-size
  groups. Treat any effect of replacing a global peak by
  different rates as a change of assumptions.

Only the incumbent screen has archived device times here.
Keep the old budget until a matched measurement validates a
change. Open no held-out candidate outcomes and use no GPU.

### Follow-up after the matched comparison

The 0.7% mixed scenario missed the stratified 1% target at
.99 yield by 1.92247 years. It paid the maximum earlier price
in 273 classes. An exploratory calculation with the original
exposure bounds and a different order released about 49.86
years at that quota. Check this one vector with directed
rounding and an independent reconstruction of every floor.
Preserve the original sampling events. Apply the same change
to all 49 depths for both yields and include the two setup
stresses. Treat this follow-up as exploratory.

## Result

At .99 relative prime yield, the proposed order cuts the
**conditional primary budget by 49.860298 T4-years** for the
85-bit comparison. The reduction is relative to booking every
job at the most expensive earlier class. Both quotas still have
1,554,825 jobs and 3,097,410 retry grants. The new order reuses
the original statistical bounds. It needs no new labels.

For the stratified screen and the proposed step rates, the
reordered plan costs **92,305.684199** versus **93,286.486897**
T4-years. The conditional reduction is 1.05139%, or 1.010626×.
The two most important unmeasured inputs are wide arithmetic
on T4 and the relative terminal prime rate. Under the portable
screen stress, the same arithmetic premium and yield save only
0.17797%. Retain **93,490.705158 conditional T4-years** for
.500089126765061 modeled discovery and proof.

### Pricing the same widths on both sides

The [sampler](gfn_discovery_fingerprint_t4.py) chooses one
window per width 71 through 80, two each at 81 and 82 and
one in each part of 83. Each window has $2^{22}$ positions.
The two scored repetitions share one start. The three
[archived trials](gfn_discovery_fingerprint.md) have 48 distinct
starts. Use arm 1 in the two fingerprint comparisons and arm
0 in the scaled comparison with rejection instrumentation.
The [analysis](gfn_family_four_joint.py) pins the three report
hashes. All times in the table are ms.

| Source | Setup | Warmup | Peak | Weighted means | Weighted peaks |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fingerprint 0 | 327.564197 | 73.734846 | 66.233978 | 57.591437 | 58.750930 |
| Fingerprint 1 | 331.695854 | 80.693103 | 70.374079 | 60.126582 | 61.055571 |
| Scaled 3, original arm | 323.049533 | 92.481200 | 63.867836 | 56.139767 | 56.484579 |

For $W$ total windows, count the intersection of $[2^{26},W)$
with each $[2^{b-45},2^{b-44})$. Split the last interval at
$5\cdot2^{36}$. The [incumbent](gfn_family_column_price.py)
has $W=442{,}688{,}211{,}600$ with 68,719,476,736 and
99,090,827,920 windows in the two parts of 83. The global
70.374079 ms peak came at width 77, about 0.97035% of its
late work. The maximum per stratum across the first two runs
covered all 14 corresponding maxima from the third. This small
sample gives a sensitivity, with no statistical upper guarantee
for a new device.

The proposal at $W=2^{39}$ covers widths 73–85 on the same
window index grid. The physical two-bit shift already enters the
candidate survival and quota model. For each transferred time
multiply by the [M4 wide/shared ratio](gfn_family_four_mark.md#timing)
434399/657836 once. Charge the timed sum times $25/16$,
then one setup per started batch. Use 353.919623 ms in the
incumbent and 420.461927094 ms in the proposal. The warm cases
add 92.481200 ms to both setups. The 64-launch group reflects
the two arms and repetitions in one archived process. It is a
production assumption. The short case pays setup and warmup
every 32 windows.

Replacing the global peak reduces the incumbent by 204.218261
years and the 85-bit proposal by 173.880799 years. Applying
the change only to the proposal would overstate its advantage.
Keep the incumbent's original depth fixed in this comparison.

### Arithmetic and simultaneous shortage bound

Write $s=v_2(C)$, $T$ for the upper job length and $b$ for the
lower full-span count. Use $M=(b-2s)1047024$, $P=(2s-1)1048234$
and $y=2^{21}s-1$. At the four prices $m,p,u,v$ in ms, the
primary arithmetic before the old checkpoint credit costs

$$
Mm+Pp+(T-y-M)u+(y-P)v .
$$

Scale the [base prices](gfn_family_four_step_margin.md) separately.
Require $u\ge m$ and $v\ge p$. Replace the prior retry step charge
once by $1.05\,G\,2^{20}\max(u,v)$ with $G$ grants. The named
mixed case multiplies the first price by 1.007 and the last three
by 498989671330/489359784594. The common case uses 1.009 on
all four. These are trial prices.

For an original prefix ending at class $i$, let $c_i$ be its
size, $f_i$ its mean survivor floor and $S_i$ its actual supply.
For any requested $n\le N=1620000$ put $h_i=(f_i-N)_+$.
With the [conditional variance rate](gfn_family_four_even_census.md)
$\nu$ the expected shortage below $t_i=\min(n,f_i)$ is at most

$$
\frac{w_i}{2}=\frac{\sqrt{\nu c_i+h_i^2}-h_i}{2}.
$$

Indeed $E(S_i-t_i)\ge h_i$. Apply Cauchy–Schwarz to the
absolute discrepancy and use that $\sqrt{V+x^2}-x$ decreases
in $x\ge0$. For class prices $C_i$ let $U_i=\max_{j\le i}C_j$.
The [packing charge](gfn_anchor_order.md#a-fixed-budget-for-cheapest-first-order)
is bounded by $\sum_i (w_{i-1}-w_i)U_i/(2C_1)$ with
$w_0=w_{337}=0$, by summation by parts.

For negative coefficients replace $U_i$ by the earlier class
that attained the maximum at multiplier vector (.99,1.03,1.03,1.03).
This raises the bound. Its numerator is now convex, its denominator
positive affine. At any convex combination of box vertices, the
ratio is bounded by the maximum vertex ratio. Checking all 16
vertices of $[.99,1.03]^4$ gives a total debit below 9.415628
jobs, including one for rounding and $\nu L/[4(f_{337}-N)]$
for overall shortage, $L=4093353$. Use ten throughout.

For the mixed-price cutoff hold the other three rates fixed and
round the remaining primary budget down to whole seconds.
At each trial rate fix the active price in every prefix.
The resulting affine bill underestimates the true charge until
the active classes agree. Use the largest affordable rate across
all 49 schedules as the next upper bound. At convergence the
[Decimal replay](gfn_family_four_joint_check.py) checks both
sides at a distance of $10^{-14}$ in multiplier.

| Screen | Best bits | Raw ms at 85 | Mixed premium limit, yield 1 | Limit at .99 |
| --- | ---: | ---: | ---: | ---: |
| Portable width stress | 84.375 | 83.605483 | 0.830217% | −0.366515% |
| Wide, global | 85 | 46.471202 | 1.937671% | 0.734584% |
| Wide, stratified | 85 | 40.082410 | 1.901141% | 0.697479% |
| Stratified, warm | 85 | 40.082410 | 1.894501% | 0.690784% |
| Stratified, warm, 32 | 85 | 40.082410 | 1.838582% | 0.634720% |

These cutoffs cover the original order. The new order below
is evaluated at one specific mixed premium.

### Recovering a fresh price order from the original sample

For each original prefix $i$ let $H_i$ bound its total negative
log survival, using the original Chernoff exposure and larger
of the two DKW cumulative bounds. For any new prefix $A$, let
$x_i$ count its cells inside original prefix $i$. Nonnegativity
gives the same $H_i$ bound on the intersection. Take the lower
convex hull of $(0,0)$ and $(x_i,H_i)$, retaining the lowest
ordinate at repeated abscissas. Each edge has length $d_j$ on
the horizontal axis and slope $a_j$. The mean survivor bound is

$$
 E S_A \ \ge\ \sum_j d_j \exp(-a_j).
$$

To see this let $Z_j$ be the actual sum of negative log
survival in the cells of edge $j$. The tangent to $\exp(-x)$
at $a_j$ gives contribution at least
$e^{-a_j}(d_j+d_j a_j-Z_j)$. At every contact the cumulative
sum of $d_j a_j-Z_j$ is nonnegative by the old exposure bound.
The weights $e^{-a_j}$ are nonincreasing. Summation by parts
proves the inequality. No empirical fraction was estimated in
a new order. The two Chernoff and ten original two-sided CDF
events still cost at most $22e^{-27}<10^{-10}$.

Round the caps upward in units of $2^{-80}$, construct the
hull with integer cross-products and enclose each exponential
with 224-bit Arb. Round each resulting count down. The Decimal
check used the unrounded caps and successively selected the
least slope among all remaining chords. All 337 ordered keys
and floors agreed, with final floor 1,844,326. The packing
bound is 2.489710 jobs and total debit 7.477177. Keep ten for
comparison. A separate four-block check over sizes 0, 2, 3
and cap increments 0, 1, 3 compared with all feasible integer
allocations of exposure by dynamic programming. All 6,480
nonempty cases passed and 2,115 improved the global bound.

### Conditional campaign totals

| Screen | Incumbent | Mixed at .99, original order | New order at .99 | New order at 1 |
| --- | ---: | ---: | ---: | ---: |
| Portable | 93,490.705 | 93,374.641 | 93,324.316 | 92,407.054 |
| Wide, global | 93,490.705 | 92,529.425 | 92,479.565 | 91,569.072 |
| Wide, stratified | 93,286.487 | 92,355.544 | 92,305.684 | 91,395.191 |
| Stratified, warm | 93,306.754 | 92,380.715 | 92,330.854 | 91,420.362 |
| Stratified, warm, 32 | 93,404.585 | 92,520.320 | 92,470.460 | 91,559.967 |

At 85 bits the nominal and stressed primary quotas cost
2,721,320,528,801 and 2,748,856,127,308 funded seconds before
sorting. They release 49.362291 and 49.860298 years relative
to the original prefix maxima. The short-batch .99 case has
only 0.079129 year of room for a 1% saving. Repeating the 49-depth
optimization with an extra 2 µs per proposal window leaves
0.024696 year. At 3 µs the target is missed by 0.002520 year. The common 0.9%
arithmetic case at .99 with stratified prices and 64 launches
costs 92,396.583584 years, a 0.95395% reduction.

The physical screen, step rates and terminal yield still need
matched tests. Reordering tightens the budget for a fixed quota.
It supplies no evidence that a candidate is likelier to be prime.

## Reproduction

Use the [offline environment](gfn_family_four_step_margin.md#reproduction),
[public inputs](gfn_family_four_even_census.md#replay) and the
published directory containing the three archived T4 runs.
The full replay includes both adjacent quota and price checks.
The final single-threaded M4 run used 11.52 CPU seconds, 11.57
elapsed and 227,950,592 resident bytes at peak. Development and
small control runs are additional. No GPU time or Colab credits.

~~~sh
census=../experiments/even-census
python -B gfn_family_four_joint.py "$census/live.bin" "$census/ranks.bin" "$census/check-ranks.bin" \
  ../experiments/short-transform-332268407/race
~~~
