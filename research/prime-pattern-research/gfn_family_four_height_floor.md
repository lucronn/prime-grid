# Inverse-height quotas for the two public prime inventories

## Protocol · December 23, 2026

The [incumbent price](gfn_family_intervals.md) and
[fourth-power comparison](gfn_family_four_joint.md) use the same lower
prime probability at 333,192,839 bits. The [earlier height
sensitivity](gfn_discovery_height_blocks.md) used the maximum observed
height on a 41-bit inventory. The [inverse-height study](gfn_height_gain.md)
also used valuation credits on a different family. Test the extra
assumption of an inverse bit-length lower bound on **both** current
inventories before attributing any relative improvement to the proposal.

An exploratory 85-bit calculation on the fourth-power inventory used
the tallest possible distinct jobs in descending blocks of 1,024 and a
union bound for missing positions. It gave 1,538,011 nominal jobs and
1,553,539 at .99 yield. Reproduce these first, then test the following
refinements before examining new quota or price results.

* For B, keep the public 42-bit ranks, all 16 deadlines including the
  original final rank, and the 82.6875-bit screen. Compare the tallest
  distinct jobs against a bound using the actual rank limits of each
  block. Reconstruct bit lengths by directed integer floors. Price each
  new list by the existing distinct primary maximum and full tariff.
* For the fourth powers keep the 40-bit census, 85-bit screen, two
  published sign samples and transferred 337-class order. Try a
  stronger expected total credit using the minimum height saving per
  price prefix, its survivor floor, its existing variance bound and the
  packing shortage. Compare to the direct distinct-height calculation at
  each of the 13 recovery checkpoints. Retain the 0.7% eligible mixed
  premium and previous stress elsewhere. Use the wide global comparison
  with the original screen price for B. Report the previously priced
  stratified comparison at the same widths separately when available.
* Apply the same .500089126765061 target to the two nominal controls
  and stress .99 on the proposed family. Keep the original screen,
  retry, proof, incident, verification and sorting charges. Check both
  neighboring quotas and test the inequalities on small examples with
  vacancies. Compare changes in job counts and modeled time. Keep the
  original campaign estimate absent independent support for the new
  marginal assumption.

Run on one low-priority local thread. Use only previously released
data. Keep later screens and candidate outcomes sealed.

### Follow-up after the first quota calculations

The direct fourth-power screen bound reproduces both exploratory quotas.
Using the maximum height in each earlier price prefix changes no quota.
For a second certificate, use the exact funded primary budget to penalize
an expensive tall job. For each nonnegative coefficient bound the
discounted height by its maximum over the 337 classes. Try reciprocals
of the four step rates and the exact price-envelope contact at the
mean affordable price. Track the lost height credit on missing jobs.
Keep the better valid lower bound separately at every checkpoint.

The published B probability rounds upward to the common 15-place
threshold. Check the original charge and permit a one-job increase
at the last rank for a strict unrounded comparison.

The four single-rate lines gave only 84,000–122,000 bits per job,
below the distinct-height estimate. Also test a layer-count version
of the prefix bound. At each height threshold subtract at most the
number of taller shallow jobs in a price prefix from its guaranteed
selected count. Maximize across prefixes before summing the layers.
If this improves the quota, verify small examples and retain this
bound for the funded comparison.

## Results

Giving both inventories the inverse-height assumption reduces the
projected number of full tests by **3,589 on B** and **1,551 on the
nominal fourth powers** at their respective fixed screen depths.
The price advantage of the fourth powers shrinks. In the .99
relative-yield case with stratified prices it falls from 1.05145%
to **0.92845%**. The [published incumbent](gfn_family_intervals.md)
remains 93,490.705158 conditional T4-years under the earlier model.

The published B quota of 1,582,313 reproduces 93,490.705158
T4-years and a score of .50008912676506052540977. Rounding to
15 decimal places gives .500089126765061. Requiring that decimal
as an exact threshold adds one job and two grants to B. The
following control pays for that additional job.

| Inventory and floor | Jobs | Retry grants | Score one job earlier | Score at quota |
| --- | ---: | ---: | ---: | ---: |
| B uniform | 1,582,314 | 3,152,039 | .5000891267650605 | .5000893463835363 |
| B tallest | 1,578,853 | 3,145,161 | .5000891095255526 | .5000893296962668 |
| B prefix | 1,578,725 | 3,144,906 | .5000891127600489 | .5000893327281884 |
| Fourth uniform | 1,539,276 | 3,066,510 | .5000889272278767 | .5000891529905541 |
| Fourth tallest | 1,538,011 | 3,063,996 | .5000890464896366 | .5000892725385968 |
| Fourth prefix | 1,537,725 | 3,063,428 | .5000890500613700 | .5000892760288480 |
| Fourth .99 uniform | 1,554,825 | 3,097,410 | .5000890777089398 | .5000893012131269 |
| Fourth .99 tallest | 1,553,539 | 3,094,855 | .5000889363397222 | .5000891601291354 |
| Fourth .99 prefix | 1,553,265 | 3,094,310 | .5000890747864003 | .5000892983066305 |

Each crossing checks the selected integer and its predecessor.
At every checkpoint the prefix rule keeps the largest valid floor
available, including the tallest-job floor. The .99 multiplier
applies to the alternative alone as in the
[joint comparison](gfn_family_four_joint.md). The screen depths
stay fixed at 82.6875 and 85 bits throughout.

### Prices at the matched target

The portable and wide rows use the same global incumbent price.
The fourth-power step rates use the trial 0.7% eligible mixed premium
and the original 1.967854% premium on the three remaining rates.
The portable sensitivity uses the width-stress estimate of 83.605483
ms per late window. Its result compares the fourth powers at the
fixed 85-bit depth. Optimizing that depth can change the ranking.
The wide and stratified scenarios transfer the
observed M4 ratio to archived incumbent timings. All prices below are
conditional T4-years under the existing setup and recovery assumptions.

| Screen and floor | B | Fourth | Fourth .99 | Saving at .99 | Speedup at .99 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Portable uniform | 93,490.763123 | 92,579.738804 | 93,490.231540 | 0.000569% | 1.000006× |
| Portable prefix | 93,282.741276 | 92,488.922024 | 93,398.881219 | −0.124503% | 0.998757× |
| Wide uniform | 93,490.763123 | 91,569.072263 | 92,479.564999 | 1.081602% | 1.010934× |
| Wide prefix | 93,282.741276 | 91,478.255483 | 92,388.214678 | 0.958941% | 1.009682× |
| Stratified uniform | 93,286.544862 | 91,395.191464 | 92,305.684199 | 1.051449% | 1.010626× |
| Stratified prefix | 93,078.523016 | 91,304.374683 | 92,214.333879 | 0.928452% | 1.009372× |

The inverse-height sensitivity releases 208.021847 modeled T4-years
on B and 90.816780 on the nominal fourth powers. Nearly all the B
effect already follows by bounding the tallest jobs. This calculation
uses an additional marginal assumption. The
[existing reduced panels](gfn_family_four_yield.md) have uncertainty
larger than the proposed gain. The differences quantify the sensitivity
of the budget to that assumption. Timings and terminal yield still
require independent evidence.

## Lower bounds used in the replay

Put $H=333192839$, and let $p$ be the common benchmark probability
at H including the chosen yield multiplier. For a retained job with
actual bit length $B_i$, assume a lower marginal $pH/B_i$. Use the
same [post-screen replacement model](gfn_prime_dependence.md) to
bound the probability of success on the entire list. Lower bounds
below concern the independent flags before debiting the existing
replacement error. Let n be the quota, T the funded count of
distinct jobs that reach the list, and L the existing expected
shortage bound. Then $E(n-T)\le L$ and $E\min(k,T)\ge k(1-L/n)$
at each of the 13 [recovery checkpoints](gfn_prefix_recovery.md).

### Distinct heights

Pad the first $\min(T,k)$ positions to k with unused shallow jobs.
Only their lengths enter this comparison. For any upper bound $S_k$
on the sum of the k tallest lengths, convexity of the reciprocal
and the arithmetic–geometric mean inequality on the miss factors
give the following floor for a hit by k.

$$
1-\left(1-\frac{pHk}{S_k}\right)^k - L\,\frac{pH}{B_{\min}}.
$$

For padding, assign the artificial jobs independent rates exactly
$pH/B_i$ and subtract a union bound for their hits. Use the lower
rates for real jobs by monotonicity. There are always enough shallow
jobs to pad the list. B uses the exact sorted 42-bit inventory
lengths in the range 332,192,807 to 332,825,253. For the fourth
powers the public 40-bit list is sorted by z. Replace each descending
run of 1,024 heights by its largest. Its endpoints are 332,193,014
and 333,190,974. The lengths are $1+\lfloor2^{21}\log_2 C\rfloor$
because C is even. The B calculation sums two fixed-point logarithms
with 32 fractional bits, checking that the two discarded remainders
cannot change the integer part. The fourth-power calculation uses
the existing Arb routine.

### Expected credit at an ordered prefix

Write $d_i=H-B_i$, $G=H-B_{\min}$, $a=p/[H(1-p)]$ and
$X=\sum_{i\le\min(k,T)}d_i$. The extra log hit rate satisfies

$$
\log\frac{1-p}{1-pH/(H-d_i)}\ \ge\ a d_i.
$$

Its derivative is increasing from a at zero. For a packed prefix
of t jobs the hit probability is at least
$1-(1-p)^t+(1-p)^k(1-e^{-aX})$. Use the two concave chords on
$[0,k]$ and $[0,kG]$. For any $D_k\le E X$, the resulting floor is

$$
(1-L/n)(1-(1-p)^k)
 +(1-p)^k\frac{1-e^{-akG}}{kG}D_k .
$$

On B each original slot has a maximum height given by the tallest
job inside its admitted rank. The first k slots contribute the sum
of their guaranteed discounts less $LG$ for expired positions.
After compression the earliest k retained jobs contain every filled
slot from the first k. All 16 original deadlines remain valid.

For the fourth powers let $S_j$ count survivors through price class
j, $f_j$ be the [transferred mean floor](gfn_family_four_joint.md)
and $g_i=H-(\mathrm{top}_i+39)$ be the class's guaranteed discount.
The class builder rounds up $\lfloor\log_2(C^N)\rfloor-38$, so adding
39 bounds the full bit length. The first k retained jobs include
$\min(k,T,S_j)$ from this prefix. By the absolute deviation bound
and the [existing uniform covariance estimate](gfn_family_four_even_census.md),

$$
 E\min(k,T,S_j)
 \ \ge\ \min(k,f_j)-\tfrac12\sqrt{0.874093\cdot4093353}-10
 \ \ge\ \min(k,f_j)-956 .
$$

Indeed $E\min(k,S_j)\ge\min(k,E S_j)-\tfrac12 E|S_j-E S_j|$.
Discarding any packed shortfall costs at most another L in
expectation. The simple rule takes the running minimum of the
$g_i$ as the per-job credit, integrates it over cumulative floors
and subtracts the worst prefix error times the first credit.

For a stronger bound fix a positive threshold d. Let $A_j(d)$
count all shallow jobs in classes through j with $g_i<d$.
At least the following expected number of the first k retained
jobs has discount at least d.

$$
m_k(d)=\max\left(0,\max_j\{\min(k,f_j)-956-A_j(d)\}\right).
$$

For successive distinct positive $g_i$ values $d_1<\dots<d_s$
take $d_0=0$ and $D_k=\sum_r(d_r-d_{r-1})m_k(d_r)$. Each layer
uses a deterministic lower bound on an expectation. Prefixes can
differ between layers because the original exposure bounds are
simultaneous. No independence across price groups is needed.
At the original nominal quota the simple path gives 195,220 bits
per job and the layers give 336,397. At .99 they give 193,286 and
334,552 respectively.

A separate check uses only a budget A and per-class prices $c_i$.
For $\lambda\ge0$ and t purchases the sum of discounts is at least
$t\min_i(g_i+\lambda c_i)-\lambda A$. Even at t equal to the full
quota, the best guarantee over all such lines is 121,048 bits per
job nominal and 115,706 at .99. The lower convex hull of
$(c_i,g_i)$ gives the exact supporting line at mean price $A/n$.
The reciprocal fallback mixed rate attains both optima. The stronger
layer calculation supplies the pricing results above.

## Reproduction

Use the [public 40-bit files](gfn_family_four_even_census.md#replay)
and the [offline environment](gfn_family_four_step_margin.md#reproduction).
The [driver](gfn_family_four_height_floor.py) regenerates the public
B inventory only through 42 bits. The default archive path comes from
the existing replay module. From the public research directory,
use its sibling experiments archive for the three stratified reports.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
nice -n 15 python -B gfn_family_four_height_floor.py \
  live.bin ranks.bin check-ranks.bin \
  --race ../experiments/short-transform-332268407/race
~~~

The final Apple M4 run used 10.41 CPU and 10.79 wall seconds,
445,349,888 bytes peak RSS. All 5,184 finite prefix checks passed,
including nonmonotone heights and missing jobs. The calculation used
published inputs and archived timings only.
