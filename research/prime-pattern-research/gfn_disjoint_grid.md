# Two disjoint smooth lists for generalized Fermat prime discovery

## Protocol · December 21, 2026

Use \(N=(2D)^{2^{23}}+1,\ D=xy\) and the [shift-one order
proof](gfn_symmetric_carry.md). The [symmetric search](gfn_symmetric_grid.md)
forms both orientations of 3,782 axes and needs only one per
unordered pair. Compare a rectangle with no swapped pair. Require
the same 3,800,000 shallow survivors and 79-bit supply model so
the same proof, check and discovery assumptions can be used.

* Freeze all odd integers coprime to three with at least two distinct
  prime factors, all at most 1,489, in X=[632161,659273] and
  Y=[659293,686495]. An independent design predicted 2,399 axes
  in each list with the same 235 odd seeds. A preliminary size
  check found 5,498,522 distinct products and projected about
  3.81 million 40-bit survivors from the earlier grid's ratio.
  This is the sole choice for the first full census. Verify every
  product is in the physical strip, drop every perfect power,
  record all multiplicities, and check every progression prime
  through 40 bits. Compare five full joins with direct powers and
  seek a separate reconstruction of the list and first strikes.
  Keep all surviving inputs unresolved. Use this as a replacement
  population. Its intersection with older lists receives no credit.
* Verify the shared-seed computation at the seven existing
  high-band controls. Require a layout below 32 KiB and fewer
  than 18,000 modular products per test position before tags.
  Check the two partial/full tree sizes and a failing inverse,
  all keys, and exact counts including powers and scale. Use
  the original tag and confirmation risk and report traffic
  under both proportional and fixed overhead. No GPU work.
* Require at least 3,800,000 survivors. Use the original eight
  prefix sizes and [symmetric supply law](gfn_symmetric_budget.md)
  with fresh independent harmonic and rank draws. Freeze Python
  Random seed 20261222481, 262,144 proposals, PCG64 seed
  20261222482, 16 ranks per prefix per prime. Require .46
  survival, .522 sign ceiling and log evidence 26 in all
  eight prefixes, with variance at most twice the mean. Test
  both neighboring job counts at the original .500087571661
  probability floor. No repricing from a failed gate.
* Use the whole 79-bit screening interval at the existing upper
  tariff. Charge all earlier bands and the nonscalable part at
  the original one-unit price even though both axes are shorter.
  Price the 4,798/6,626 axis ratio separately. Former confirmation
  and mask coverage bounds apply on this smaller rectangle.
  Compare to the 714-row and 424-column joint cut with compact
  independent verification. Include the latest draw and export
  fees, matched peak and normalized phases, both prime densities,
  all retries, setup and proof costs. Check which prices still
  win under the matched peak stress and report the break-even
  overhead. Preserve all throughput qualifications. No target
  power or prize claim.

## Further stress tests after the first comparison

The first comparison saved about 135 years nominally at peak rates.
Also price the worst observed within-block ratio per phase against
the old joint cut. Keep the same maximum width and retry allowances.
Compute how much of the proposed reduction in nonscalable work
must transfer for a net gain.

For a separate width sensitivity, the old 4,550,218 shallow inputs
can save up to 349.68 / 352.42 years at peak rates if the cheapest
quota can be chosen before the deep screen. Check the old grid
conditional on its observed 40-bit survivors. Upper-bound the
total discount across *every* survivor through 79 bits under the
sign-preserving law. Give the older method credit for this entire
discount against a fully occupied quota. Compare with the new hard
width allowance. Keep this conditional sensitivity separate from
the primary invoices.

Draw 32,768 independent samples with replacement from the older
40-bit list proportional to the per-row upper discount in tenths of
a nanosecond. Use Random(20261222483) and ascending D. For each D
try 39 independent band proposals using the thinning rule from the
supply test. Stop on the first accepted prime with matching sign.
Use the upper KL endpoint for the frequency of zero matches and
include the analytic correction between this probability and
exponential survival. Use the covariance row bound and Cantelli
to bound a deviation above the expected discount. Report any
failure to keep a positive margin at 99% conditional coverage.
This check assumes uniform independent random draws and higher
lifts. The risk for this comparison is separate from discovery.

## Candidate construction and verification

A sign split was the first alternative. On the full symmetric list,
for prime \(q=1+2^{24}k\) a strike forces \((x/q)(y/q)=(-1)^k\).
Thus for odd k the forward side can contain just the positive axes,
the inverse side just the negative axes. The triangular index test
must be removed and the output indices sorted after confirmation.
At k=45 keeping the triangular test lost 39,291 of 79,493 hits.
Even k requires equal signs. The odd-only change saves 7,578
modular products per full odd join before sign overhead. Of the
12,288 earlier mask survivors 1,823 odd and 1,863 even passed the
Euler gate. Using a single bounded sample of work relative to
32,619 calls, the same Hoeffding radius gives about 39 T4-years of
screen savings before sign costs. The disjoint design targets more
of the work at both parities and does not take this credit.

The [new driver](gfn_disjoint_grid.py) verifies equality of the
two prime supports and multiplies out each repeated component.
The range for D is [416,779,322,173, 452,587,618,135]. Both
endpoints are inside the strip for the shift-one proof, so every
base has enough digits. Each prime support is a subset of the
existing proof table. The number of odd prime components, bound
on W and terminal check allowance thus carry over. This establishes
a proof route for a passing candidate. The sample contains no
target primality decisions.

| Stage | Count |
| --- | ---: |
| Raw pairs | 5,755,201 |
| Distinct D | 5,498,522 |
| Primitive after 34 squares and two cubes removed | 5,498,486 |
| Remaining through 32 bits | 4,707,852 |
| Remaining through 40 bits | **3,814,565** |

The distribution of representation counts 1 through 5 is
5,248,460, 243,551, 6,407, 102 and 2 respectively. It gives
263,404 pairs of representations of the same D. An independent
calculation obtained the same collision count by matching reduced
ratios u/v within each axis. Each pair of colliding representations
has a unique form \((hu,kv),(hv,ku)\) with coprime \(u<v\).
All removed perfect powers were represented once. Since \(5^{17}\)
exceeds the strip ceiling, prime exponents through 16 suffice.

The [rectangular kernel](gfn_class_screen.cpp) checked every one
of 2,093,761 pair hits by a separate ordinary modular power at the
4,882 progression primes. Five complete joins were compared to
Python. An independently built program reproduced both populations,
the 40-bit survivor digest, the complete first-strike digest and
all eight prefix endpoints by sorting records and collapsing
duplicates. Both implementations used powers of two and inverse
products. Their agreement covers this finite census.

SHA-256 for ascending 40-bit survivors as little-endian uint64,
then first k by ascending primitive D as little-endian uint32
with zero for survivors

~~~text
246b2d5fece6b93ff695b38cf9fde414a5c227435d8b93c877f25b8a90a30f40
e2c9583cda934e26732c065bc7c2695ec96e5424e0cc9055b998722478b90b74
~~~

## Shared computation

For \(L=2^{23}\), insert \(x^L\) and query \(-2^{-L}y^{-L}\).
Each confirmed match tests \( (2xy)^L=-1\bmod q\).
Use the [checked batch inversion](gfn_symmetric_grid.md) on the
same 235 prime powers plus the common two-power. Store the forward
tags before overwriting the seed table. The two trees have 128 and
108 leaves. Multiply the negative scale into the 80 possible first
factors of y once each. Including 5,433 and 5,450 products on the
two sides, the constant before variable exponents is
\[
 18+22\cdot235+10883+3(236-2)+4+80=16857 .
\]
Adding \(h(k)+2h(2k-1)\) gives 17,029 to 17,192 products on the
seven controls. At the upper 79-bit control it gives 17,177 vs
51,305 on the joint cut. All 33,586 full keys matched, both tree
sizes passed their root and leaf checks, and the composite passing
the Euler gate with nonunit seed 97 failed inversion. The modeled
workspace is \(12(236+80+256)+2048+4\cdot2399+1024=19532\)
bytes. Read-only plans, registers, output and synchronization are
extra. These checks give operation counts on the host.

## Supply under the sign-preserving model

The [fresh test](gfn_symmetric_budget.md#conditional-supply)
yielded 9,067 prime positions and an upper endpoint .037103.
The conditional mean fraction is at least
\(\exp(-.522\cdot39\cdot.037103-1/131070)=.46984590\ldots\).
Total sampling risk is below \(9.088\cdot10^{-11}\) under the
sampling assumptions. The general row bound is below .884,
so variance at most twice the mean is conservative. Use .46 on
the first 3,800,000 survivors for a model mean of at least
1,748,000 after screening. The deeper population is unmeasured.

| Prefix | Last D | Width saving | Sum | Sum of squares | Log lower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500,000 | 425666959249 | 744,467 | 72,385 | 613,461 | 65.088 |
| 1,000,000 | 429437598653 | 637,736 | 72,401 | 614,343 | 61.687 |
| 1,500,000 | 432365870185 | 555,493 | 72,547 | 617,169 | 51.049 |
| 2,000,000 | 434888199095 | 485,096 | 72,207 | 611,187 | 73.482 |
| 2,500,000 | 437565907625 | 410,808 | 72,498 | 615,626 | 56.942 |
| 3,000,000 | 440799832187 | 321,693 | 72,699 | 619,489 | 42.405 |
| 3,500,000 | 445286230543 | 199,142 | 72,605 | 618,065 | 47.709 |
| 3,800,000 | 451066500401 | 43,053 | 72,309 | 612,621 | 68.161 |

SHA-256 for the accepted k sequence and sampled ranks in the
same encodings as the symmetric supply study

~~~text
3ad02f8ec1125ea8772dd1e5d57b8a4f077c049081b5a80e582a784cace45202
5d447899195a53f3d22c057b3991da35711e826f34d01f34c9cf2f88164ebbe6
~~~

## Conditional 50% bills

Use the [symmetric cost rules](gfn_symmetric_budget.md#packing-and-success)
including proof, independent replay, the two incident scenarios,
terminal copies, 41 additional recovery pairs and 100 audit years.
Retain the entire 87.646 call confirmation allowance since the
ordered pair count is smaller than 10,826,200. Use the old
6,626-key overhead for the main comparison. The screening price
is 1,832.89518 years of early bands and fixed overhead plus
201.77284 of high-band arithmetic. The alternative key-count
transfer saves 505.66441 years out of 2,034.66802.

| Quantity | Nominal | 99% density |
| --- | ---: | ---: |
| Jobs | 1,653,816 | 1,670,546 |
| Total and slow retries | 3,289,131 / 1,056,535 | 3,322,377 / 1,065,829 |
| Missing jobs upper mean | 11.673 | 13.677 |
| Score one job below | .5000875650638 | .5000874682198 |
| Score at quota | .5000877748815 | .5000876759216 |
| Archived initial years | 96,690.85 | 97,619.73 |
| Archived retry years | 1,202.67 | 1,214.82 |
| Fixed years | 119.09 | 119.09 |

For rate changes on a fixed list let P and P' denote maximum job
charges and m and m' mixed step prices. A missing job saves P
and a shorter job saves m per omitted step. If the old list cap
is C, the revised discount against nP' is at least
\((nP-C)\min(P'/P,m'/m)\). This corrects an earlier calculation
that used just the second ratio. For the [peak stress](gfn_dither_columns_trial.md#comparing-both-engines-on-the-same-slower-t4-runs)
use full widths on both sides. The other rows use the packed
lists with their price transfers. Updated fees use 23.203218 and
4.154600 ms per draw and export. The adjusted phase times for the
new grid are rounded upward.

| Nominal T4-years | Joint control | Disjoint | Saving | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Historical | 101,044.62 | 100,047.27 | .9870% | 1.00997× |
| Updated fees only | 101,092.71 | 100,095.35 | .9866% | 1.00996× |
| Normalized to six-field speed | 103,611.70 | 101,973.62 | 1.5810% | 1.01606× |
| Observed phase peaks | 114,829.67 | 114,694.75 | .1175% | 1.00118× |
| Worst matched ratios | 116,104.75 | 116,248.85 | −.1241% | .99876× |

At 99% density the five disjoint projections are 101,038.76,
101,087.33, 102,984.62, 115,833.20 and 117,403.02 years.
Relative to the joint cut the last three save 1,659.99, 133.12
and −148.72 years. Independent pricing matched the first four
rows to .001 years. At the peak prices 7.50 additional microseconds
per step at 99% density would erase the gain. The adverse transfer
prices mixed steps at 6.315582325 ms and plain at 6.1468673.
The larger mixed share then hurts. Break-even needs 28.50% or
29.41% of the proposed overhead saving to materialize, equivalent
to overhead below .92138 or .91886 of the control. A timing
experiment must include the actual shift-one plans, transfers and
recovery costs. No such sustained measurement exists here.
These break-even percentages hold the old overhead fixed. The
[matched overhead check](gfn_matched_overhead.md) accounts for
the control's 1,138 removed keys as well. Under common linear
pricing, covering both deficits then requires 77.92% of overhead
to scale with the live key count.

## How much could shorter jobs on the old grid save?

The [width calculation](gfn_disjoint_width.py) recovers 3,686,391
40-bit survivors on the earlier joint cut. For valuation a and
16-second price bin b, let r,s be the old six-field prices and
m,p the peak mixed and plain prices, with m greater than p.
The old bin was rounded up from the price of extra bits above
the strip minimum and the premium for a. Thus a per-job upper
discount against the maximum nominal peak job is
\[
 w=m\left[1000032+155-\max\left(0,
 \left\lfloor\frac{16(b-1)-aL(s-r)}{r}\right\rfloor\right)\right]
 +aL(m-p).
\]
The implementation rounds the inner argument down an extra
\(10^{-30}\) to cover numerical ties. This includes the full
155 possible bits saved by the old order certificate. At 40 bits
the weights sum to 523.2028756 T4-years.

At a fixed D let \(\theta\) be the probability that an independent
proposal gives an accepted prime q with the prescribed sign.
By the band thinning rule \(39\theta=\sum_{\mathrm{match}}1/k\).
In the model the probability of surviving all those positions is
at most \(e^{-39\theta}\). The sample observes no match with
probability \((1-\theta)^{39}\). For \(t\ge2\), telescoping the
difference of powers gives
\[
 0\le e^{-t\theta}-(1-\theta)^t
 \le \tfrac12t\theta^2e^{-(t-1)\theta}
 \le \frac{2t}{(t-1)^2 e^2}.
\]
The first inequality on the right uses
\(e^{-\theta}-(1-\theta)\le\theta^2/2\).
The maximum in the last bound occurs at \(2/(t-1)\) on the
nonnegative line. Sampling D with probability proportional
to w therefore gives one Bernoulli experiment per draw for
bounding the mean total discount. A single D persists through
the proposals of that draw.

The 32,768 draws required 931,810 proposals and gave 16,429
zero-match outcomes. The KL upper endpoint .520390 at sampling
risk \(5\cdot10^{-11}\) plus correction .007310355 gives
expected credit at most 276.094344 years. The [sign covariance
row](gfn_sign_prefix.md) stays below .38 when omitting the
earlier factors since each term in the bounding sum is
nonnegative. For survival indicators with means \(\pi_i\),
symmetry and \(2ab\le a^2+b^2\) yield
\[
 \operatorname{Var}\sum w_i I_i
 \le\sum w_i^2(\pi_i-.62\pi_i^2)
 \le\sum w_i^2/2.48.
\]
Cantelli gives another 1.900660 years for a separate .01
model tail. Grant all the resulting 277.995003 years to the
old grid, including unused survivors. Against an old **fully
occupied** quota the new corrected width ceilings of
114,542.84 and 115,681.16 still leave 8.84 / 7.17 modeled years
at the observed phase peaks. This check excludes the cost effect
of missing jobs on the old list. It does not establish a bound
on actual elapsed time. The worst-ratio failure under fixed
overhead is still decisive for timing credit.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_disjoint_grid.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_disjoint_width.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_class_screen.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_budget.py
~~~

The two final drivers used 3.85 and 6.33 CPU seconds, with
4.07 and 6.61 wall seconds and peak RSS 304,054,272 and
496,615,424 bytes. Across planning, controls, both replays
and regressions, including a final rerun after a change to
the shared join, the low-priority M4 used 41.41 user and 1.78
system seconds in 44.50 wall seconds. The separate census took 2.42 CPU seconds including
compilation. Independent pricing used .84 CPU seconds and the
sign orientation control .56. No accelerator work or cloud charges.
The [original census](gfn_class_screen.md) still returned 5,197,025
survivors. The previous full symmetric grid retained the same
primary quotas and peak full-width prices.
