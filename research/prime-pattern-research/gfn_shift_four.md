# A two-list screen with reusable prime prefixes

## Protocol · December 21, 2026

The [trimmed triangle](gfn_symmetric_trim.md) loses at the
most adverse measured phase ratio. Raising the dyadic
shift from one to four saves at least three blocks of
\(2^{23}\) expensive mixed steps per job in that regime.
A pilot on the same triangular geometry with odd keys
found only 2,818 keys with largest prime ≤5,000 at shift
two and 2,106 at shift three. At shifts four through nine
even dropping that prime ceiling yielded at most 2,441
odd keys coprime to three with two distinct prime factors.
That supplies fewer than 3.6 million unordered pairs.
Try two disjoint intervals and allow even keys.

* Set \(B=16xy,\ D=xy,\ L=2^{23},\ N=B^L+1\). Use
  x in [237377,247389] and y in [219468,228725]. Drop
  primes and multiples of three or sixteen. On each side
  take the first 2,400 by largest prime factor, then value.
  Restore ascending order. The design pilot at 2,340 keys
  found only 5,087,792 distinct products. At 2,400 it
  predicted 5,360,223 distinct products before removing
  nonprimitive odd vectors. Require the full physical strip,
  all 4,882 progression primes below 40 bits, direct checks
  of all emitted pairs, independent census and at least
  3,600,000 distinct primitive survivors. This replaces
  other pools. Never pool overlapping lists for discovery odds.
* Form all keys from the common prime seed list. On each
  side save every repeated proper prefix of length ≥2
  in sorted factor order. Reuse storage between passes.
  Cache the signed scale on the smallest inverse factor
  only. Check the same seven upper positions as the triangle,
  composite inversion failure, direct keys, workspace ≤32 KiB
  and fewer than 16,000 full modular products per control
  before tag confirmations. Compare with uncached keys.
* Use the [same eight prefixes and .466 survival gate](gfn_symmetric_trim.md)
  on the first 3,600,000 shallow survivors. Require variance
  at most the mean in the prescribed-sign model. Freeze
  393,216 harmonic proposals with Random seed 20261222006
  then 16 ranks per accepted position per prefix with
  PCG64 seed 20261222007. Require log lower 26 at threshold
  .521 for every prefix. Keep the full sampling allowance.
  Stop pricing on failure of a gate.
* Use the full [shift-one certificate and price allowances](gfn_symmetric_carry.md)
  with the actual power of two in each B. Take the same
  ascending list policy with the width budget computed at
  shift one. Charge the maximum possible additional plain
  exposure over the selected quota at archived rates, and
  the minimum at the two recent timing challenges. Use full
  strip lengths for both sides of those challenges. Keep the
  original 6,626-key allowance, complete confirmation cost,
  slow caps, proof, independent replay, disputes and retries.
  Require a positive gain against the joint cuts at both
  nominal and 99% density for all three price pairs. Compare
  to the previous triangle too. Report the break-even time
  per step. These are conditional price transfers. No device
  run or physical primality test.

### Secondary controls after the first comparison

The first six prices passed the joint-cut gate. Challenge the
valuation credit by charging the full possible shift range
four through ten. Transfer the common-prefix schedule to the
[disjoint shift-one population](gfn_disjoint_grid.md), the
leading archived estimate in the intervening ledger entry.
Require the same cache rules, layout, composite failure and
seven arithmetic checks. Freeze that population, sign model,
rates, proof and selection rule. Reuse only the arithmetic
savings at the original tariff. Quantify whether this stronger
control beats either method at each phase ordering. Test
the order certificate on small instances with all seven
valuations. Require no false acceptances. These are separate
arithmetic checks and do not estimate a prime rate.

## Inventory and the shared calculation

The [driver](gfn_shift_four.py) factors each axis before
sorting. The last keys in selection order have (largest
prime, value) equal to (1619,241231) and (2017,221870).
The selected endpoints are 237380,247387 and 219470,228725.
Products run from 52,097,788,600 to 56,583,591,575, inside
\([16\cdot3256033567,16\cdot3536515888]\). Thus B spans
a subset of the proven strip of 332,192,807 to 333,192,839
bits for N. The [shared census](gfn_class_screen.cpp)
now has a shift-four entry point. It inverts the column
batch, joins exact signed powers, and directly checks each
hit by 23 ordinary modular squares of B. Five whole joins
match the [separate Python calculation](gfn_class_screen.py).

Of 5,760,000 pairs there are 5,360,223 distinct D.
For each \(a=v_2(D)\) from zero through six, mark values
\(2^a t^j\) with t odd and j a prime through 15. The odd
part is coprime to three, exceeds one and is smaller than
\(5^{16}\), so this catches every nonprimitive vector. It
sets 200 unresolved inputs aside. Of 5,360,023 eligible
products, **4,590,366** survived the first 24 progression
primes and **3,717,087** survived all 4,882. The two bands
produced 883,212 and 1,215,426 pair hits before reconciliation.
An independent census trial-divided the axes, took gcds of
merged odd valuations, sieved k in the progression, computed
individual powers and inverted with exponent \(q-2\). It
looked up the opposite axis and reproduced both survivor
counts, the sorted arrays and the first-hit array.

SHA-256 for ascending x, y, distinct D, eligible D, 32-bit
and 40-bit survivors as little-endian uint64, then first
striking k per eligible D, zero for absent, little-endian
uint32

~~~text
c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067
e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9
05b6362eb553987730d0391dfb9ebb80b509ac1c7481297421e64b602fbc32cb
cde6dc7f2de9d8a36a89ce8bcf6f0a87311c56a96d793bd78695fe6f2437b250
ab1a16a764aa9d99767dcaa54fbc45f2ddd8825314107388c9d3e8096373da03
fef89666b4304b2f64ffee7a57272a42be50e28c234b13f2d4fd8a3d8d7b2740
e810eb999b91e5bcb52b02436befc45a897cd4444e78cc50f3482eeee2a475ff
~~~

### Repeated prime prefixes

A repeated proper prefix of length greater than two has
a repeated proper parent. Build the cached prefixes by
increasing length. Each new node costs one multiplication.
Use the longest cached proper prefix for each terminal
before multiplying in the rest of its prime factors. A
prefix of multiplicity m and length at least two saves
exactly \(m-1\) products, counting just the edge into
that prefix. This avoids counting a shared ancestor twice.
After inserting all the x tags, invert the 305 prime
powers including two in batches of 128, 128 and 49 with
checked roots. Store \(-2^{-4L}p^{-L}\) for each of the
80 possible smallest y primes p, using two squarings for
the scale. Start every y path with this scaled copy, then
use unscaled inverses even when p repeats. Thus each
terminal has one scale. At q prime the keys match precisely
when \(q\mid N\). Recompute B directly for every matching
tag and replay output overflow, as in the
[full screen](gfn_doubled_screen.md).

The two passes need 545 and 514 cached nodes. The shared
layout uses \(12(305+80+256+545)+2048+4\cdot2400+1024
=26,904\) bytes. This excludes static schedules, registers,
synchronization, external hits and recovery. The seven
high checks matched all 33,600 independent powers. The
composite \(2^{80}-2^{40}+1\) passes the Euler gate and
fails the first root inverse with nonunit 97. With
\(h(u)=\lfloor\log_2 u\rfloor+\mathrm{popcount}(u)-1\)
the full cost before confirmation is
\[
 18+22\cdot304+3(305-3)+6+2+80+3448+3391+h(k)+3h(2k-1)
 =14539+h(k)+3h(2k-1).
\]
The 6,839 assembly calls replace 13,170. In the same order
as the [prior arithmetic positions](gfn_symmetric_grid.md)
the totals are 14,925, 14,946, 14,953, 14,966, 14,966,
14,986 and 14,769. The projected screening charge falls
from 2,081.637601 to **2,009.514286 T4-years** at full
overhead. Prorating by key count gives 1,504.403118.
The primary quote charges the original overhead and
confirmation allowance for 10,826,200 pairs.

## Supply beyond 40 bits

Write \(D=2^a d\), d odd. The [sign-preserving lift
model](gfn_sign_prefix.md) uses independent lifts for
each odd prime at each new progression prime. Two gives
a fixed translation. Distinct primitive rows cannot be
proportional since d admits just one shift in this strip.
For g the gcd of their two-row minors the positive relative
covariance is bounded by \((g-1)/(65535-g)\) using all
\(k\ge65536\). This follows from the squared denominator
sum in the [symmetric analysis](gfn_symmetric_budget.md).

* For \(2\le g\le15\), use the [old diameter
  bound](gfn_survival_product.md) for each shift zero
  through six. Cap the sum by the count of t coprime to
  six up to \((H/5)^{1/g}\), since a given t fits only
  once per residue class. Here \(H=56584254208\). Multiply
  by \(\varphi(g)\) and subtract the row itself. Neighbor
  ceilings in order are 4475, 173, 39, 55, 17, 53, 23,
  29, 11, 29, 7, 23, 11, 7. Their weighted sum is .105859
  rounded upward.
* For \(g\ge16\) the supports coincide since every
  coordinate is at most 15 and an exclusive coordinate
  would be divisible by g. Replace the common primes by
  the first s primes ≥5. For \(s=2,\ldots,9\) there are
  at most 84, 229, 374, 363, 224, 75, 12, 1 positive
  exponent tuples with product at most H. A nonzero
  minor involving the last column exists by nonproportionality.
  Since all entries are positive, its magnitude is at most
  the maximum first exponent times the maximum last exponent
  minus one. This gives 153, 95, 76, 44, 27, 14, 5, 0
  respectively. The worst row contributes at most
  \(373\cdot75/(65535-76)<.427367\). Hence the combined
  row bound is below .534. The symmetric weight inequality
  bounds the variance of any prefix by its mean.

The 393,216 proposals gave 13,820 retained positions.
The KL upper .037207 and threshold .521 give a survival
lower .4695330153 with combined sampling risk below
\(9.088\cdot10^{-11}\) under the stated law. Use .466
for at least 1,677,600 expected survivors. Independently
reconstructed positions and ranks matched both hashes.
Reciprocity with d odd reproduced all moments and a
direct Euler check verified 61,056 signs. The k sequence
is uint64, ranks uint32, both in little-endian draw order.

~~~text
447d5bd71ad11ac0acc2c073ae157bc7abb99929f2561140136cc137cab70479
33c16e252706cf0075a66d02e7ee752d57e729b36acf6d62346e06acdfe8d422
~~~

| Prefix | Last D | Width gap | Sum | Sum of squares | Log lower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500,000 | 53216306792 | 742662 | 110917 | 945789 | 45.574 |
| 1,000,000 | 53696918704 | 633854 | 110457 | 937521 | 76.664 |
| 1,500,000 | 54074008816 | 549163 | 110793 | 943259 | 55.132 |
| 2,000,000 | 54400670632 | 476273 | 110292 | 935984 | 82.234 |
| 2,500,000 | 54755238460 | 397650 | 110539 | 939115 | 70.652 |
| 3,000,000 | 55189316578 | 302087 | 110379 | 937809 | 75.334 |
| 3,500,000 | 55826137939 | 163241 | 110786 | 942340 | 58.703 |
| 3,600,000 | 56032534376 | 118580 | 111018 | 946542 | 42.898 |

## Proof, price and phase ordering

Use the [full odd certificate](gfn_symmetric_carry.md)
with the odd component d and two-part \(F=2^{(4+a)L}\).
Build W from the least powers ≥\(2^{37}\) of all distinct
prime divisors of d. The smoothness and strip give at most
nine such primes, \(W<2^{333}d<2^{369}\), and the same
index ceiling \(I<2^{333}\) on success. The mixed bits
now come from \(d^L/W\) and the plain suffix has
\((4+a)L-1\) steps. The sign and all complementary powers
are required. The conditional fixed-three miss allowance
and the wider radix arithmetic still apply. For every odd
core 5 through 199 coprime to three and each of seven
shifts, use one copy of each odd prime in W for small
controls. Of 462 inputs at each L of 4 and 8, FLINT gave
73 and 30 primes. There were 65 and 30 successful proofs,
all genuine. Eight primes remained inconclusive at L=4.
Each physical prefix endpoint passed the component and
small-modulus complementary exponent checks.

Use the [hard width budget](gfn_symmetric_budget.md) at
virtual shift one with the displayed gaps, so the quota
and coverage do not change with phase prices. Charge at
most 286 mixed check intervals within the older 310 bound.
As \(L=8\cdot2^{20}\), a job has at most \(33+8a\le81\)
slow intervals. The original slow limit covers 81 per
job at every charged recovery prefix. Keep the old
terminal, retry, fixed and independent windowed prices
including 41 recovery pairs, 164 independent powers and
100 audit years. The first 3.6 million D have counts by a

~~~text
879313 961698 788128 582943 258155 100004 29759
~~~

Relative to shift one, each selected job trades \(3+a\)
blocks of L mixed steps for plain steps. At the archived
rates add \(L(r_p-r_m)\) times the **largest** sum over n
shallow inputs. At both recent peak challenges start at
full width and use the **smallest** sum instead, since
plain steps cost less. A shorter list can be padded to
quota with unused distinct shallow inputs for this bound,
each at positive revised cost. The lower and upper sums
are \(4n-879313\) and \(5n+1518301\) near these quotas.
Small exhaustive cases checked exact extrema and padding.

| Campaign | Nominal density | 99% density |
| --- | ---: | ---: |
| Jobs | 1,653,856 | 1,670,641 |
| All / slow retry caps | 3,289,210 / 1,056,557 | 3,322,566 / 1,065,882 |
| Expected missing upper | 19.486 | 61.590 |
| Gross | .503099415253 | .503099712586 |
| Net at one fewer | .500087423427 | .500087463083 |
| Net at quota | .500087633096 | .500087668329 |
| Additional plain blocks, min / max | 5,736,111 / 9,787,581 | 5,803,251 / 9,871,506 |
| **Archived T4-years** | **100,454.277372** | **101,452.477965** |
| Joint saving and speedup | 590.35 (.5842%, 1.005877×) | 594.02 (.5821%, 1.005855×) |
| **Matched peaks** | **114,553.347415** | **115,694.152123** |
| Joint saving and speedup | 276.33 (.2406%, 1.002412×) | 272.17 (.2347%, 1.002353×) |
| **Adverse phase ratios** | **115,969.203754** | **117,124.162785** |
| Joint saving and speedup | 135.54 (.1167%, 1.001169×) | 130.14 (.1110%, 1.001111×) |

A separate decimal reconstruction matched all six prices,
adjacent scores and caps. At the adverse prices even the
raw full-range bound \(3n\) saves 100.81 / 94.65 years
against the [joint ceilings](gfn_scalar_sensitivity.py).
The histogram-based comparisons still save 63.42 / 58.02
adverse years if all prefix sharing is removed. At 99%
density the entire 130.14-year gain is worth only 7.33
microseconds per charged step. These are differences in
modeled budgets at equal success floors. Unmeasured
throughput, historical full-width ceilings and the
conditional prime rate limit the comparison. At archived
rates the earlier trimmed triangle is 304.40 / 307.83
years cheaper than the new rectangle.

## Transfer to shift one

Apply the same cache to the disjoint odd axes. With 538
and 563 stored prefixes it uses 26,288 bytes. The 4,152
eliminated products leave 3,355 and 3,376 assembly calls.
The full formula is \(12705+h(k)+2h(2k-1)\). All 33,586
high keys matched independent direct powers. The 79-bit
control used 13,025 calls instead of 17,177. At fixed
overhead, screening drops from 2,034.668019 to
**1,987.368065 T4-years**. Independent prime sieving and
product counts reproduced the reduction. The identical
earlier candidate lists therefore cost 47.299954 modeled
years less at either density. No hazard adjustment applies.

| Disjoint list with prefix sharing | Nominal | 99% density |
| --- | ---: | ---: |
| Archived | 99,999.969705 | 100,991.456357 |
| Updated fees only | 100,048.054752 | 101,040.027830 |
| Normalized | 101,926.319137 | 102,937.316119 |
| Matched peaks | 114,647.450589 | 115,785.904896 |
| Worst ratios | 116,201.549278 | 117,355.724760 |

Even this stronger shift-one control costs 94.10 / 91.75
years more than shift four at recent peaks and 232.35 /
231.56 years more under adverse ratios. It wins under
archived prices. The choice reverses with relative phase
speed. A calendar estimate requires sustained throughput
on the selected family.

### Follow-up on reusable pairs

An independent pilot on the two disjoint odd axes found
352 further savings by caching frequent pairs in any
factor position. Reuse the [earlier greedy pair
algorithm](gfn_seed_join.py) on both complete inventories,
breaking count ties lexicographically. Give the smallest
factor of each y a negative integer tag for the scale.
Require all assembled keys to agree on all seven primes,
no product alias or repeated scale, a positive saving on
each family and the same 32 KiB bound. Only the arithmetic
portion of the screen can change.

Replace one occurrence in every row containing the chosen
pair and re-sort. Stop when no pair occurs in two distinct
rows. A negative label is an integer identifier. Its stored
value contains the fixed negative scale. Because each row
starts with exactly one marked occurrence on y, two marked
values cannot enter one product. All new identifiers were
distinct and all individual products and signs checked.
The seven full high-position comparisons passed on both
grids. Independent greedy reconstruction matched both
schedules and a direct 31-bit comparison on all 4,800
shift-four keys.

| Quantity | Shift one | Shift four |
| --- | ---: | ---: |
| Stored pairs x / y | 575 / 597 | 600 / 589 |
| Workspace bytes | 26,696 | 27,564 |
| Total assembly x / y | 3,100 / 3,279 | 3,134 / 3,252 |
| Fixed modular calls | 12,353 | 14,086 |
| Screen years | 1,983.358049 | 2,004.353670 |
| Further saving over prefixes | 4.010015 | 5.160616 |

Subtract that last row exactly once from each price in
the corresponding family. Both charge the full common
overhead. At nominal / 99% density this gives

| 50% T4-years | Shift one | Shift four |
| --- | ---: | ---: |
| Archived | 99,995.96 / 100,987.45 | 100,449.12 / 101,447.32 |
| Matched peaks | 114,643.44 / 115,781.89 | 114,548.19 / 115,688.99 |
| Worst ratios | 116,197.54 / 117,351.71 | 115,964.04 / 117,119.00 |

On the same shift-one list, this saves 51.31 years
(.0513%, 1.00051× at nominal archived prices) relative
to uncached assembly. Every distinct terminal on each
axis requires at least one multiplication in this
prime-seeded per-axis scheme. Even free intermediates
would save at most \((10883-4798)\cdot.01139209<69.33\)
years on this list. This cannot close its adverse deficit.
The independent operation counts give no physical timing
credit for the cache traffic.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_shift_four.py
~~~

The driver prints the virtual shift-one price before
applying the shift-four adjustment. Read the three
adjusted rows for that rectangle. The greedy check
prints its further screen reduction separately. The
pilot, primary runs, extra certificate and pair controls
used 13.73 CPU / 14.17 wall seconds on a low-priority
M4 thread, peak RSS 305,725,440 bytes. The final replay
used 4.37 CPU / 4.50 wall seconds. Independent design,
census, signs and pair checks used 5.52 CPU seconds and
the price audit .35 CPU seconds. No new cloud or GPU
work, verified 79-bit census or target prime. Next test
an exact change to the exponent representation itself
and measure which arithmetic costs it could affect.
