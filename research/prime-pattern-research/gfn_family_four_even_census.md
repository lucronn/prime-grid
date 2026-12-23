# Physical 40-bit screen and a cheaper dispatch order

## Protocol before the first 36- or 40-bit outcome · December 23, 2026

Keep the [even-enabled fourth-power family](gfn_family_four_even.md),
including both axes, \(N=2^{21}\), \(P=(4z^4)^N+1\), the rotated
field guard, primitive odd part and the 5,051,947 distinct survivors
through 32 bits. Work on a single low-priority CPU thread per run.
Use no GPU, Colab or reserved labels. Do not open the 43-bit or
five-set holdouts.

* Screen every prime \(q=1+2^{24}t\), \(256\le t<65536\). Record
  the cumulative cuts at t below 4,096 and 65,536. Use the actual
  82-seed product graph with the factor 4 and the same truncated
  product lookup used in the synthetic tests. Recompute powers with
  independent arithmetic, including a full power for each hit and
  at least one control per prime. Check both prime lists, every raw
  hit (ordered little-endian 32-bit t, row, column, zero-based),
  sorted little-endian 64-bit survivors and multiplicities per
  distinct 32-bit survivor. Reject any disagreement. Check the
  C++ screen with undefined-behavior instrumentation.
* At both cuts compare actual survivors to the 32-bit count times
  \(\prod_q(1-1/(2t))\) over the new primes. Check the pool and
  each of the seven classes by valuation \(a=v_2(z)\). Flag over
  1% relative difference overall or over 3% for any class before
  considering a price improvement. Also report the depth-ratio
  control 32/bits. Keep every true factor strike, including further
  strikes on products already removed. Use survivor counts to
  check supply only. Never multiply the yield by the survival rate.
* Recalculate the price histogram for the 40-bit survivors with
  the same class definitions and 4,096-entry grouping as before.
  Keep the previous fee envelope, or recalculate if larger.
  Run independent sign samples with seeds 20261223931 and
  20261223932, each with \(2^{20}\) proposals at 45 bands starting
  with t = 65,536. Include duplicate proposals. Use Chernoff
  exponent 27 as before and the worst upper bound for exposure.
  Bound variance from the new cutoff by summing the previous
  two-row minor bounds with reciprocal-square tail
  \(1/(e(65536-e))\). Require both conditional 85-bit mean floors
  above 1,670,000 and expected global shortage at most 10 jobs.
* Compare the former worst-list price and a fixed budget for the
  cheapest survivors. Use the [packing argument](gfn_anchor_order.md#a-fixed-budget-for-cheapest-first-order)
  on the new capacity classes. Freeze the order by per-job cost,
  then (span count, upper length, valuation of C), then increasing
  z within a class. Check nominal, the existing 1.96785% mixed
  spacing premium, and that premium on both eligible mixed and
  all plain work. For each fixed order and sample keep the
  ranks of compatible draws. Conditional on H such draws, bound
  the compatible fraction in every prefix by the empirical CDF
  plus \(\sqrt{27/(2H)}\), clipped at one. Use twice the one-sided
  tail bound for safety and the worse of the two sample bounds.
  Compare this with applying the entire exposure to every prefix.
  Include all sampling events within the existing \(10^{-10}\)
  allowance. Check ordering, packing, shortage and cost by another
  calculation. Add one day for ranking and selection.
* At the same delivery target examine every sixteenth of a bit from
  82 to 85 with the old worst host panel factor 1.1120471. Recompute
  the winning depth and neighboring scores. Compare a 1% yield loss
  on this family alone, the worst CPU width, and the joint phase
  stress. Keep all retries, proof, independent replay and screen
  reserves. Require a cheaper conditional budget after the joint
  spacing and host checks to pursue it further. A reduction of a
  price bound is a conditional result. The T4 execution and
  terminal prime yield assumptions remain unmeasured.

## What the two CPU searches found

The [shared-power search](gfn_family_four_even_census.py) used
the [82-seed graph](gfn_family_four_twist_host.cpp) with the
actual factor 4. The [other search](gfn_family_four_even_census_check.py)
built the powers directly on both axes. Its [independent join](gfn_family_four_even_census_check.cpp)
checked 2,603,740 hits including the earlier primes and 4,882
control probes with whole-radix powers. Both agreed on the
progression primes, every sorted hit, survivor multiplicities,
the sorted live array and its price histogram. Counts are
cumulative from the 32-bit cutoff. A raw hit is an axis pair,
a strike counts a distinct (q,z) on the 32-bit list, and
removals count distinct z.

| Cut | New primes | Tag confirmations | Raw hits | Strikes | Removals | Live |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 289 | 760,016 | 760,010 | 536,573 | 509,258 | 4,542,689 |
| 40 | 4,858 | 1,505,546 | 1,505,438 | 1,062,830 | 958,594 | 4,093,353 |

The depth-ratio predictions were 4,490,619.56 and 4,041,557.60.
The local products predicted 4,542,656.97 and 4,093,272.81.
Relative errors of the latter were +0.000705% and +0.001959%.
The largest absolute error by valuation was 0.144527% at a = 5
and 40 bits. The 40-bit counts with zero through six strikes
were 4,093,353, 861,426, 90,453, 6,376, 326, 12 and 1. Among
the survivors the counts for a = 0 through 6 were 933,420,
1,044,418, 878,197, 688,626, 345,540, 151,288 and 51,864.
The first and last z were 589,415,146,570 and 640,079,089,663.
The two 40-bit arrays also agreed byte for byte. Their SHA-256
was ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c.

The [block construction](gfn_family_four_even.py) now gives
1,002 blocks in 337 classes, with log bounds 332,192,639 to
333,190,935. The class histogram SHA-256 is
8853e66f6e80fe5e7d5c1db1b4172f2c3ed7a99cdb32e71bd39c0a3681396b6f.

## Conditional supply and price ordering

Use the [same higher-coordinate model](gfn_family_four_twist.md)
and [sampling procedure](gfn_family_four_twist.py). Let \(L=4,093,353\)
and \(T=65,536\). In each of 45 dyadic bands the unconditional
mass at t is \(1/(45t)\), followed by a uniform choice of z when
q passes the probable-prime check. The conditional sample given H
compatible draws is an independent sample of ranks with replacement
under the model of independent proposals. Include possible probable
prime false positives in the bound. Each can only add to the
unnormalized exposure of a prefix.

| Seed | Probable | Compatible H | Upper U | 85-bit mean floor |
| ---: | ---: | ---: | ---: | ---: |
| 20261223931 | 35,304 | 17,584 | 18,577 | 1,844,326 |
| 20261223932 | 34,986 | 17,518 | 18,509 | 1,849,716 |

Using the larger U bounds the average negative log survival by
\(\lambda=45UT/(2^{20}(T-1))\approx0.797250515\), since
\(-\log(1-1/t)\le T/[t(T-1)]\). The pair bound with seven
dyadic strips and the specified tail gives variance at most
\(vc\) for any c-cell prefix with \(v=0.874092629\) rounded up,
including 1/4 for the diagonal. The expected shortage at quota
1,670,000 is at most \(vL/[4(1,844,326-1,670,000)]\), about
5.13115 jobs. Charge six for a worst-price list.

For each frozen order let \(H_{c,i}\) count compatible draws
in the prefix in sample i. The Dvoretzky–Kiefer–Wolfowitz
inequality bounds the true fraction of compatible mass in that
prefix simultaneously for all c by
\[
 f_c=\min\left(1,\max_i\left\{H_{c,i}/H_i+
          \sqrt{27/(2H_i)}\right\}\right).
\]
Two Chernoff events and six two-sided CDF events cost at most
\(14e^{-27}<10^{-10}\) together. No independence of these
events is needed. The conditional mean number of survivors in
the prefix is at least \(c\exp(-\lambda L f_c/c)\) by Jensen.
Round down and retain the largest bound so far since actual
prefix counts are nondecreasing. The total-exposure control
takes \(f_c=1\). Use the same 85-bit bounds at shallower cuts.

At each class endpoint c let \(\Delta_c\) be the increase to
the next unit price and F the cheapest price. Use the
[fixed-budget argument](gfn_anchor_order.md#a-fixed-budget-for-cheapest-first-order)
with that prefix's floor capped at the requested quota.
In addition to the global shortage charge allow one job plus
\(\sum_c \Delta_c\sqrt{vc}/(2F)\), rounding the combined loss up.
The sum is 3.49245, 1.95976 and 3.47702 in the three cases below.
The corresponding total debits are 10, 9 and 10 expected jobs.
Budget the primary work to whole seconds and include a further
day for selection. Keep the original setup, retry, incident,
proof and independent verification reserves.

## Conditional cost at matched delivery

The [rational and Arb calculation](gfn_family_four_even_order.py)
and [Decimal replay](gfn_family_four_even_order_check.py) agreed
on all six prefix digests and ordered minima and their neighbors.
Prices are T4-years using the earlier synthetic M4 panel ratio
1.1120471 for late screening. The mixed premium is a 1.96785%
static spacing proxy on eligible mixed steps. The last row
extends it to all plain work. Each column reselects its depth.

| Arithmetic | Worst list | Total exposure only | Ordered with CDF |
| --- | ---: | ---: | ---: |
| Nominal | 91,728.882575 | 91,677.771770 | 91,635.071100 |
| Mixed premium | 93,302.554190 | 93,265.107085 | 93,231.024607 |
| Both premiums | 93,428.923283 | 93,377.098885 | 93,333.711378 |

The [retry audit](gfn_family_four_even_margin.md) corrected the
last row by reserving the more expensive stressed raw phase on
every retry. The ordered price before correction was 93,325.178269.

The middle ordered case uses 84.5 bits, 388,736,063,997 windows,
1,548,383 primary jobs and 3,084,608 retry grants. The primary
reserve before the selection day is 2,767,039,013,605 seconds.
Delivery scores immediately before and at the selected job are
0.500088986313777 and 0.500089210748040 against 0.500089126765061.
Adjacent depths cost 93,231.694848 and 93,233.442574 T4-years.
Nominal uses 1,549,531 jobs at 84.4375 bits. Both premiums use
1,548,385 at 84.5 bits. The order saves 71.529583 against the
matched worst list. The full comparison saves 259.680551 against
the 93,490.705158 reference, 0.27776% or 1.002785×.

With the old worst width ratio 1.1465964 the two premium cases
cost 93,278.753547 and 93,381.532935. A 1% loss of yield in
this family alone at the panel rate raises them to 94,155.551908
and 94,259.512110. Keep the reference until terminal yield and
device rates have support. The observed survival affects available
inventory only. The [order proof](gfn_order_remainders.md) and
its inconclusive branch still apply. The reduced tests rejected
3,711 composites, accepted 227 primes and left 31 primes unresolved.
All 336 short connected squares and 378 checkpoint pairs passed.

## Replay

The [archived census](../experiments/even-census/) contains the
40-bit survivor list (`live.bin`) and both rank samples (`ranks.bin`
and `check-ranks.bin`). To replay the price order directly, run from
`research/prime-pattern-research` in the [single-thread environment](gfn_family_four_even.md#reproduction).

~~~sh
census=../experiments/even-census
python -B gfn_family_four_even_order.py "$census/live.bin" "$census/ranks.bin" "$census/check-ranks.bin"
~~~

### Regenerate the census

Use the [previous environment](gfn_family_four_even.md#reproduction)
with low priority and a single thread. Place the four binary
outputs in a scratch directory. Here the paths are relative.

~~~sh
python -B gfn_family_four_even_census.py --ranks ranks.bin --live live.bin
python -B gfn_family_four_even_census_check.py --ranks check-ranks.bin --live check-live.bin
cmp live.bin check-live.bin
python -B gfn_family_four_even_order.py live.bin ranks.bin check-ranks.bin
python -B gfn_family_four_even_order_check.py check-live.bin ranks.bin check-ranks.bin
~~~

| M4 run | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Shared-power census including build | 6.98 | 7.27 | 389,349,376 |
| Independent census including build | 7.01 | 7.52 | 426,147,840 |
| Order | 9.17 | 9.33 | 186,007,552 |
| Decimal replay with aligned digests | 1.94 | 2.25 | 141,361,152 |

The instrumented graph join including output took 1.089 wall
seconds. Repeating the 32-bit sample produced the original
output and the synthetic host test reproduced the original
checks and hit digest in another 3.42 and 12.89 CPU seconds.
The repeated pooled CPU ratio was 1.09474. Development runs
and additional replays are extra. No device costs were measured.
