# Four adjacent terminal squares with one shared scale

## Protocol before timing · December 24, 2026

The [current M4 square](gfn_family_four_sign_connected.md)
pairs adjacent transform layers but leaves the terminal
dots and their reductions scalar. Put four neighboring
octets in SIMD lanes. Keep signed inputs, use a 32-bit
Montgomery reduction on every dot and absorb the one
common scale across the inverse into the final normalization.
Use a balanced tree for the [folded filter](gfn_family_four_sign_octet_reduce.md).
An eleven-field square currently has 23,068,672 wide
scalar reductions in the terminal at full width. Count
transposes, correction and the new reduction in the timings.

* Keep all eleven fields, both signs, every weight, partial
  folds, zero embeddings and signed and scalar paths. Check
  the bounds for starts, doubled values, signed accumulators,
  corrections, scale cancellation and both inverse entrances.
  Include every length from 64 through 32,768 and test direct
  integer convolution at 64, 128 and 256. Use optimized and
  undefined-behavior sanitizer builds. Compare the new field
  arithmetic to the existing canonical transform, filter and
  inverse and test the new path on a reduced Euler prefix
  against an independent power.
* First time the complete field transform on dense inputs
  including all eleven fields at 32,768 and 2,097,152 words.
  Compare with the paired path, reverse the order within
  each field, check every resulting word and report setup
  separately. Repeat with a second weight and reversed
  initial order. Require at least 2% lower total elapsed
  and CPU time on the larger length in both runs before
  spending more time on a connected comparison.
* On passing, run the [same 103-bit prefixes](gfn_family_four_sign_connected.py)
  with the paired and four-octet arms, identical midpoints,
  two independent check rows and protected restart. Use
  weight one first, then reversed orders at weight two if
  the first passes. Charge 30 common warm-up steps and
  72 measured squares per arm in twelve blocks. Require
  a majority of at least nine wins out of twelve per clock,
  positive savings in both relative orders and lower totals
  including both checks and recovery on each prefix.
  These are host decisions. The T4 path and full search
  require separate measurements. Use one low-priority
  M4 thread, no GPU, no cloud and no new primality labels.

## Arithmetic

The [four-lane terminal](gfn_family_four_sign_lanes.h) keeps
the same eight coefficient positions in each of four
consecutive octets. Two deinterleaving loads give columns
$(i,4+i,8+i,12+i)$ relative to each load, $0\le i<4$.
Unzip the even and odd entries across the two loads.
The resulting vectors are coefficients i and $i+4$,
respectively, for octets 0 through 3. Invert this with zip
and interleaved stores. Sibling wrap roots have signs
$(a,-a,b,-b)$, including the folded case because the two
members of each pair are in the same quarter. The smallest
transform has eight octets. For that length one vector can
span two quarters with different corrections.

Let $R=2^{32}$, and let w denote the lane's wrap root.
Form the square modulo $J^8-w$. Use each pair $i\le j$
once and double the i entry off the diagonal. When
$i+j\ge8$ the larger index j is at least four. Precompute
the four rotated entries $T_w(x_j)$ for these j.
Thus each output is a sum D of eight terms counting
multiplicity, and each octet costs 36 wide products.
The two signed 64-bit halves of a vector accumulator
track four independent D values.

For the eleven fields, $2^{19}\mid(q-1)$, so
$q(2-q)=1-(q-1)^2\equiv1\bmod R$. Let r be the signed
32-bit representative of $D(2-q)\bmod R$. Return

$$
C\left((D-rq)/R\right),\qquad
C(x)=x-q\operatorname{round}(x/2^{30}).
$$

The low words vanish exactly, including when the result
is negative. The signed high words represent $D/R$ in
the field. Both plain and filtered octets have this same
scale, including when the projection vanishes.

For a nonzero projection $\delta$, the [folded arithmetic](gfn_family_four_sign_fused.h)
has $w=t/\delta^8$ and $F=t/(t-\delta^8)$ on that
octet. For the scaled components c it returns

$$
k_0=F\sum_{i=0}^7 c_i,\qquad
k_i=k_0-\sum_{j<i}c_j\quad (1\le i\le 7)
$$

modulo q. This follows from $(J-1)k=Jc$ in the scaled
basis. Compute four pair sums, two halves and a total.
Subtract the first half from $k_0$ for $k_4$. Subtract
pair zero from $k_0$ for $k_2$, and pair two from $k_4$
for $k_6$. The four odd outputs each take one subtraction.
For $\delta=0$ the stored correction is zero, and the
lane selects c directly. When $\delta\ne0$ both t and
the denominator are nonzero, so F cannot be zero.

The [paired transform](gfn_family_four_sign_radix4.h)
skips the unsigned conversion on either kind of last
forward layer. It takes a signed sum on either kind
of first inverse layer. The filter and all inverse
operations are linear modulo q. Multiply both terminal
normalization factors by R modulo q to cancel the
common scale before canonical output and carry.

## Signed ranges

Use the [rotation bounds](gfn_family_four_sign_vector.md)
for $1.05\cdot10^9\le q<1.104\cdot10^9$.
For $|x|\le1.5q$, $|C(x)|/q\le
.5+1.5|1-q/2^{30}|<.545$.
The rotation bound $|T_w(x)|\le q/2+q|x|/R$
holds with both signs of root and rounded slope.
The forward invariant therefore retains $1.5q$ even
if the final layer omits canonicalization.

* Each centered input has magnitude below $.545q$.
  Doubling fits a signed word. Each wrapped operand
  has magnitude below $.641q$. Every partial sum is
  bounded by $8(.545)(.641)q^2<2.795q^2$.
* $|D-rq|<2.795q^2+2^{31}q<5.79\cdot10^{18}<2^{63}$.
  Dividing by R gives magnitude below $1.22q$. The
  centered result is back inside $.545q$.
* Center every pair and half. Each uncentered sum or
  prefix difference is below $1.09q$. The F rotation
  of the two halves is below $.781q$ before centering.
  The first inverse sum is centered below $.545q$.
  Its rotated difference is below $.781q$ and a
  quarter adjustment to a centered sum stays below
  $.641q$. Thus the first outputs meet the $.80q$
  input bound of the [remaining inverse certificate](gfn_family_four_sign_single_center.md).
  That certificate allows either final multiplier.

## Dense comparison

The [driver](gfn_family_four_sign_connected.py) and
[connected harness](gfn_family_four_sign_connected.cpp)
passed all 960 field comparisons, including 300
zero-projection cases, all 108 direct integer squares
and three reduced prefix endpoints against GMP, each in
both optimized and undefined-behavior sanitizer builds.
Each dense row compares all eleven fields once. The
first five use the filter. Inputs are equal within each
pair. The first arm alternates by field and the starting
arm reverses with weight. Every output word matched.

| Words per field | Weight | Setup CPU / wall ms | Pair CPU / wall ms | Lanes CPU / wall ms | Saved CPU / wall |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32,768 | 1 | .310 / .308 | 1.054 / 1.052 | .805 / .802 | 23.62% / 23.76% |
| 32,768 | 2 | .307 / .303 | 1.039 / 1.037 | .795 / .792 | 23.48% / 23.68% |
| 2,097,152 | 1 | 15.182 / 15.210 | 87.470 / 87.815 | 73.315 / 73.631 | 16.18% / 16.15% |
| 2,097,152 | 2 | 14.788 / 14.842 | 87.716 / 88.231 | 71.644 / 71.867 | 18.32% / 18.55% |

Both full-width comparisons clear the 2% gate. Setup
covers the shared plans and folds. Data preparation
and comparison are outside the field clocks. The
following trial includes the cost of carrying between
squares, which can dilute this gain substantially.

## Checked prefixes

Across the two real 103-bit prefixes, the four-octet
path won **24 of 24 CPU** and **23 of 24 elapsed** blocks.
Both runs passed the decision rule separately. Over 144
measured squares the CPU bill fell from 32.583727 seconds
to 30.336373 seconds, a **6.897%** saving (1.0741×).
Charging setup, both verification rows, warmup, decode,
checkpoint and recovery gives 96.980033 versus 94.731135
seconds, a **2.319%** saving (1.0237×). Elapsed savings
were 6.832% and 2.290%. These are pooled sums of measured
seconds from the same two trials.

Use the [previous inputs and bits](gfn_family_four_sign_connected.md#results--december-24-2026)
with a fresh paired control. The 332,193,281-bit exponent
for weight one used 34 ones in the timed part and checker
rows totaling 61 squares and 23 products. The 332,193,179-bit
exponent for weight two used 30 ones and 60 checker squares
plus 22 products. Both had all 2,097,152 entries active
in the first plane after 30 warmup steps. All eleven
planes and parity matched every six steps, including the
checkpoint at step 42. Both independent check equations
accepted each final endpoint. Each arm continued from its
own state. The checks used the original arithmetic.

| Weight | Clock | Pair 72 steps (s) | Lanes 72 steps (s) | Pair visit (s) | Lanes visit (s) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | CPU | 16.290732 | 15.190046 | 49.016540 | 47.918605 |
| 1 | wall | 16.380889 | 15.294502 | 49.529390 | 48.445776 |
| 2 | CPU | 16.292995 | 15.146327 | 47.963493 | 46.812530 |
| 2 | wall | 16.363740 | 15.212920 | 48.243449 | 47.088341 |

The first arm alternated every block and reversed with
weight. The first and second order columns give the
savings over the six blocks with Pair first or Lanes
first. The Lanes checkpoint also underwent two untimed
damage trials just before its timed restore. To check
sensitivity to a warm checkpoint, the final column uses
Pair's restart cost for both arms.

| Weight | Clock | Wins / 12 | Squares | Pair first | Lanes first | Visit | Equal restart |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 12 | 6.757% | 5.754% | 7.750% | 2.240% | 2.246% |
| 1 | wall | 11 | 6.632% | 5.300% | 7.949% | 2.188% | 2.193% |
| 2 | CPU | 12 | 7.038% | 7.047% | 7.029% | 2.400% | 2.391% |
| 2 | wall | 12 | 7.033% | 7.057% | 7.009% | 2.394% | 2.385% |

<details>
<summary>Charges outside the 72 steps in seconds and individual block clocks</summary>

| Weight | Clock | Setup | Fold plan | Warmup | Draws | Check steps | Decode | Verdict | Pair restart | Lanes restart |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 0.216027 | 0.007822 | 8.029186 | 0.014697 | 22.938273 | 0.169845 | 1.312194 | 0.037764 | 0.040515 |
| 1 | wall | 0.266717 | 0.013222 | 8.206662 | 0.015715 | 23.119623 | 0.170662 | 1.318041 | 0.037857 | 0.040631 |
| 2 | CPU | 0.129809 | 0.002554 | 7.583257 | 0.011739 | 22.384304 | 0.175948 | 1.341108 | 0.041779 | 0.037484 |
| 2 | wall | 0.130344 | 0.002558 | 7.613993 | 0.011820 | 22.552273 | 0.176958 | 1.349891 | 0.041872 | 0.037584 |

Each line gives weight, block, two arm indices in order
(0 Pair, 1 Lanes), then CPU microseconds and elapsed
nanoseconds for Pair and Lanes in that fixed order.

~~~text
1 0 0 1 1346932 1351858542 1260621 1266784500
1 1 1 0 1351179 1355900708 1256261 1262160625
1 2 0 1 1351054 1355915500 1251962 1256743958
1 3 1 0 1346171 1351443042 1255133 1260210250
1 4 0 1 1351325 1356761458 1268676 1276941375
1 5 1 0 1350442 1355308458 1259976 1266670834
1 6 0 1 1349896 1355458458 1266341 1284164625
1 7 1 0 1344829 1350211375 1255778 1261771458
1 8 0 1 1348766 1354990792 1337798 1363497166
1 9 1 0 1443692 1474457084 1255428 1262122875
1 10 0 1 1360464 1366201833 1256503 1261606959
1 11 1 0 1345982 1352382250 1265569 1271827000
2 0 1 0 1391656 1401889750 1276991 1284047833
2 1 0 1 1353667 1357873083 1256602 1261371792
2 2 1 0 1355495 1361682125 1260642 1266165917
2 3 0 1 1358699 1366144166 1260325 1266268042
2 4 1 0 1354865 1360478042 1267109 1274283666
2 5 0 1 1356154 1362344542 1256153 1260730750
2 6 1 0 1355128 1359688209 1258253 1262838625
2 7 0 1 1351329 1356856625 1258830 1263429959
2 8 1 0 1353115 1358365458 1261548 1266657708
2 9 0 1 1353548 1359521666 1261681 1267119167
2 10 1 0 1353446 1358348292 1265361 1271721583
2 11 0 1 1355893 1360547792 1262832 1268285250
~~~

</details>

## Scope and replay

These timings cover the first 102 updates only. They
leave both primality questions open. Adjacent blocks
share machine state and the two inputs are fixed. A full
interval has a very different ratio of verification to
primary work. Comparing these timings to a different day's
baseline would mix hardware variation with the algorithm.
The [T4 middle kernel](gfn_family_four_sign_device_delta.md#which-work-the-t4-bill-already-includes)
already uses signed products and shared Montgomery finishes.
Keep the [current conditional price](gfn_family_intervals.md).
The next host question is how much of the saving survives
on longer streams with the ordinary check spacing.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
and the [host runner](gfn_family_four_sign_host.py) on Apple
silicon. The ordinary three-arm mode remains available.
The terminal's field range and inverse assertions were
added after timing and checked on replay.

~~~sh
probe gfn_family_four_sign_connected.py --triage
probe gfn_family_four_sign_connected.py --lanes
probe gfn_family_four_sign_connected.py --lanes --reverse
probe gfn_family_four_sign_connected.py --check-only
probe gfn_family_four_sign_single_center.py
~~~

| M4 process, including builds | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Reduced checks and dense comparison | 6.08 | 6.89 | 287,375,360 |
| Weight one | 70.56 | 71.38 | 1,437,499,392 |
| Weight two, reversed | 68.85 | 69.48 | 1,456,013,312 |

One low-priority CPU thread. Additional replays and
development are extra. No GPU or Colab usage.

## Additional correctness test specified after the prefix results

Run the [interval driver](gfn_family_four_sign_interval.py)
with the new primary square, using the [existing synthetic
stream, check rows and midpoint table](gfn_family_four_sign_interval.cpp).
Require all reduced damage controls and agreement with
an independent GMP power after 1,048,576 steps, including
the restart. This tests a long dependent calculation at
64 words. Keep the full-width timing comparison above
as the sole speed measurement for this change.

The signed four-octet path matched GMP after all 1,048,576
steps. The stream used a first interval of 1,552 and 661
further intervals of 1,584. The two live checks used
3,850 squares and 1,382 general products together.
The three 4,144-step controls matched GMP too. All 18
altered or zero inputs were rejected. The long interval
took 3.598112 CPU / 3.612623 elapsed seconds including
live checks and restart. The process including builds,
additional checks and integer powers used 18.28 CPU /
18.80 elapsed seconds, peak RSS 259,997,696 bytes.

~~~sh
probe gfn_family_four_sign_interval.py --lanes
~~~
