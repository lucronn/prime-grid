# Removing private seeds on both axes of the GFN search

## Protocol · December 21, 2026

The [left-only plan](gfn_private_prefix.md) retained 4,670,380
shallow survivors. Independently counted private axes give a
720-row and 350-column control with 108,113 common live products.
The strongest original-degree screen at 4,550,000 or more
survivors is expected near 653 rows and 495 columns. Test
whether protecting cheap, short jobs improves the total
at matched odds even if it saves less on the screen.

* Compute the exact private incidence graph after the same
  24 progression primes below 32 bits. Test the control
  against a separate digest. Bound the screening savings
  of **any** private cuts retaining the stated population.
  Use the fact that the two deleted degree sums overcount at
  most one per intersection, also bounding how many incident
  edges each vertex can share. Compare with exact prefix optima.
* Compare a deterministic degree ranking against a greedy
  ranking that updates degrees, price losses and intersections
  after each deletion. Proxy removal cost in millionths of
  a T4-year per candidate is
  \[
    .172(700-b)_+ + {\bf1}_{b\le512}(67w/G-24),
  \]
  using the original width floor w, width range G and price
  bin b. Round to the nearest integer. Use multiples 0, .5,
  1 and 1.5 of this penalty. At each step maximize net credit
  per newly lost shallow survivor, charging 250,626 per row
  or 294,503 per column before the penalty. Compare at
  4.55, 4.60 and 4.67 million retained survivors. Keep the
  prefix immediately before crossing each bound. Compute the
  actual discrete invoice for each option, conditional on the
  sign gates passing. Select one cut maximizing the smaller
  reduction in the two rates. Freeze it before fresh sampling.
  Do not claim the proxy attains a global optimum.
* Keep all internal instructions and fixed charges. Rebuild
  short right batches from retained keys. Verify the seven
  full-width host positions, failure paths, old calling
  conventions, hit stride and the single-key tail. Account for
  the possibility that a previously failing composite joins.
  Use the joint tariff with full confirmation and memory
  charges. Hold the 79-bit screen depth fixed.
* Use fresh seeds 20261221950, 20261221951 and 20261221952
  for progression positions, price ranks and weighted ranks.
  Apply the [same simultaneous prefix tests](gfn_private_prefix.md)
  with the last bin of size at most 3,660,605. Keep both
  harmonic bounds and debit another \(10^{-10}\) above the
  left-only model for this new study. Require every statistical
  gate, the same score threshold .500087571661 at both rates,
  and failure one job below. Require at least 30 modeled
  T4-years saved in both cases over the left-only plan and
  positive additional savings with only half the *difference*
  in screening credits. Report the best original-degree
  control's conditional bill separately. All omitted inputs
  remain unresolved. No device runs or target prime labels.

## Frozen selection before confirmation

The full-penalty greedy path at the 4,550,000 target removed
714 left entries and 424 right entries. It retained 4,550,218
shallow survivors and projected a smaller gain across the two
prime rates of 49.535379 years. The best conditional
degree-order result was 40.894007 years. SHA-256 values on
ascending little-endian uint32 arrays, in order of deleted
x axes, deleted y axes, and retained D, are

~~~text
09a30a9abda5f61089dc68d201be81f736a58f51f4f9a16e09ff698e4b7e5f3b
8fe11d01723aaab818a56a3983afbbb674d1969a76ae0d84cac2937cbee7d33f
209fb67bfda013f6b34a0197eb510efe6d4853578f6016a5bf6a942dca1bf07f
~~~

Only this cut receives fresh signs and arithmetic confirmation.
The degree checks and selection use the original shallow
inventory and archived prices. They have no access to the
new sign statistics or any target primality labels.

## Incidence counts and the ceiling for arbitrary cuts

Use the [original grid](gfn_doubled_order.md) with x in
[62750,68300) and y in [49620,54009), excluding multiples
of three, clipping the product, deduplicating and requiring
a primitive odd valuation vector. Each private axis has a
prime occurring once in that axis and absent from all other
axes on **both** sides. A product containing that prime
has just one representation, including products where both
axes are private. The 1,191 private rows and 838 private
columns match the two sets of literal terminal instructions
exactly. After 24 progression primes the 6,413,294 distinct
survivors include 2,196,433 row incidences, 1,940,449 column
incidences and 623,408 common products. The 720/350 control
loses \(1149133+648959-108113=1689979\), leaving 4,723,315.
Its [digest check](gfn_joint_seeds.py) passed.

Let \(d_i,e_j\) be the degrees and \(E_{ij}\) the live
intersection indicator. Deleting row and column sets S,T
loses exactly
\[
 L_0=\sum_S d_i+\sum_T e_j-\sum_{S\times T}E_{ij}.
\]
At this reference define \(a_i=d_i-\sum_{j\in T}E_{ij}\)
and \(b_j=e_j-\sum_{i\in S}E_{ij}\). For another cut adding
p rows and q columns and restoring r rows and s columns, let
A(p), B(q) be the smallest sums of a and b of the specified
sizes outside the reference sets. Let C(r), D(s) be the same
for −a and −b inside. Expand the bilinear term. Both changes
of the same sign can save at most one per changed pair.
Opposite signs only increase loss. Consequently
\[
 L\ge L_0+A(p)+B(q)+C(r)+D(s)-pq-rs .
\]
Omitting the two products is unsafe. In a two-by-two control
with only the bottom-right edge and external row degrees
(0,1), column degrees (1,0), losing three permits removal
of both rows and two columns. At 130 right keys that earns
228 calls. The linear relaxation at the empty reference
with z=1 incorrectly caps it at 218.

Let \(c(l,t)=22l+25t+109(23-\lceil(2926-t)/128\rceil)\)
be the upper-tariff credit per full join. For positive
integer z compute
\[
\begin{aligned}
 P(q)&=\max_p\{(22z+10q)p-10A(p)\}-10B(q),\\
 R(s)&=\max_r\{(-22z+10s)r-10C(r)\}-10D(s),\\
 M&=\max_{q,s}\{zc(|S|,|T|+q-s)+P(q)+R(s)\}.
\end{aligned}
\]
Here P and R include all changes on the left. Maximize
each inner sum by taking sorted positive gains. This bounds
\(zc-10(L-L_0)\) above by M, so every cut retaining at least
N survivors earns at most
\(\lfloor[M+10(6413294-N-L_0)]/z\rfloor\).
The [design driver](gfn_joint_seeds.py) checked 512 small
cases. An independent implementation checked 36,864 including
the batch step, with 3,342 failures if both interactions are
omitted. The achieved column below maximizes calls over all
pairs of original-degree prefixes, with ties by axis value.

| Minimum N | Rows, columns | Retained | Achieved | z | M | Any-cut upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4,723,315 | 675, 392 | 4,723,336 | 24,977 | 779 | 19,481,513 | 25,008 |
| 4,670,380 | 678, 416 | 4,670,395 | 25,643 | 781 | 20,064,239 | 25,690 |
| 4,670,000 | 685, 410 | 4,670,120 | 25,647 | 781 | 20,066,607 | 25,695 |
| 4,600,000 | 700, 432 | 4,600,066 | 26,527 | 782 | 20,801,496 | 26,601 |
| 4,550,000 | 653, 495 | 4,550,007 | 27,177 | 784 | 21,373,168 | 27,261 |

At the last target this encloses the best possible screen
reduction in [309.603,310.560] T4-years. The bound concerns
the screen alone under the specified tariff.

## Choice at equal discovery odds

Each entry gives the smaller conditional reduction against
the [left-only bill](gfn_private_prefix.md) across nominal
and 99% density, in T4-years. The four greedy columns use
updated degrees and the stated multiples of the penalty.

| Minimum N | Original degree | 0 | .5 | 1 | 1.5 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,670,000 | 38.315 | 37.737 | 44.111 | 46.078 | 45.107 |
| 4,600,000 | 40.617 | 40.484 | 46.955 | 48.935 | 48.198 |
| 4,550,000 | 40.894 | 40.540 | 47.530 | **49.535** | 48.748 |

The 653/495 degree control at bin 537 has 3,658,839 entries
with lower width sum 1,943,861,580,428. Its conditional
invoices are 101,068.2670 for 1,653,951 jobs and 102,070.2720
for 1,670,694. The chosen cut earns 542 fewer screen calls
yet retains more short jobs. An independent implementation
using integer cross-multiplication reproduced the selection.
Loss is \(1167692+830494-135110=1863076\) for the chosen cut.
All skipped candidates remain unlabeled.

## Changed batches and composite positions

The [host mirror](gfn_bounded_join.cpp) keeps all 1,205
internal values, the original output strides, 32,308 workspace
bytes and 10,064 reads of product operands. Compact each set
of omitted literals into its own unused suffix. The retained
2,986 left and 2,502 right keys need 20 right batches, the
last with 70 keys. A batch with m leaves costs
\(3(m-1)+2+h(2k-1)\) calls, where
\(h(e)=\lfloor\log_2e\rfloor+\operatorname{popcount}(e)-1\).
Each literal costs 22. A removed right leaf saves a further
three calls and an eliminated batch saves \(h(2k-1)-1\).
The [original upper tariff](gfn_doubled_screen.md) uses
110 for the inversion power. It gives 26,635 calls of
credit, with every Euler survivor charged for a full join.
The earlier bands, mask, tag bounds and fixed charges are
kept in full. This moves the projected screen price from
2,727.500696 to **2,424.072405 T4-years**.

A composite may change its batch outcome. For \(q=4033=37\cdot109\),
\(L=4,k=504\), the base-two gate passes. The test
\((256\prod y)^{4032}=1\bmod q\) passes for [5,11] and
[2], fails for [5] and [2,5]. To preserve the tag bound,
define the comparison population at **every** masked q
using all original x powers and the mathematical inverse
powers for every unit y. For nonunits a true hit is
impossible. A successful batch check proves all its
inverses exact. Thus every retained visit, alias and true
pair is covered by the fixed comparison population for
each hash draw, including positions rejected by the old
batch execution. This argument uses the original all-pair
bounds, independent of which positions the old host reached.

The [checks](gfn_joint_host.py) matched direct powers for
38,416 keys at seven positions, one alias at 79 bits, zero
true hits. Saved calls before confirmations were 26,596,
26,611, 26,617, 26,626, 26,626, 26,641 and 26,479 in the
original order including the 82-bit arithmetic control.
A single-leaf tail, old entry points, invalid counts, two
Euler rejections, a pre-mask nonunit at 80 bits and 64/65
planted true hits with forced tag collisions and an output
canary all passed. The older six-position grid and the
left-only seven positions reproduced their original savings.

## Fresh sign and price results

Of 262,144 fresh proposals, 9,998 supplied progression
prime positions. With 194 strata and 1,939,612 rank draws
the 2,156 nonempty prefix fractions ranged from .49883994
to .50201708. The weakest log lower bound was 61.012548
on the first 2,314 entries, exceeding 32. At bin 523,
3,657,406 entries have lower width sum 2,002,138,148,363.
The upper and weighted tests had (sum, square sum)
(69,880,890, 993,339,611,166) and (159,796, 2,634,280),
giving log lower bounds 45.460866 and 72.548088 against 26.
The position, price-rank and width-rank SHA-256 values are

~~~text
94150420ed02e978fea28d4dbb676919a3954382a7038ea1adf64a7796a115d9
a5d81e39fd62b81ed207a2476683d43d33acac4991b45950efe7c07b90c752d3
e4c452c7960d31b9631c684da83abf0b8e05ecf5203d7e5f007fc947af06b30f
~~~

Under the [conditional higher-lift model](gfn_sign_prefix.md)
the mean deep supply is at least 1,689,040.9216. Use the
[weighted exposure](gfn_weighted_signs.md), all original
prefix recovery charges, \(3\cdot10^{-10}\) additional
sampling allowance and [protected rates](gfn_transition_budget.md).
The quota includes both execution allowances, original
worst-case retry bounds, 41 extra replay pairs, the dispute
and winner costs, and 100 years for proof and audit.

| Quantity | Nominal | 99% density |
| --- | ---: | ---: |
| Jobs | 1,653,886 | 1,670,628 |
| Total and slow retry caps | 3,289,270 / 1,056,573 | 3,322,540 / 1,065,875 |
| Expected missing jobs upper | 13.452915 | 22.459761 |
| Expected excess in prefix upper | 50.771783 | 16.583110 |
| Expected width savings lower, bits | 750,369,748,875 | 750,394,931,508 |
| Score one job below | .500087510392 | .500087367405 |
| Score at quota | .500087720130 | .500087574819 |
| Last passing common incident increase at frozen caps | 185 ppm | 6 ppm |
| Six-field control, years | 109,532.970423 | 110,621.063250 |
| Protected total, T4-years | **101,059.751757** | **102,061.630590** |
| Saving over left-only | 51.342969 | 49.535379 |
| Saving at half the added screen credit | 24.941803 | 23.134213 |
| Relative reduction | .050779% | .048511% |
| Speedup | 1.000508× | 1.000485× |
| With extra 100 ms per export, years | 102,207.185039 | 103,220.679079 |

Both gates pass. The next incident ppm fails in each case.
An independent audit matched the sets, moments, score
transitions, caps and both bills. Against the older
[six-field recovery plan](gfn_prefix_recovery.md) the
reductions are 8,730.051 and 8,810.717 T4-years, 7.95160%
and 7.94672% or 1.086385× and 1.086327×. The device rates
come from two short protected runs. The 79-bit census, long
throughput, actual prime rate, fault law and target proof
remain unmeasured. The screen alone still exceeds one year.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_seeds.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c --design
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_seeds.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_private_prefix.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
~~~

The design, confirmation, diagnostic replay and two
regressions used 16.16 CPU / 16.91 wall seconds on a
low-priority M4 thread, peak RSS 555,499,520 bytes. Separate
audit totals were 5.070 CPU seconds on selection and prices
and 1.82 on the host join. No new GPU work or target labels.
The bound leaves less than one year of additional screening
credit beyond the degree control at the last supply target.
Investigate a mathematical predictor with finer resolution.

