# Rounded signed roots on the eleven-field square

## Protocol · December 21, 2026

The [earlier signed square](gfn_pair_connected.md) took 5.28%
longer than the incumbent. Its biggest table grew 40% and
each root product used two signed high halves. Try a nearest
fixed-point quotient in place of the Montgomery root. In the
last three levels store only the quotient. Keep both words in
the earlier broadcast levels. Keep the signed primes, exponent,
parity-free carry, lift guard, checkpoint and proof path.

* Prove the signed product bound, including roundoff in both
  the root and the high product. Verify exact root regeneration
  at every packed slot. Check positive and negative extrema,
  ties, corruption, both wrap signs and the ordinary CPU square
  on all eleven full arrays. Repeat both connected input tests
  through plain and tripled squares under undefined-behavior
  checks. Require fewer deep read sectors than either prior
  layout, no extra barriers and a smaller total virtual
  instruction count than the incumbent before device work.
* Use one idle zero-balance T4 on the high input with the
  existing watchdog and 210 s cutoff. Require independent
  six-field agreement on every block and the same GMP and
  damage controls. Divide each block into four contiguous
  slices. Alternate which engine goes first in the pattern
  ABBA or BAAB, reversing the leading engine with the earlier
  block order. Charge the actual numbers of steps, one draw
  and refresh per phase and its final checked export. Also
  charge the common peak preparation in a second comparison.
* Require more than 1% total improvement under both overhead
  rules, positive gains in both phases, halves, leading orders
  and actual slice orders, zero local bytes and no reported
  spills. Repeat on the low input with reversed orders only
  after a pass. Keep the old price until both runs pass.
  Use the higher observed absolute peak and previous rates
  scaled by matched peak and mean ratios per phase, keeping
  the old screening, recovery, proof and audit budgets and
  the larger boundary charges. Short device runs test the
  arithmetic path and give conditional throughput estimates.

## Short multiplication and terminal bounds

Write \(R=2^{32}\), let \(q\) be any of the eleven signed
primes with \(7q<2R\), and let w be a centered field root.
Store \(t=\operatorname{round}(Rw/q)\), also signed. Since
\(|w|\le(q-1)/2\), the rounded magnitude fits below \(R/2\).
For signed 32-bit a and b define
\[
 h(a,b)=\left\lfloor(ab+R/2)/R\right\rfloor .
\]
The multiply and addition fit a signed 64-bit accumulator.
The implementations use arithmetic right shift on signed
negative integers. The reconstruction \(h(t,q)=w\) is exact
since the real error is at most \(q/(2R)<1/7\).

Use \(y=xw-q h(x,t)\). This keeps two low products and
replaces the two high products in the earlier signed path
with one rounded high product. Its error satisfies
\[
 |y|/q\le 1/2+|x|/(2R).
\]
At \(|x|\le 7q/4\) this is strictly below \(3/4\).
Reducing the difference of the low products modulo R and
interpreting the result as signed therefore gives the exact
integer y. At \(|x|\le q\) the ratio falls below \(9/14\).
The original forward and inverse bounds and root signs apply.

For the last two-term square the reduced inputs x,y have
magnitude at most q. The weighted z has magnitude below
\(9q/14\). The old terminal Montgomery division of
\(x^2+yz\) adds a correction of magnitude at most \(q/2\)
after division by R. Its even output E satisfies
\[
 -67/98 < E/q < 95/98 .
\]
Thus each adjacent difference has magnitude below \(81q/49\)
and the sum lies between \(-134q/98\) and \(190q/98\).
A nonnegative sum is below \(2q\). A negative sum wrapped
as an unsigned word exceeds \(R-134q/98>2q\). This permits
one unsigned comparison followed by adding or subtracting
q, even when the true sum exceeds signed INT_MAX. Apply this
test only to the first even pair.

On reversed odd outputs the numerator is \(2xz\). Each
result has magnitude less than \(85q/98\), giving pair
sum and difference below \(85q/49<7q/4\). On ordinary odd
outputs the numerator is \(2xy\), with magnitude after
reduction below \(15q/14\). Center one sibling in each such
pair. The resulting sum and difference are below \(11q/7\).
Every later inverse receives one reduced sum and one compact
product and works within the original signed limits.

## Table geometry and local validation

Per field the earlier levels use 131,072 forward pairs
and 26,224 inverse pairs including alignment padding.
The last three levels use seven rows of 131,072 scalar
quotients for the forward table and three such rows for
the independent inverse entries. The two deepest terminal
references per quartet include the mirrored roots. The
result is 6,501,248 bytes per field, **71,513,728 bytes**
in total. The signed and incumbent tables occupy 129,185,408
and 92,274,688 bytes respectively.

At each of 45,056 middle warps the last levels consume
three forward, eight terminal and three inverse roots per
lane. Each read sees 32 consecutive indices in one direction
or the other, on aligned 128-byte boundaries. A 32-byte
sector model gives 56 requested sectors per warp versus
112 for the previous signed layout and at least 112 for
the incumbent if the compiler reuses all repeated roots.
The difference of 80,740,352 requested bytes per square
includes reads that might hit cache. Cache and issue costs
still require device measurement.

The [generator and host driver](gfn_rounded.py) verified
14,417,920 compressed entries, all 23,068,672 output words,
and nine full boundaries on the two inputs under Clang
undefined-behavior checks. A corrupted compressed inverse
changed 1,048,576 outputs. A separate integer replay tested
7,208,960 signed products including 180,340 rounding ties
and 8,650,752 terminal quartets. The transform and carry
used 9,393,111,552 virtual instructions per square, down
8.93–9.09% on earlier declarations and 9.34–9.51% with
the reference pairs aligned to eight bytes. All barriers
matched. Both complete CUDA payloads passed local syntax
checks with temporary runtime declarations. The main M4
replay used 23.22 CPU / 24.72 wall seconds, peak RSS
369,311,744 bytes. The syntax passes used 2.44 CPU seconds.

## What a measured gain would buy

Hold the [same selected lists](gfn_order_remainders.md)
and keep the old incident capacities, retries, draw, export,
proof and independent replay charges. For the signed rounding
guard the [conditional risk comparison](gfn_pair_envelope.md)
allows the original quotas. At the recent peak prices, apply
the same hypothetical fractional reduction to both primary
phase times. Recompute the joint width credit and terminal
credit, leaving the valuation order intact. Restore the
original worst retry price after the phase transfer.

| Primary reduction | Nominal shift-four T4-years | At 99% density |
| ---: | ---: | ---: |
| 0% | 114,396.698 | 115,537.094 |
| 1% | 113,312.713 | 114,442.098 |
| 2% | 112,228.728 | 113,347.103 |
| 5% | 108,976.773 | 110,062.116 |
| 10% | 103,556.849 | 104,587.138 |

For reproduction use the [phase driver](gfn_phase_transfer.py)
with \(m=(1-r)M,\ p=(1-r)P\) in the peak row of the
[terminal calculation](gfn_order_remainders.py). Add back
\(1.05\cdot\mathrm{retries}\cdot2^{20}(M-m)\) seconds.
This sensitivity uses the nominal 1,653,856 and reduced-rate
1,670,641 jobs and the original 79-bit screen. The projected
cost includes the risk allowances in the original budgets.
Differences in actual throughput, protected boundaries and
prime yield can exceed the smaller rows' savings.

## Timing controls and reproduction

The [interleaved driver](gfn_rounded_t4.py) advances both
branches by 99 mixed steps per slice. Plain slices use 96
steps except the last slice of the fourth plain block,
which uses 97. Each arithmetic timer includes exactly one
slice. Both engines advance through the same contiguous
sequence before a checked export. The [offline replay](gfn_rounded_replay.py)
checks the weighted block means against the 32 slice pairs
and the protected receipt against all 38 source files.
The two pinned source digests are
`b39f39e76dd54f58bc01146fc741613e10fa41fe0fc2dba421da494b8971133d`
and `af2b250cce01a56982c5bd3049e8fe8b255c1477f7e6718e80206caf39245123`.
Synthetic controls rejected 402 damaged timing or format
records, ten local-memory or spill mutations and ten
receipt or manifest changes. One artificial improvement
survived the old block comparison and failed the new check
by actual execution order.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded_t4.py --point high
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded_budget.py --sensitivity
~~~

## First measurement

The high input passed both GMP checks, the eleven damage
controls and all eight block comparisons. Each of the 32
slices favored the rounded path. The timing advantage
decreased from 2.0022% in the first half to 1.1637%
in the second. The original-first slices saved 1.2597%,
the rounded-first slices 1.8798%. The smallest individual
saving was 0.0342%. With actual preparation and final
exports the totals were 15,747.9888 and 15,502.0788 ms,
a 1.56153% reduction. With common peak preparation the
reduction was 1.56043%. A separate calculation from the
raw timings reproduced both comparisons and all win counts.

The measured register counts were 63, 64, 80, 59 and 59.
All five kernels reported zero local bytes, no spills and
2, 2, 3, 4 and 4 active blocks per SM respectively. The
high trial therefore advanced to the reversed low input.
Build 19.609 s, trial 131.177 s, idle at 182.850 s after
one poll timeout and 18 live meter checks. The ceiling
estimate was 0.067045 CU with zero metered CU.

High attempt `068a4f8c2f9a480fab1c01fbce3f509b`, report SHA-256
`c554c77cded147d721b5aa533bf2433318a6c47c3b787bedd6b94f8f623c3c30`.

## Transfer check before repricing

The physical timing fixtures use bases divisible by 256.
Generate the signed carry, redraw and export for two actual
shallow-list endpoints, \(2\cdot425666959249\) at the first
shift-one cut and \(16\cdot55826137939\) at the seventh
shift-four cut. The first gives \(C=4\bmod16\). The existing
series reference assumes that the high limb is an integer
after multiplying the numerator by \(C/16\), an assumption
that fails on the five-position small check. Generalize it
to integral quarters with an explicit low residual. Require
all original GMP sizes and both complete physical sequences,
all six staged words, corruption and wrap checks. Require the
previous benchmark payloads to retain their pinned hashes.
Also check the new device kernels for register-array spills
in virtual code. A physical arithmetic check on a structured
input cannot establish sustained speed on the search lists.

## Replication, release and independent replay

The reversed low trial passed the same GMP, damage and
independent six-field checks. Its five register counts,
active block counts, spill and local memory results matched
the high trial. Build 15.665 s, trial 133.254 s, result
received at 160.990 s, 43 live meter checks. The trial
endpoint disappeared before the shared account became idle.
The original release routine recorded idle at 449.169 s.
The elapsed ceiling of 0.164695 CU includes that wait.
Both assignments closed with zero metered CU.

Low attempt `974d89758c774b3aab3c356c9d25d9b6`, report SHA-256
`1ce696c335901d61596bb9534737e26db28038b25c9ae47d1cf8607c7817a2b3`.

The joint offline replay accepted both receipts and both
38-file manifests. Each engine processed 3,121 steps on
each input. The comparisons include the actual draw,
refresh and final checked export for each phase. Build,
warmup, GMP, reference and intermediate audit times enter
the measured trial wall times above.

| T4 input | Original ms | Rounded ms | Time saved | Block wins | Slice wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| High | 15,747.9888 | 15,502.0788 | 1.56153% | 8/8 | 32/32 |
| Low | 16,133.8147 | 15,883.3297 | 1.55255% | 8/8 | 31/32 |
| Both | 31,881.8035 | 31,385.4086 | **1.556985%** | 16/16 | 63/64 |

The combined speedup was 1.0158161×. With common peak
preparation, savings were 1.56043% and 1.55142%. The
first slice of the last low plain block took 5.3851051 ms
per step against 5.3615055 ms, a 0.44017% loss.

Using arithmetic alone, mixed and plain phases saved
1.49218% and 1.63078%. The original-first and rounded-first
slices each covered 3,121 steps and saved 1.19494% and
1.92345%. The first and second halves saved 1.84068% and
1.29663%. Dropping one block at a time gave 1.49280% to
1.61737%. Independent calculations on the raw reports
reproduced the gains and win counts. The slices share
hardware, states and timing conditions. The experiment
has only two assignments.

## Search-list arithmetic

The two search bases were 851,333,918,498 and 893,218,207,024.
For \(N=B^{2^{23}}+1\) these give 100,076,932 and
100,251,899 digits. The [host reference](gfn_pair_connected_test.cpp)
uses \(C=B^2\). For the scaled numerator a choose
\(o=\lfloor(a+7)/16\rfloor,\ r=a-16o\). Put
\(z=r(C/4)\), \(h=\lfloor(z+1)/4\rfloor\). Then
\[
 Ch+(z-4h)(C/4)=rC^2/16.
\]
This keeps the residual exactly in the low limb. Rebalance
the two limbs by one carry if necessary. Feed the negative
of the last outgoing carry to the first limb to implement
the negacyclic wrap.

Both bases passed GMP checks at lengths 4, 5, 8, 16 and 32
and exponents 1, 2 and 4. At full width the two structured
trajectories each ran a tripled square and a plain square.
The nine exports checked all six wide words per position
and rejected the corruption and incorrect wrap controls.
Both virtual device builds passed with 770 instructions
for either carry multiplier and 243, 491 and 840 for
refresh, conversion and validation. The PTX scan found
zero local memory operations or calls. The new grid run
used 16.97 CPU / 18.43 wall seconds and peak RSS
369,328,128 bytes on the M4. The two original fixtures
passed all nine boundaries again in 13.81 CPU / 14.58
wall seconds. Regenerating their payloads reproduced
both source digests exactly.

An independent direct integer replay over all eight cut
points on each grid passed 816 equalities over 50,400 limbs,
including 2,040 fractional high splits. At even physical
length the squared series is even and the fourth power has
a factor of four. The odd length five control exercises a
fractional split missed at full width. These runs establish
arithmetic agreement on structured inputs. Both full
primality decisions and sustained search-list timings
remain open.

## Conditional price at 50% discovery odds

The [cost driver](gfn_rounded_budget.py) uses the larger
of the absolute peak and the historical rate multiplied
by either the peak ratio or the mean ratio, maximized over
both trials per phase. The recent mixed and plain prices
move from 6.22489310 and 6.14686730 to 6.15574974 and
6.07475039 ms per step. The model keeps the previous retry
rate as a floor. It charges 683 draws at 23.203218 ms
and 684 exports at 7.492969 ms per interval, including
the maximum start measurement for both engines as an
export ceiling. This gives 20.97298869 s per interval,
up 2.283444396 s. The nominal shift-four calculation
allows 3,289,210 retries.

| Scenario | Jobs | Original T4-years | Rounded T4-years |
| --- | ---: | ---: | ---: |
| Shift four, recent | 1,653,856 | 114,396.698 | **113,223.428** |
| Shift four, 99% density | 1,670,641 | 115,537.094 | 114,351.897 |
| Shift four, adverse | 1,653,856 | 115,810.690 | 114,621.830 |
| Shift one, recent | 1,653,816 | 114,490.560 | 113,321.867 |

The recent shift-four difference is **1,173.270 T4-years**,
1.025615% saved or 1.010362×. Independent repricing
matched this result. The calculation uses the separate
[shift-four](gfn_shift_four.md) and [shift-one](gfn_disjoint_grid.md)
40-bit inventories of 3,717,087 and 3,814,565. It assumes
enough 79-bit survivors, the prior conditional prime density
and incident model, and transfer of relative rates from
the two benchmark inputs. It retains screening, proof,
independent verification, recovery and audit costs and
the [existing terminal and width bounds](gfn_order_remainders.md).
The [rectangular checkpoint proposal](gfn_rectangular_checks.md)
requires a joint implementation before combining savings.

For the nominal shift-four case, also including the mean
ratios in the second halves as price floors gives 113,235.833
T4-years. Using the worst paired blocks gives 113,353.055.
Using each phase's worst individual slice gives 114,400.579,
3.881 years above baseline. The second-half check responds
to observed timing drift. These are sensitivities.

Increasing both rounded phase times by 1% gives 114,295.297
T4-years. An increase of 1.1% gives 114,402.484. Bisection
of the common multiplier in the price function on [1, 1.04]
gives break-even at 1.09460% extra step time. Alternatively,
each extra 100 ms per export leaves 25.858 years saved,
with break-even at 102.25356 ms. The nominal advantage
therefore depends on sustained performance over roughly
333 million steps per job. The next test should compare
longer, order-balanced intervals on search-list bases,
including redraw and protected export at their normal
cadence. Check all independent reference endpoints.

### Offline reproduction

The last command reads the two saved trial directories.
It rechecks both receipts, all source hashes, trial gates,
risk quotas and budget sensitivities. The final joint
replay took 1.51 CPU / 1.64 wall seconds, peak RSS
76,054,528 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded.py --only grid
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded.py --only connected
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded_budget.py --attempts 068a4f8c2f9a480fab1c01fbce3f509b 974d89758c774b3aab3c356c9d25d9b6
~~~
