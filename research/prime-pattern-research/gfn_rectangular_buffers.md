# Fixed correction words and wide image lifetimes

## Protocol · December 21, 2026

Test the two [shifted schedules](gfn_rectangular_stream.md)
priced at the rounded pilot rates. A naive 64-bit weight
fails at dyadic level 65 for the smaller mixed layout.
The archived single-position comparator also assumes that
eight divides the wide digit radix. The shift-one fixture
has radix four modulo eight.

* Use the actual mixed suffix of 842,972 bits and plain
  continuation, an all-ones mixed span and single bits on
  limb boundaries. Require C++ results identical to direct
  Python integer sums, the previous mixed digests, operation
  counts and endpoints. The sums must fit 66 little-endian
  32-bit limbs. Reject overflow. Use Horner doubling for
  the dyadic correction, never a machine-word level shift.
* Exercise the generated signed 11-to-6 field conversion
  with the physical shift-one base and two signed digits.
  Use the smaller ring \(C^4+1\), \(C=(2d)^2\), with
  GMP as the product backend. Require exact agreement with
  independent end powers and verify the adjacent-digit
  comparison including the negative wrap. Test malformed
  conversion, corrupt witnesses and changed inputs.
* Share only frozen seed and current image. Check for
  partial overlaps, stale reads and writes to another row.
  Allow a general product destination to be an entire
  operand after both inputs are read. Fit the two reserved
  dyadic scratch images. Use the empty odd slots for
  its cache and saved-factor/result pair. Include the
  physical engine allocation separately. Inject interrupted
  captures and in-place writes, clear all uncommitted state
  and replay using the same storage and a trusted seed.
  Reject publication before the nonzero and both row checks.
* Run locally under Clang undefined-behavior checks.
  This is a buffer and arithmetic rehearsal. Keep the
  current campaign budget unless a price assumption fails.

### Transfer to an actual search-list prefix

The first six fixtures passed in the 317-bit surrogate.
Add the first full span of the actual corrected shift-four
candidate at D=55,826,137,939 from the
[grid timing schedule](gfn_grid_t4.py). Include the proof
powers and g before rounding any exponent bits. Require
agreement of directed upper and lower prefixes through
1,048,577 bits. Check the truncating recurrence at reduced
height against the exact power. Use an independent direct
power for the reduced-ring endpoint, both cache layouts,
the same damage controls and separate operation checks.
Reject prices if the selected bound is exceeded.

## Scheduler and storage contract

The [ordered C++ scheduler](gfn_rectangular_rows.h) visits
the transition at distance d from the end, using the
widths from the [shifted proof](gfn_rectangular_stream.md).
For the odd correction add \((1+2(d\bmod b))c\).
For the dyadic sum double the previous sum when the
level drops, then add the chunk c. This includes the
last transition at d=0. For the running product of
interior samples stop before that last transition.
Induction gives the desired dyadic weights at the end
without ever storing \(2^{65}\) in a machine word.

All chunk and sum words contain 66 little-endian
32-bit limbs (264 bytes). Each update has a multiplier
at most two on the previous sum and at most 33 on the
chunk. The carry is at most 34, and the temporary sum
is less than \(35\cdot2^{32}\). A carry beyond the
last limb throws and invalidates the attempt. The
largest mixed saturation here was 2,098 bits. The
plain B=2,049 layout has up to 2,050-bit zero chunks.
The capacity guarantee is for the four selected layouts
with their stated uses. An arbitrary mixed bit pattern
at the plain spacing can overflow. All eleven individual
positions tested, including 63, 64, 65, 2,097 and 2,111,
survived extraction. Doubling bit 2,111 failed as required.

### Whole-image aliases

The [wide product](gfn_product.cu) finishes reading
both operands into work and second before issuing its
carry into the destination in the same ordered stream.
Entire left or right operands can be overwritten at
that point. Copies require disjoint images. The
[host backend](gfn_rectangular_buffers.cpp) models this
ordering, with synthetic 96 MiB strides for the range
checks and reduced GMP values for the arithmetic. It
rejects both an identical address and a one-word overlap
on setup. It checks every read for initialized state,
each write for row ownership and each copy for aliasing.

| Image locations | Use |
| --- | --- |
| 0 through b−1 | Odd buckets, then suffixes |
| 0, 1, 2, 3, b−1 | Last five odd factors after the fold |
| 4, 5 | Odd cache and saved factor, then reuse 5 as result |
| b | Dyadic product |
| b+1, b+2 | Dyadic cache and saved factor, then reuse b+2 as result |
| b+3, b+4 | Frozen seed and current validated sample |

Keep the engine's original input, work, table and second
as four further wide images. At \(6\cdot2^{22}\) words per
image the total wide side is \((b+9)\cdot96\) MiB, or
**1,632 MiB** and **2,496 MiB**. These projections include
the previously quoted 864 or 1,728 MiB accumulators. They
exclude the primary engine, draw and witness buffers, other
metadata and external checkpoints. The small host replay
does not allocate the projected GPU memory.

### Conversion and restart

The [driver](gfn_rectangular_buffers.py) generates the
[rounded signed export](gfn_rounded.py) for each base.
It supplies two signed-field positions representing
\(u+C^2v\), scaled by \(2^{-64}\) in each of the eleven
fields. The actual convert, verify and read-wide routines
produce four radix-C digits on six fields. Readiness is
granted after both positions and the carry witness pass
validation. Compare the redundant export against ordinary
product digits with the [two-position rule](gfn_symmetric_carry.md#comparing-whole-checkpoints).
Reduce both factors modulo eight before multiplying in
the lookahead, since a full 80-by-80-bit product can
overflow signed 128-bit arithmetic.

For each base, 625 complete legal carry tuples passed
and 500 bad wrap signs failed. In independent JS integer
checks over three bases, the old one-position rule missed
544 of 625 valid pairs on each of the two shift-one
fixtures. The sign on the last exact outgoing carry
matters even when the lookahead residue is insensitive
to the negation.

The commit flag is cleared before touching mutable state.
Each retry invalidates every slot and starts at the trusted
seed. In each of four mixed cases, interrupt at events
1 through 8, the midpoint, the penultimate comparison and
the final comparison before publication. All **44 retries**
matched the original sums and endpoint using the same
backing storage. Cuts include half-written captures and
a completed odd update before the dyadic write. Three
independent changes to the signed input, staged field
and witness were rejected per case. An injected zero
endpoint gave mask 7, damage to just the odd or dyadic
row gave 1 or 2, and flipping the last exponent bit
after dispatch gave 3. All 28 corruption attempts were
denied publication. This tests in-memory permission to
commit. The [earlier checkpoint controls](gfn_stream.py)
cover atomic disk replacement and controller anchors.

## Bit streams and measured results

For the shift-one crossing use the physical low bits of
the earlier corrected power, resetting the local surrogate
seed to three. Continue from that endpoint over a plain
span. Also start a saturated span at three. The shift-four
fixture starts at the actual leading one of the corrected
power. For \(D=55826137939\), W has 198 bits and g has
254. W omits the 11 axis and g includes it. Carry low
and high dyadic bounds through 23 squarings and round
outward beyond 1,049,856 bits after each square. Divide
by \(Wg\) with outward rounding and require agreement on
all 1,048,577 leading bits. This recurrence also matched
exact division after 16 squarings.

An independent directed MPFR calculation with precision
\(2^{20}+80\) gave 299,474,715 bits in the full odd quotient
and matched the prefix SHA-256 including its leading one.

~~~text
cb9cdf8d944ab3aa2dc9134c898db35749d1ca05d4ec0ea0cfdb2fbfa0cd6873
~~~

Backward extraction from that prefix independently gave
the same four sum digests and the same shift-four reduced
endpoint. Each Python reference checked a single full
power without grouped chunks. All eight C++ cases matched
the Python sums, endpoints and exact counts. P below
excludes the spare provided in the cost model. Heads
include copies and initializations to three.

| Input | b | Captures | S | P | Heads | Sum bits |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Shift one crossing | 8 | 518 | 4302 | 1137 | 21 | 2040, 2097 |
| Plain | 8 | 513 | 4161 | 1061 | 29 | 0, 0 |
| Saturated | 8 | 518 | 4305 | 1137 | 21 | 2042, 2098 |
| Shift one crossing | 17 | 529 | 4174 | 1152 | 32 | 1998, 2021 |
| Plain | 17 | 513 | 4128 | 1069 | 38 | 0, 0 |
| Saturated | 17 | 529 | 4178 | 1152 | 32 | 2000, 2023 |
| Shift four prefix | 8 | 518 | 4303 | 1137 | 21 | 2041, 2097 |
| Shift four prefix | 17 | 529 | 4176 | 1152 | 32 | 1999, 2022 |

Across the eight clean executions, 4,167 captures and
55,475 capture, arithmetic and comparison events included
8,981 products overwriting their left operand and eight
overwriting their right operand. The host moduli have
317 and 318 bits. The interface and schedule have passed
these tests. The full-size transforms, device ordering
and sustained timing with live checks remain to be
measured. No speedup is credited. The combined rounded
projections from [the pricing study](gfn_rectangular_stream.md)
still require a joint implementation. Next connect the
same C++ scheduler to the physical wide transform and
exercise the shift-one adjacent-digit comparison on full
fields before drawing timing conclusions.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rectangular_buffers.py
~~~

Two low-priority M4 runs including the first fixture
took 5.24 CPU / 5.61 wall seconds with peak RSS 157,794,304
bytes. The final two-base run took 3.10 CPU / 3.32 wall
seconds with Clang undefined-behavior checks. The independent
MPFR run took .13 CPU / .16 wall seconds with peak RSS
28,065,792 bytes. No GPU or cloud compute.
