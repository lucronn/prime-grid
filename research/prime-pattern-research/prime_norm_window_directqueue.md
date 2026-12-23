# Matched direct and due-queue pilot

## Protocol · December 20, 2026

Challenge the [20 MiB publication schedule](prime_norm_window_directblocks.md)
against the original 8 MiB flags. Predict lower median elapsed
CPU on **both** independently drawn inputs, including list setup
and queue initialization. Require identical final flags and
exact continuations on the same origins. Test the historical
component prices for each input and layout separately using
the median of three passes. Reject the component price on any
median miss. Report negative results, range and order effects.

* Compare \(S=D=2^{23}\) with \(S=20\cdot2^{20}, D=4S\).
  Use the same contiguous \(120\cdot2^{20}\) stream positions
  in every timed pass. The old layout marks each full segment
  directly, then serves the due buckets. In the new one, mark
  direct primes from \(2^{20}\) up on the whole segment,
  then for each 4 MiB tile mark every smaller prime and drain
  its \(2^{16}\)-position slices. Count all direct-record
  visits on missed and repeated passes. Compress the byte flags
  as part of the timed scan, checking the complete packed result
  against an independently constructed progression union.
* Use sample primes above 13. Below \(2^{16}\) take distinct
  one-in-32 ordinal phases. In each octave from \(2^{16}\)
  through \(2^{30}\), split into eight equal slabs, taking
  one full subinterval of relative width 1/32 in each slab.
  Use subintervals 7 and 24 counting from zero for the two
  draws. Also take disjoint 65,536-wide windows near \(2^{31}\),
  \(2^{32}\), \(2^{33}\) and 14,446,490,412 for high-width
  arithmetic and sparse distant destinations. Use a segmented
  prime sieve and two new deterministic offset seeds. Keep
  all first destinations including those beyond the timed
  extent. Stop with a full live continuation. Alternate
  paired processing order AB, BA, AB and reverse that order
  on confirmation. No timing-based exclusions.
* Reproduce the [six-byte event](prime_near_compact_queue.md)
  with a mod-30 prime code, 16-bit within-bucket offset,
  512-byte blocks of 84 events, recycled blocks, one partial
  tail per queue, the full \(2^{18}\) ring and a sampled
  block pool. Force wraparound by starting seven buckets
  before the ring end. Verify every carried offset, queue
  continuation and packed flag, including primes above the
  32-bit boundary. Exercise clipped first and last strikes,
  empty intervals, dropped terminal requeues, partial tiles
  and a partial bucket on a separate untimed input. Require
  both repeated queue hits and skipped direct records.
* Time allocation and preparation, common prime generation,
  per-layout setup, direct marking, queue service and flag
  clearing and scanning. Compare at 1 µs per activation,
  8 ns per direct visit plus 1.5 ns per direct mark, 40 ns
  per queued visit plus 10 µs per slice, and 3 ns per
  stream position. Also report the queue price before the
  slice allowance and a sensitivity charging 5 ns per raw
  surviving position. The sampled survivors are only flag
  outputs. Emitting actual primes, computing label strikes
  and operating the production queue require separate
  evidence. One low-priority local M4 thread, aiming below
  five CPU seconds and 100 MB, no GPU, cloud, production
  candidate labels, training or downstream search.

### Order and density control after the paired trial

All six initial pairs favored 8 MiB even though the measured
components met their price ceilings. To separate ordering
effects, reuse both exact prime lists and offset sequences.
Run matching ascending and descending direct-bin orders, then
the same queue slices and compression on each layout. Finish
the small bins on each tile in the 20 MiB layout. Both orders
retain the original three paired passes and reverse the
initial layout order on the second data set. Require the sign
of the median total difference to repeat in every cell for a
stable ordering result. Do not incorporate these controls in
the original medians.

For exposure sensitivity split the direct work at 1,024,
\(2^{16},2^{20},2^{23},20\cdot2^{20},80\cdot2^{20}\).
Report the observed marks and visits per bin. Compute prime
counts and reciprocal masses with a quotient sieve through
the earlier ceiling 14,446,490,412, including a separate
split at \(2^{30}\). Check the recurrence against the small
prime sieve. Scale each direct bin's observed ratio to
8 ns per visit plus 1.5 ns per mark by its full uniform-phase
exposure. Preserve the observed scan time per position and
the common fixed setup charge in the publication model.
The unified queue has no per-prime timer. Compare separately
the observed per-layout cost, a common pooled ns per visit,
the 40 ns historical price and the common break-even.
Treat these as order and sample-weighting sensitivities.

## Result

**The 8 MiB layout was faster on both matched samples.** In
the first set the 20 MiB layout took 14.33% longer from setup
through the packed scan. On the independent set the increase
was 21.59%. Including common prime generation reduced those
differences to 4.12% and 5.78%, or speed ratios of .9604 and
.9453 for switching to the larger layout. All six paired
comparisons had the same sign. Every measured component met
its historical price ceiling. The queue ran sufficiently far
below its ceiling that the saved queue visits failed to pay
for the additional direct work.

The [138,042.64–138,042.90 year projection](prime_norm_window_directblocks.md)
uses 40 ns per queued mark and a full queue approaching 4 GiB.
In the sampled initial pairs, queue service averaged 4.55–8.94 ns
per event across individual runs. The sign of the timing
difference reverses in the 40 ns sensitivity. The decision
depends on production queue traffic, especially the cache cost
of many more distinct distant destinations. These tests supply
no measured reduction to the .50 discovery calendar.

### Common workload and correctness

In each input both layouts received the same primes, offsets
and 125,829,120 consecutive positions. For primes below 65,536
we selected zero-based ordinal phases 3 and 18 modulo 32 after
excluding primes through 13. The higher windows were disjoint
as specified above. One sample had 1,713,957 primes, including
11,722 above \(2^{30}\), the other 1,710,091 including 11,614
above that split. The two synthetic origin seeds were 921041
and 412017. The input generation and timing are deterministic
apart from hardware service rates.

Each direct record occupies eight bytes and is visited once
per relevant segment or tile. The queued events occupy six
bytes each in 512-byte blocks with a next index and count.
The 32-bit field stores \(8\lfloor p/30\rfloor\) plus the
zero-based unit-class index. The other 16 bits store the
offset relative to the due slice. Each time a due event marks
position \(u\) in that slice, advance by
\(\lfloor(u+p)/65536\rfloor\) slices and retain
\((u+p)\bmod65536\). The advance is positive and below
\(2^{18}\). During draining, the source block remains allocated
until all its items are processed. The free list then reuses
the block, and the ring permits forward wraparound. The
benchmark stores the next hit even when the timed extent
ends before it occurs.

To bound the sampled pool, at most
\(1920+2^{14}\) distinct bucket destinations arise from
\(p\le2^{30}\), counting all possible target slices through
the timed extent plus the largest next jump. Each larger prime
may need a distinct partial tail. Add two transient blocks and
\(\lceil n/84\rceil\) blocks for \(n\) primes. The two upper
bounds are 50,433 and 50,279 blocks against 52,000 available.
The maximum actual allocation was 37,467 blocks, or 19,183,104
bytes. This is a small portion of production queue storage.
The full ring and the sampled pool are separate allocations.

The independent check built a packed union by enumerating
each arithmetic progression from its absolute offset, including
overlapping hits. The little-endian scan packed each eight
byte flags into one output byte. Every output matched. For
each direct record and each live event the first unprocessed
hit equaled \((r-\mathrm{extent})\bmod p\). The queue
population and the sum of squares of the prime codes modulo
\(2^{64}\) also matched. Each event is reinserted once. This
checksum is a supplemental check. The verification runs
outside the timer.

On a separate 40 MiB plus 65,533-position clipped example,
use every 127th prime from the second input. Force twelve
offset cases including the first and last active position,
both sides of the final bound, a late empty progression,
the two segment boundaries and the first bucket boundary.
All twelve occurred on queued primes. Both masks had 448,553
marks counting duplicates. The old and new queues served
10,654 and 9,228 marks, respectively, and suppressed 13,327
and 12,267 initial or terminal destinations outside the band.
Both ended empty.

### Initial paired measurements

Times are process CPU milliseconds. Component medians can
come from different passes. The total measures the whole
pass including initialization, timing calls and loop overhead.
Common sample generation took 50.635 and 49.790 ms. A separate
allocation and seed sieve took .047 ms once for the experiment.

| Input | MiB | Setup | Direct | Queue | Clear and pack | Median total | Total range |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 8 | 4.805 | 5.165 | 6.374 | 4.175 | 20.429 | 19.918–23.828 |
| A | 20 | 4.485 | 9.676 | 4.574 | 4.069 | 23.356 | 20.822–24.196 |
| B | 8 | 4.955 | 4.623 | 4.927 | 3.667 | 18.218 | 17.838–19.281 |
| B | 20 | 5.008 | 8.530 | 4.458 | 4.081 | 22.152 | 21.507–23.216 |

| Input | MiB | Direct visits | Misses | Direct marks | Queue marks | Recycled blocks | Peak blocks |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 8 | 264,750 | 0 | 9,118,456 | 1,072,710 | 13,540 | 37,467 |
| A | 20 | 978,906 | 348,962 | 9,663,548 | 527,618 | 7,456 | 36,031 |
| B | 8 | 264,390 | 0 | 5,623,329 | 1,018,285 | 13,111 | 37,458 |
| B | 20 | 975,834 | 362,242 | 6,139,217 | 502,397 | 7,037 | 35,946 |

At 8 ns per record and 1.5 ns per mark, row-order direct
allowances are 15.796, 22.327, 10.550 and 17.015 ms. The
corresponding 40 ns queue allowances are 42.908, 21.105,
40.731 and 20.096 ms, each with a further 19.2 ms slice
allowance. Clear and scan have 377.487 ms at 3 ns per
position. Setup at 1 µs per activated input allows
1,713.957 and 1,710.091 ms. The fixed discovery-calendar
charge remains 3,600 seconds for a complete production stream
restart. It does not follow from the short-sample timings.

The sampled masks left 115,966,860 and 119,351,980 unset
positions. A hypothetical 5 ns per unset slot adds 579.834
and 596.760 ms equally to each paired time. Including this
and common generation leaves increases of .45% and .59%.
The raw slots include composites because the samples omit
base primes. Actual prime emission, downstream strikes and
GPU work were outside this test.

### Ordering control

With either direct-bin order, serve the due slices after
finishing all direct work on the segment. Within a tile the
three smallest bins also follow the selected order. Rows
show medians over three executions of each plan in ms.
The two sets of prime-generation times were 52.774 and
49.527 ms. All twelve control pairs favored 8 MiB.

| Input and order | MiB | Setup | Direct | Queue | Clear and pack | Whole pass | Queue ns per visit |
|---|---:|---:|---:|---:|---:|---:|---:|
| A ascending | 8 | 4.798 | 4.801 | 5.191 | 3.579 | 18.327 | 4.839 |
| A ascending | 20 | 4.642 | 8.162 | 4.295 | 5.215 | 22.499 | 8.140 |
| A descending | 8 | 4.732 | 4.886 | 5.414 | 3.451 | 18.539 | 5.047 |
| A descending | 20 | 4.540 | 8.541 | 4.074 | 3.506 | 20.711 | 7.721 |
| B ascending | 8 | 4.702 | 4.301 | 4.716 | 3.557 | 17.266 | 4.631 |
| B ascending | 20 | 4.541 | 7.046 | 4.040 | 4.703 | 20.285 | 8.041 |
| B descending | 8 | 4.780 | 4.464 | 4.848 | 3.603 | 17.689 | 4.761 |
| B descending | 20 | 4.593 | 8.765 | 4.313 | 3.632 | 21.605 | 8.585 |

Across all control rows the largest direct-bin median used
.92213 of its earlier combined allocation. Only the direct
bins have separate clocks. All queued primes share a single
physical ring with mixed events. Assigning each one the
overall observed ns per visit is an assumption.

### Density correction

The following exposure calculation uses all primes through
the earlier base ceiling. For each required endpoint \(x\)
initialize a count and sum at each distinct quotient argument
\(a=\lfloor x/k\rfloor\) by \(a-1\) and \(H_a-1\), with
\(H_a\) the harmonic number. In decreasing argument order,
for each prime \(p\le\sqrt x\) and \(a\ge p^2\), subtract the
count at \(\lfloor a/p\rfloor\) less that at \(p-1\), and
likewise their reciprocal difference divided by \(p\).
The removed terms have least prime factor \(p\).
Counts use integer arithmetic. Reciprocal sums are numerical,
using direct small harmonic sums and Euler–Maclaurin through
\(1/(120a^4)\) for the upper arguments. The small prime
checks through 1,024 and 65,536 agreed within \(10^{-10}\).
The two next cumulative prime counts were 82,025 and 564,163.

| Prime bin | Full primes | Full \(\sum 1/p\) | Sample primes A / B | Actual marks A / B |
|---|---:|---:|---:|---:|
| 17–1,023 | 166 | .857997 | 6 / 5 | 5,873,642 / 2,370,787 |
| 1K–64K | 6,370 | .465805 | 199 / 199 | 1,781,362 / 1,845,483 |
| 64K–1M | 75,483 | .222949 | 2,332 / 2,405 | 895,213 / 871,709 |
| 1M–8M | 482,138 | .139724 | 15,113 / 15,017 | 568,239 / 535,350 |
| 8M–20M | 764,067 | .055876 | 23,895 / 23,765 | 225,306 / 213,258 |
| 20M–80M | 3,554,576 | .079020 | 111,458 / 110,812 | 319,786 / 302,630 |
| 80M–\(2^{30}\) | 49,517,222 | .130790 | 1,549,232 / 1,546,274 | 527,282 / 502,098 |
| \(2^{30}\)–base ceiling | 592,138,416 | .117782 | 11,722 / 11,614 | 336 / 299 |

Here K and M in prime bounds denote powers \(2^{10}\)
and \(2^{20}\). In particular the top bin contributes
47.38% of the full 20 MiB queue's harmonic mass but less
than .064% of its observed visits. The calculation assumes
uniform phases and steady activity through the upper square
root. Individual bands have their own activation cutoffs.

Let \(C_j,H_j\) be the full count and reciprocal sum for
bin \(j\), and \(m_j,v_j\) its observed hits and record visits.
Estimate direct ns per position by summing
\[
 \frac{\operatorname{median}(t_j)}{8v_j+1.5m_j}
       \left(\frac{8C_j}{s_j}+1.5H_j\right)
\]
with \(s_j\) the actual segment or tile width. Add the
median scan cost per position. Common fixed setup and output
charges cancel. This assumes the measured ratio inside a
bin transfers when its exposure changes. The two total
queue masses are .38346808 and .24857202. The common-price
break-even is the difference of the direct and scan estimates
divided by the removed .13489606 mass.

| Input and order | Direct ns, 8 / 20 MiB | Break-even ns per visit | Separate rates | Pooled rate | 40 ns |
|---|---:|---:|---:|---:|---:|
| A ascending | .960 / 1.681 | 5.444 | +.902 | −.065 | −4.661 |
| A descending | .989 / 1.912 | 6.850 | +.908 | +.124 | −4.472 |
| B ascending | 1.315 / 2.081 | 5.746 | +.998 | −.002 | −4.621 |
| B descending | 1.348 / 2.438 | 8.086 | +1.399 | +.278 | −4.305 |

The last three columns are 20 MiB minus 8 MiB, in ns per
stream position. Positive entries favor 8 MiB. The pooled
price divides the sum of the two median queue times by the
combined hits. Its four values were 5.928, 5.929, 5.758 and
6.024 ns. Imposing that common rate changes the sign in
two cells. Retaining separate rates but giving the top bin
an identical cost in both plans gives +.513, +.593, +.596
and +.949 ns. Another sensitivity assigns the measured queue
time difference to the 545,092 or 515,888 removed strikes
alone. This gives just 1.644, 2.458, 1.310 and 1.037 ns
saved per removed strike and normalized differences of
+.513, +.592, +.598 and +.951 ns.

At the historical **direct** prices too, the full-density
costs would be 3.06773 and 4.71985 ns per position. Their
common queue crossover would be 12.2473 ns per visit. These
are steady-state sensitivities. The earlier calendar uses
rounded, band-specific upper prices. Neither the observed
small-pool cost nor this reciprocal-mass reweighting determines
the service rate of the much larger production queue.

### Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_directqueue.c -o /tmp/prime_directqueue_orbit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directqueue_orbit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_directqueue_orbit --control
~~~

The [native replay](prime_norm_window_directqueue.c) repeated
the default path after adding the control. The setup-through-
scan medians were 19.218 / 22.073 and 17.383 / 19.913 ms.
All six pairs again favored 8 MiB. These repetitions share
the same inputs, so the independent transfer check is the
second prime-window set. Three executables including the
control run used 1.69 CPU and 1.73 wall seconds, peak RSS
87,638,016 bytes. Three compilations added .57 CPU and
.61 wall seconds, peak RSS 62,799,872 bytes. Combined
cost was 2.26 CPU and 2.34 wall seconds. A next check is
to vary the number of distinct distant queue destinations
while keeping the number of due events fixed and measuring
the crossover directly.
