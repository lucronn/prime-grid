# Can a more selective bitmap speed up shared screening?

## Protocol before collecting tags or measuring the filter · December 24, 2026

The [fourth-power grid](gfn_family_four_even_census.md) has
4,093,353 distinct survivors through the public 40-bit cutoff.
A [previous device comparison](gfn_family_four_trio.md) favored
the 159-start implementation over algebraically sharing more
of its starting powers. For each possible divisor the join
combines two lists of 2,675 keys. Most probes miss. A single
bitmap bit can admit a whole collision list, making the slowest
lane in a warp walk it. Change only this early rejection rule.

* Keep the 1,024 buckets, one 32-bit word per bucket, one
  atomic OR at insertion, full links and exact confirmations.
  Divide the word into regions of 8, 8 and 16 bits. Mark one
  position per region using tag bits 19–21, 16–18 and 12–15.
  Check all three at lookup. Bypass this filter when the last
  12-unit interval crosses a 4,096-value cell boundary.
  Prove inclusion even at unsigned wrap, bucket changes and
  two-bit rounding. Include broken controls.
* Compare to the current rule and to 16+16 and 8+8+8+8 splits
  under independent uniform tags. Compute the expected number
  of linked-list reads and the maximum across a group of 32
  probes under an explicit independent-query model. Measure
  actual counts and grouped maxima on synthetic multiplier
  20 using the first passing position of each of 64 windows
  from the existing host panels 8 through 11. Require at least
  25% fewer summed warp maxima in each half for the chosen
  three-bit design. The other splits serve as sensitivity checks.
  Do not tune on the timings or the later panel.
* Require exact reproduction of the archived 27,080,216-byte
  replay, all 4,858 physical positions above 32 through 40
  bits and the synthetic windows. Keep all reserved outcomes
  sealed. Check against independent multiplication, every
  small control in the paired worker, damaged chains, capacity
  and cyclic boundary cases. Require sm_75 frontend checks,
  32,388 shared bytes, ten barriers and no explicit local
  allocation at each supported width. Use one low-priority M4
  thread for numerical work.
* If the offline requirements pass, use one zero-balance,
  automatically released T4 on archived panel 8, with the
  [same three-arm procedure](gfn_family_four_trio.cuh).
  The last slot now runs the three-bit filter with the same
  159 starting powers as the middle slot. Preserve the exact
  gates, controls, visit orders, setup, timing and probe
  equality checks. Require agreement with the archived
  per-window counts and hashes, including all false probes.
  Require at least two resident blocks and no local bytes
  on both joins.
* For a positive pilot require at least 1% lower pooled
  elapsed time over 32 visits, both halves and both orders
  faster, and at least 24 paired wins. Only then use panel 9
  for one independent replication under identical criteria.
  Report sensor readings and flag any scored temperature
  below 74 °C. Reprice both arms under the same mixed-step
  prices at all 49 depths and nominal and .99 terminal
  yields. Keep setup, retries, independent verification and
  proof. An improvement on these short synthetic comparisons
  requires sustained service and a justified yield before it
  could change the project estimate.

## Why every check survives

Let $v$ be a stored 32-bit tag and $s=4\lfloor v/4\rfloor$
its stored approximation. The [unchanged lookup](gfn_family_four_wave.cuh)
requires $(r-s)\bmod 2^{32}\le12$ for query $r$. Its two
candidate buckets are those containing $r$ and $r-12$,
with subtraction modulo $2^{32}$. Every possible $s$ is in
one of those buckets. Rounding to a multiple of four preserves
the bucket and every bit above bit 1.

When $r\bmod4096\ge12$, the whole interval lies in the
4,096-value cell of $r$. Every admissible $s$, and hence its
original $v$, has that same prefix. This covers $v>r$ when
rounding brings $s$ into the interval. All three bits required
by $r$ must have been set at insertion. The OR of later
insertions preserves them. For $r\bmod4096<12$ the required
mask is zero. Both applicable bucket lists pass, including at
wrap. The exact distance check and final multiplication still
run in their original order.

The [model and generated change](gfn_family_four_filter_model.py)
exercise every 10-bit prefix inside a bucket at seven rounded
offsets, all 13 distances and four raw low-bit choices. The
unguarded rule would skip $v=4092,r=4096$ and $v=2^{32}-4,r=0$.
Three different rows can also supply one bit each for a false
positive. The complete stored-tag check rejects this example.
The proof is about lookup coverage. It makes no assumption
about whether the keys look random.

## Predicted and observed lookup work

Under independent uniform 32-bit tags, the size $D$ of a queried
bucket is binomial with 2,675 trials and probability $1/1024$.
Given $D=d$, the probability of setting all required bits of
an interior query is $\prod_m (1-(1-1/m)^d)$, one factor per
region of width $m$. A split design bypasses its first test with
probability $12\prod_m m/2^{22}$ and visits the second bucket
with probability $12/2^{22}$. The original design uses the
union of two bits with probability $31\cdot12/2^{22}$ in the
first bucket and a single bit on crossing to a second bucket.
For each pass sum $1-(1-\Pr(L\ge j))^{32}$ over positive
$j$, where $L$ counts list entries read by a lane. Add the two
pass expectations. The independent-lane approximation ignores
shared tables and warp divergence outside the list loop.

| Regions | Model reads per query | Model sum of maxima per full warp | Observed admitted lists | Observed reads | Observed sum of maxima |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 | .279972 | 4.291893 | 13,537 | 48,166 | 23,027 |
| 16 + 16 | .127169 | 2.890230 | 5,370 | 22,063 | 15,549 |
| 8 + 8 + 16 | .108956 | 2.626616 | 4,291 | 18,590 | 14,016 |
| 8 + 8 + 8 + 8 | .115503 | 2.734124 | 5,063 | 20,024 | 14,654 |

These counts come from 171,200 queries extracted from the original
159-start implementation with synthetic multiplier 20. They include
the final partial group of 19 lanes in each of 64 samples. No
second list was admitted on these samples. Sorted range searches
on a doubled circle recovered every one of the three exact probes.
The three-bit design reduced reads by **61.40%**. The summed
maxima fell **38.82%** and **39.45%** in the two halves, **39.13%**
together. The fourth bit costs extra bypasses at the narrower
1,024-value cell boundaries. The raw tag and check-count SHA-256
was `46473074a76fba63a8e533a8de14bb9ab4562b4dd481ad25532ab0ed532033c8`.

The UBSan replay reproduced all 27,080,216 reference bytes,
including 1,505,438 hits from 1,505,545 checks at 4,858 released
positions and 8,716 hits in 41 synthetic windows. The full digest
is recorded in the [reference](gfn_family_four_wave.py). All
three launch widths passed the sm_75 static checks with 32,388
shared bytes, ten barriers and zero local bytes. The [paired
driver](gfn_family_four_filter.py) passed 42 serialized controls
and rejected 74 damaged receipts on simulated schedules.

## Paired T4 results

The [first run](gfn_family_four_filter.txt) and the
[replication](gfn_family_four_filter_repeat.txt) used separate
free T4 allocations and disjoint sets of 16 scored windows.
Each window covered 4,194,304 positions. The two visits per
window reverse the launch order. The 64 paired visits thus
cover **32 distinct windows**. Both panels had contributed
the first passing position of each window to the offline study.
The second allocation replicated timings on different windows
with the same controls. Only the first trial has a historical
timing log on the same starts. All 141 of its result
rows matched after removing the time field, including controls
and warmup. On the replication the scorer used independent
controls and a direct gate reference on the first full window,
then required agreement of every paired count and digest.

The receipt uses the old wrapper names. Arm 0 is the existing
fingerprint reference for price calibration. Arms 1 and 2 both
load the same 52,636-byte plan and use 159 starting powers.
Arm 1 is the original one-bit join. Arm 2, labeled `grouped`,
now runs the three-bit join. The [price replay](gfn_family_four_filter_price.py)
binds the worker times to these two logs by SHA-256. Each
fourth-power join used 320 threads, 74 registers per thread,
32,388 shared bytes, zero local bytes and two resident blocks.

| Measurement | Panel 8 | Panel 9 |
| --- | ---: | ---: |
| Passing positions per sweep per fourth-power arm | 2,440,735 | 2,442,951 |
| Exact checks per sweep per fourth-power arm | 52,747 | 52,875 |
| One-bit timed seconds | 2.506500352 | 2.470757487 |
| Three-bit timed seconds | 2.327646220 | 2.298977845 |
| Three-bit wins | 32 / 32 | 32 / 32 |
| Time saved | 7.136% | 6.953% |
| Speedup | 1.07684× | 1.07472× |
| Time saved in first and second halves | 7.467%, 6.808% | 6.544%, 7.362% |
| Time saved with one-bit first and three-bit first | 6.467%, 7.800% | 6.414%, 7.487% |
| Range across the 16 window pairs, combining both visits | 5.892–8.501% | 5.746–8.201% |
| GPU clock range, MHz | 1,320–1,440 | 1,155–1,470 |
| Temperature range, °C | 60–66 | 43–50 |

Together the timed windows fell from 4.977257839 to 4.626624065
seconds, **7.045% less time** or 1.07579× throughput. The
timer covers the gate, join, returned counts and any hit
verification. Compilation, setup, warmup, controls, copying
and sorting the full pass list, hashing and sample audits fall
outside those timed windows. Dropping any one
window gives savings of 7.035–7.223% on the first panel and
6.871–7.035% on the second. These are sensitivity ranges. Both
allocations ran below the 74 °C threshold throughout scoring.
The replication supports a short synthetic screening improvement.
It leaves the sustained speed, the workload at multiplier 4
above 40 bits and the terminal prime yield open.

## Effect on a search at equal modeled delivery

The [pricing program](gfn_family_four_filter_price.py) rebuilds
the two timetables from integer nanoseconds. It scales the
reference rate in each of the [14 physical bands](gfn_family_four_joint.md)
by each arm's ratio of summed times to arm 0. The uniform
sensitivity applies the largest of the pooled ratio, worst
width ratio, normalized peak and setup ratio to all bands and
setup. The program compares 49 cutoffs from 82 to 85 bits.
It charges each started setup batch, the [warmed arithmetic
fees](gfn_family_join_warm.md), retries, proof and independent
verification. The [supply and yield assumptions](gfn_family_join_height.md)
include a field GRH estimate and a model of the prime rate by
candidate size. The two adjacent integer job scores at each
cutoff bracket .500089126765061 modeled delivery.

| Panel | Relative yield | Prices | New cutoff | Fewer full tests | One-bit T4-years | Three-bit T4-years | Time saved |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | By band | 84.4375 | 2,299 | 92,178.423 | 92,073.244 | .11410% |
| 9 | 1 | By band | 84.4375 | 2,299 | 92,181.991 | 92,076.745 | .11417% |
| 8 | .99 | By band | 84.4375 | 2,324 | 93,093.439 | 92,986.795 | .11456% |
| 9 | .99 | By band | 84.4375 | 2,324 | 93,097.007 | 92,990.296 | .11462% |
| 8 | 1 | Uniform | 84.375 | 1,150 | 92,202.104 | 92,086.343 | .12555% |
| 9 | 1 | Uniform | 84.375 | 1,150 | 92,201.932 | 92,110.035 | .09967% |
| 8 | .99 | Uniform | 84.4375 | 2,324 | 93,117.120 | 93,000.254 | .12550% |
| 9 | .99 | Uniform | 84.375 | 1,163 | 93,116.949 | 93,024.290 | .09951% |

At the original 84.3125-bit optimum every exact result is
preserved, so the filter by itself removes **zero full tests**.
At nominal yield the timed late screen costs 1.610–1.619% of
the by-band total. The matched estimate saves 100.07 or 100.64
T4-years there. Spending some of that saving on a deeper screen
reduces the full tests from 1,549,682 to 1,547,383 and saves
another 5.11 or 4.61 T4-years net. The corresponding end-to-end
speedups are 1.001142× and 1.001143×. A 1% change in assumed
prime yield costs over 900 T4-years in this model.

These are conditional fourth-power scenarios over a released
40-bit supply of 4,093,353 distinct products. The [separate
working estimate](gfn_family_join_height.md) of 93,490.705158
conditional T4-years applies to a different family. Subtracting
the table's savings from that estimate would mix workloads.
The next comparison should time the same two lookup rules on
a sustained, preheated workload with the original ordering
controls and observed clocks. The largest cost still comes
from full primality tests.

## Reproduction and resource use

Use the [environment](gfn_direct_sass.md#reproduction),
google-colab-cli 0.8.1 for imports, LLVM 22 for the CUDA checks,
and [census inputs](gfn_family_four_even_census.md#replay).
Limit numerical libraries to one thread. These commands run
offline, including the independent pricing replay.

~~~sh
nice -n 19 python -B gfn_family_four_filter.py
nice -n 19 python -B gfn_family_four_filter.py --replication
nice -n 19 python -B gfn_family_four_filter_price.py live.bin ranks.bin check-ranks.bin
~~~

The first two commands rebuild these source manifests in order.

~~~text
115c7ef7d0e5da5b3dcb60c97cf27f978596f0839dd38d4c17c4df929678bf8c
4bab86c3af37a1480014eac5bd7025712d0e6114463cc1bfb7c7129ba304c8fd
~~~

On one low-priority M4 thread, the standalone model and
replay took 7.16 CPU / 8.01 wall seconds. Complete primary
preflight took 20.97 CPU / 22.52 wall seconds, peak resident
185,778,176 bytes. Pricing took 24.26 CPU / 24.77 wall seconds,
peak 223,346,688 bytes. Additional reruns are separate.
The supervised T4 builds took 9.132 and 10.219 seconds, with
8.480 and 8.421 seconds of trial time. Both assignments
reconciled idle after 27.097 and 28.638 seconds with zero
metered compute units.

EFF lists $150,000 for the first discovery of a prime with
at least 100 million decimal digits. Valid claims require
a reproducible proof and prior publication in an approved
refereed journal. Earliest verifiable discovery determines
priority among valid claims. [Award](https://www.eff.org/awards/coop)
· [Rules](https://www.eff.org/awards/coop/rules)
