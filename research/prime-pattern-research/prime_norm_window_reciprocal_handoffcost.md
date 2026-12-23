# Passing the rolling fold state between strips

At width 64, the [two-dispatch schedule](prime_norm_window_reciprocal_handoff.metal)
saves **57,690,048 full modular products** and **12,340,224 logical
bytes** per square against the 64-column inverse that recomputes
its predecessors. It runs each inverse column once and transfers
28,813,824 bytes of saved state. Counting each source reference
to a transform root increases the traffic saving to 135,033,600
bytes. Device timing must resolve the cost of the extra dispatch,
the smaller number of simultaneous groups, and the saved records.

## Two dispatches

Use the [aligned unit scale](prime_norm_window_reciprocal_aligned.md)
\(B=2^{40}, W=4096, R=1014, m=RW, n=2m\). One group owns a strip
of \(s\) columns. Lane \(a<R\) consumes four signed coefficients
at \(j m+aW+b\), one from each block \(0\le j<4\). Every inverse
checks its own padded positions, including the zero at \(4m-1\).
Widths 32, 64, 128 and 256 divide the 256-site jitter group.

1. The first dispatch processes odd strips independently, with
   zero input histories. Save the first 13 shortened quadruples.
   Begin evaluating the two short convolutions at local index 10
   and applying the actual thresholds there. Write both digits
   from index 13 to the end. Save the final rolling state.
2. The second dispatch processes even strips. Start from the tail
   of the preceding odd strip. For strip zero that tail is the last
   strip at lane \((a-1)\bmod R\). At lane zero apply the normal
   [outgoing correction](prime_norm_window_reciprocal_unitroll.metal)
   before the first inverse, retaining the lower carry as the upper
   seed. Emit the entire even strip. Finally replay the saved head
   of the following odd strip at lane \(a\) and emit its 13 missing
   digit pairs.

The preceding and following record indices differ. In particular,
the row change at strip zero applies only to the tail. Each first
dispatch record has one writer, one tail reader and one head reader.
Only lane zero of group zero computes and consumes the corrections.
The last upper threshold is \(B/2\) in the first dispatch while the
last lower threshold is the actual sampled one. Their outgoing
shifts enter the seam via the saved state. The second dispatch
never encounters the last upper site. Every ordinary digit is
written once.

## Why 13 positions suffice

For a signed raw coefficient write \(w_i=l_i+B d_i+B^2 h_i\)
with the low and middle parts unsigned. The shortened value is
\(l_i+d_{i-1}+h_{i-2}\). A cold start misses exactly
\(p=d_{-1}+h_{-2}\) at zero and \(h_{-1}\) at one. Feeding two
raw zeros through the true incoming shortener gives these two
corrections, in order. Apply them to the saved short values for
each of the four blocks. Subsequent values are already exact. The
shortener state after this repair can be discarded because this
group finishes at the end of the saved head.

With nine taps, the first pair independent of the incoming history
is at \(2+8=10\). The balanced diagonal there can still depend on
two earlier pairs. At index 12 the diagonal and its jitter quotient
are exact. The digit also consumes the preceding quotient, so the
first history-independent digit is at index 13. The saved tail is
exact at every tested width. The genuine seam corrections end
within the first 20 pairs of the first even strip.

The [integer replay](prime_norm_window_reciprocal_handoffcost.py)
includes a directed test of the last dependency. Put \(H=B/2\),
\(u=B^9-1,\ f=1\), let \(i=64\) start a cold strip and choose
the following nonzero raw coefficients, with threshold \(\theta\)
in integer units.
\[
 C_0[i-1]=B^2,\quad C_0[i+1]=H+1,\quad
 C_1[i+11]=B-\theta_{i+11}.
\]
The first block at \(i+1\) shortens to \(H+2\) with the true
predecessor and \(H+1\) with a cold start. The high balanced
part of the lower coefficient at \(i+9\) changes from \(-1\)
to zero. The chosen low value at \(i+11\) puts the quotient
exactly on a threshold. A 12-position repair leaves a one-unit
error at \(i+12\). This example uses the centered raw coefficient
domain, which includes arrays beyond actual squares.

## Accounting

Follow [the matched count conventions](prime_norm_window_reciprocal_unitcost.md).
Let \(G=W/s,\ V=RG,\ C=V/2,\ P=W^2\). Each cold lane saves
four 64-bit shortening states, two 64-bit carry states, 16 low
words and five words containing the 16 ten-bit extensions. This
uses 33 explicit words. Each head position uses four low words
and two words each packing two ten-bit extensions. The record
therefore contains \(33+13\cdot6=111\) words. A word-major
layout with pitch 1,024 reserves \(4\cdot111\cdot1024G/2\)
bytes. Reading and writing the active lanes costs \(888C\) bytes.
At width 64 the allocation is 14,548,992 bytes.

The [32-byte sector model](prime_norm_window_reciprocal_swizzle.md)
charges 127 sectors per word plane in the ordinary order. For
the wrapped tail the first 31 warps each use five sectors and
the last uses four, giving 159. The 33 rotated reads add
\(33(159-127)\) sectors across the square. Including partial last
warps, record traffic at width 64 is 28,904,448 sector bytes.

Each cold strip reads its jitter and its level words starting
at offset 8. Its first use is index 10. The even strip reads
its jitter and all its levels. Repair reads both level words
at offsets zero and eight of the odd strip. For \(s\le128\)
both strips lie in the same 256-site tile and reuse the same
displacement. At 256 reload the odd displacement. No predecessor
metadata is required. Counting pairs of 32-bit words, the table
cost is
\[
 A=V(1+s/8)-C+C(2+[s=256]).
\]
This is 4,932,096 bytes at width 64. The top-level logical count is
\[
 48P+16n+1920+888C+8A.
\]
The seam traffic is the existing 60 transfers of one four-long
vector. The shared entry and height calculation are unchanged.
Every path here uses 623,984,640 source root references,
1,101,201,408 transform products and 2,516,582,400 transform
adds or subtracts. All four blocks are lifted once, including
the zero padding slot at the end of the fourth block. The
16,613,376 lifts bring the product count to **1,184,268,288**
and the add/subtract count to **2,549,809,152**.

Each cold lane saves ten pair evaluations, then requires 13 in
the repair. Ten additional pairs complete the unique seam.
Short tap products total \(18(m+3C+10)+108\). The two zero
shortenings per repaired block, packing operations, state copies
and the shifts at indices 10–12 are additional work.

| Width | Groups per dispatch | Short products | Logical bytes | Bytes including roots | First / second barriers per group |
|---:|---:|---:|---:|---:|---:|
| 32 | 64 | 78,264,864 | 1,001,553,792 | 3,497,492,352 | 787 / 826 |
| 64 | 32 | 76,512,672 | 971,961,216 | 3,467,899,776 | 1,587 / 1,626 |
| 128 | 16 | 75,636,576 | 957,164,928 | 3,453,103,488 | 3,187 / 3,226 |
| 256 | 8 | 75,198,528 | 949,831,680 | 3,445,770,240 | 6,387 / 6,426 |

With direct first-octet loads the first phase uses \(24s+(s-13)\)
barriers per group. The second uses \(25s+26\), including an exchange and a reuse
barrier on every repaired output. Its group zero adds one barrier
after the seam before the first inverse reuses scratch. At 64 this
gives 102,817 threadgroup barriers across both launches, compared
with 122,368 across the 64 groups of the predecessor-recomputing
kernel. The aggregate counts do not measure stall time.

The next table compares the width-64 handoff to each existing
aligned control. A positive percentage denotes a reduction.

| Control | Logical bytes | Including roots | Products through Garner | Short products |
|---|---:|---:|---:|---:|
| Staged | 28.125% | 9.883% | 0.246% | −1.158% |
| Rolling 32 | 5.289% | 7.954% | 8.878% | 6.429% |
| Rolling 64 | 1.254% | 3.748% | 4.645% | 2.239% |
| Rolling 128 | −0.895% | 1.497% | 2.378% | 0% |
| Rolling 256 | −2.005% | 0.332% | 1.203% | −1.158% |

## Other splits

One dispatch can compute every strip cold, saving every head and
tail. A separate repair dispatch can then run all boundaries
concurrently. The origin needs a longer head because its seam
changes coefficients through index 19 under the general bound.
Allow 23 positions there. Suppress those extra ten output pairs
only at the origin, including the upper store issued by lane 1014.
Repair them using ten additional head packets, one additional
metadata pair at offset 16 and direct scalar stores at that lane.
At \(s=64\) this uses 64 groups per dispatch, 78,265,044 short
products, 1,001,554,280 logical bytes and 3,497,492,840 bytes with
roots. Compared with odd/even dispatches it buys twice the group
count for 29,593,064 extra logical bytes and 1,752,372 short products.

A tighter origin bound follows from the checked zero at \(4m-1\).
The last shortened outer block satisfies \(V_{m+1}=0\) and
\(|V_m|\le32768\). Hence \(G_{m+9}=0\) and
\(|G_{m+8}|\le6(B-1)32768\), giving zero balanced high there.
Both outgoing coefficients \(k_{10},k_{11}\) vanish. The upper
correction ends by index 17, and its last possible digit effect
is at 20. A 21-position origin repair suffices. The replay checks
the failure of 13 at the origin using \(C_3[m-2]=B,\ u=B^8+5\),
\(f=1\). The outgoing coefficient \(k_7=-1\) gives a nonzero
upper correction at index 15.

Putting both the cold sweep and its repairs inside a **single**
ordinary dispatch requires a mechanism to publish a complete
record and assign each repair to exactly one reader. A group
barrier covers only its own group. Waiting for another resident
group can prevent progress if that producer is unscheduled.
Even granting ideal cross-group coordination, saving every head
and tail has the preceding all-cold traffic model before any
synchronization cost. A single group can instead own both strips
serially and recompute the 13 predecessors at the left. That is
the existing rolling width-128 control for two 64-column strips.

For longer runs, process the final strip of each span of \(k\ge2\)
strips cold. One group in the second dispatch consumes \(k-1\)
consecutive strips and repairs the final head. Replace \(C\)
by \(V/k\) above, reloading the jitter per full strip and reusing
it for repair whenever both strips share a tile. The second
phase takes \(25s(k-1)+26\) barriers per group, plus one at group
zero. At width 64 a four-strip span leaves 16 groups per dispatch,
957,424,512 logical bytes and 4,826 second-phase barriers per
group. An eight-strip span leaves eight groups, 950,156,160 bytes
and 11,226 second-phase barriers. The two-strip width-128 option
has the same 16 groups as the four-strip width-64 case, the same
arithmetic, 259,584 fewer logical bytes and a more even split.

## Crossover with the wider quartic queues

The [ten-release TF57 queue](prime_norm_window_wheel_quarticdense.md)
charges 763,508,381,758,259 primary squares. Replaying those releases
at their published rates gives 133,710.14033 modeled years. Round
down to 48,837,628 whole days and ask what a full aligned square
may cost at the same 50% goal. The [aligned calendar](prime_norm_window_reciprocal_aligned.md)
charges 2,219 possible releases, two seconds per handoff, the reserve,
the deterministic independent proof and the recoding risk. Its
prime probability and the TF57 queue's conditional rates are separate
assumptions about different populations.

The [mixed queue](prime_norm_window_wheel_quarticramp.md) instead
starts with two shallow releases and prices 753,925,801,140,452
squares. At .8 ns per scanned exponent the frozen 19 releases
give 130,134.29667 modeled years, or 47,531,551 whole days.
The replay reconstructs both calendars from their frozen quotas.
The mixed queue needs separate survival assumptions at each depth.

| Queue | Aligned yield | Maximum ms per square | Attempts | Score | Score at +0.1 ns | Logical GB/s | Billion full products/s |
|---|---:|---:|---:|---:|---:|---:|---:|
| TF57 | 100% | 6.4145708 | 1,979,750 | .500000001647 | .499999999975 | 151.524 | 184.622 |
| TF57 | 95% | 6.0938450 | 2,083,947 | .500000095183 | .499999985614 | 159.499 | 194.338 |
| TF52/56/58 | 100% | 6.2390388 | 1,981,015 | .500000103069 | .499999987670 | 155.787 | 189.816 |
| TF52/56/58 | 95% | 5.9270908 | 2,085,277 | .500000000265 | .499999998385 | 163.986 | 199.806 |

The last two rates divide the width-64 handoff counts by the time
limit. A complete square must cover both rates simultaneously as
well as the other operations and the host round trip. Timings on
the M4 can test relative performance there. The one-T4 projection
requires evidence from that device. The new queue model and this
optimization apply to different arithmetic and their savings cannot
be combined.

## Replay

The independent integer simulation writes every saved head and
tail to 32-bit words, consumes the two phases in opposite group
orders and checks every emitted digit against the dense
[unit-scale oracle](prime_norm_window_reciprocal_aligned.py).
It covered 29 width/span cases, 204 handoffs, 2,772 head packets
and 40,960 digits, including direct squares, centered-range stress
arrays and both directed failure controls. With the calendar check
the M4 replay used 1.08 CPU seconds, 1.14 wall seconds and
47,529,984 bytes peak RSS.
These checks cover the arithmetic. The 32 KiB scratch budget,
live registers, extra dispatch dependency and competition for
cache space require a matched device measurement.

The [kernel replay](prime_norm_window_reciprocal_handoff.py)
serializes all 1,024 lanes at their barriers and uses both
production kernel bodies with 512 columns. Supply exact scaled
inverse residues in place of the [separately checked transforms](prime_norm_window_reciprocal_swizzle.md).
One synthetic full-range row and four real squares produced
5,191,680 digits identical to the redundant-column schedule.
Each of the 2,251,080 active record words was written once and
read once. Each of 7,680 inverse columns across the five tests
and three fields was consumed once. The four real squares also
passed exact GMP verification. The two [sparse inputs](prime_norm_window_reciprocal_handoffcheck.md#counterexample-at-position-12)
gave distinct digits −1 and 0 at index 76 as predicted. With
undefined-behavior checks and compilation this took 2.75 CPU
seconds, 3.23 wall seconds and 165,380,096 bytes peak RSS.

The [paired benchmark](prime_norm_window_reciprocal_unitbench.hpp)
compares the previous rolling plan with the two serial dispatches.
Both read the same packed threshold table. The host validates
both terminal signs and two-square endpoints against GMP. Time
eight alternating pairs, including command completion on each
step. Require a reduction in both wall and GPU time overall and
in both halves, then replicate with reversed order and seed.
The two Metal pipelines each compiled with 32,768 bytes of shared
memory. The guarded GPU check is the next device test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_handoffcost.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_handoff.py
rtk proxy nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_chain.py --handoff --check
~~~
