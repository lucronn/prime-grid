# When does a faster carry shorten the cooperative step?

## Hypothesis before enumeration · December 21, 2026

The [shortened rows](gfn_aligned_octet_ring.md#compiler-results)
save work in the carry. Under the equal-cost virtual instruction
model of the [three-slot ring](gfn_warp_ring.md#work-and-timing-sensitivity),
44 column blocks compete for 40 SMs. The epoch time is the
maximum summed load assigned to any SM. Test whether even
a free carry, including the ordinary exit every 32 or 33
steps, could meet the [new pricing thresholds](gfn_aligned_octet_ring.md#required-native-improvement)
at .62 late-screen cost. Keep the placement fixed between
arms, count initialization separately and allow generous
savings. Test both the original and [two-slot grid](gfn_ring_duplex.md#timing-and-cost-sensitivity).
This is a conditional bottleneck calculation. The model omits
cache effects, synchronization stalls and instruction mix.

Predict that 125 carry epochs are column-limited in every
placement. Test tightness on the three remaining epochs
by direct enumeration of the active role pairs. Check
the internal saving for costs 770 to 658/660 and 770
to zero. Give the standalone exits up to the entire 770
cost in the free-carry case. Require even the largest
saving to fall short of 1.5559% before setting aside
the arithmetic-only route on these fixed placements.

Consider moving work across epochs only if this bound
closes the fixed layout. With 40 column roles and 32
carry roles, test the maximum length of a consecutive run
of carries when an epoch must finish consuming a slot
before the next epoch may reuse it. Predict that 66
scratch slots of 512 rows by 16 columns support at most
four consecutive full-tile carries, and 78 can support
ten. Use 22 column tasks per tile and permit arbitrary
integer splits within this aggregate model. Test a full
128-tile fill and drain before drawing any conclusions
on the alternative.

## Why a free carry falls short

Use weights \(I=1022,F=1039,C=770,M=2382\) and
\(W=8{,}033{,}501{,}696\) from the original model.
On epochs 2 through 126 inclusive the 22 inverse and 22
forward tasks are all active. At least one SM must hold
two column blocks. Its cost is at least \(2I=2044\),
strictly greater than \(F+C=1809>2C\). The maximum load
is independent of the carry price from zero to C.
Epochs zero and 129 have no carry. At each of 1, 127
and 128 there is a single column type with cost \(A>C\).
If two columns share an SM they dominate. Otherwise a
single column costs A after making carry free, and the
original maximum was at most \(A+C\).

The largest possible change in the sum of maximum loads
is therefore \(3C=2310\). It is attained by four IF
pairs, 18 IC, 14 FC and four single F. Independent
review obtained the same result with four IF, 16 IC,
16 FC and two singles of each column type. For a cut
to 658 or 660 the change is at most twice the reduction
per transient epoch. Putting 22 IF pairs beside 16 CC
pairs achieves both limits of 672 and 660. This is also
the [duplex pairing](gfn_ring_duplex.md#timing-and-cost-sensitivity).
Its free-carry limit is only \(2C-I+2(2C-F)=1520\).

Charge a further \(2C/16\) per internal boundary in the
old arm and waive it in the trial, allowing a full carry
on the bootstrap warp of each of two blocks. If the change
in regular maximum loads sums to h and the ordinary exit
cost falls to x, the generous fractional reduction under
this normalization at slice length l is
\[
 \frac{(l-1)40\cdot512(h+2C/16)+(C-x)8257\cdot256}{lW}.
\]
Even for \(h=2310,x=0\) this is **1.227400%** or less at
lengths 32 and 33. For the 658/641 and 660/643 trials it is
below .296%. The smaller bootstrap charge from independent
review (one critical bootstrap warp when there is a column
on the same SM) gives 1.215514% in the free case. Even
assigning all 4,325 original static body instructions to
each bootstrap warp changes the epoch-one ceiling to
\(\max(C+4325/16,2(C+4325/16)-I)=1058.625\) and the
free-case fraction to at most 1.274910%. This retires the
fixed-placement arithmetic explanation under this model.
A cache, occupancy or synchronization effect could change
the rate independently.

## A minimum scratch bound for a run of carries

Allow up to 40 column tasks each epoch, one per SM, and a
32-block carry in the other halves. Each column task spans
one field, 512 rows and 16 columns. Each complete carry
consumes and returns 22 ordered tasks. Allow any integer
split of the columns between inverse and forward. Let U
count inverted tasks awaiting carry and V carried tasks
awaiting forward at the start of an epoch. For i inverses,
f forwards and a carry flag c in \(\{0,1\}\), require
\[
 U\ge22c,\quad V\ge f,\quad i+f\le40,\quad
 U+V+i\le K,\quad (U',V')=(U+i-22c,V+22c-f).
\]
Here K counts slots, each 32 KiB. Current outputs may
reuse the carry's own inputs. The inverse requires free
slots before any other work in its epoch can release them.
This is a bound for that lifetime convention. A separately
held tail or an internal barrier can change the storage
rules.

For r consecutive carries numbered 1 through r, set
\(x_t=U_t-22,y_t=V_t-22\). Both are nonnegative at
positions 2 through r. At positions 2 through \(r-1\)
we get
\[
 x_{t+1}+y_t\le K-66,\qquad
 (x_t-y_t)-(x_{t+1}-y_{t+1})=44-i_t-f_t\ge4 .
\]
For \(r\ge4\), \(x_3\le K-66\) and \(y_{r-1}\le K-66\).
Telescoping from 3 through \(r-1\) gives
\(4(r-4)\le2(K-66)\), so \(K\ge58+2r\).
Any three consecutive carries already need at least
66 slots by the first inequality.

## Construction and independent state enumeration

For \(4\le r\le10\), start at \((U,V)=(2,22)\). A gap
epoch inverts and forwards 20 each. In the first carry
epoch do \(18+2r\) inverses and two forwards. For
\(2\le t\le r-1\), set \(d_t=2r+4-4t\) and take
\[
 i_t=22+\max(0,d_t-4)-\max(0,d_t),\qquad f_t=40-i_t .
\]
In the last epoch exchange the counts of the first.
The interior states have \(x_t=\max(0,d_t)\),
\(y_t=\max(0,-d_t)\), including t = r. The cycle
returns to (2,22) and attains the lower bound. Larger r
would require more than 40 column tasks per epoch on
average over this one-gap cycle.

The [driver](gfn_aligned_octet_placement.py) checks these
states directly. A second calculation starts with every
possible U,V before a run and advances by all possible
inverse counts. For each count it consumes as many
ready forwards as possible. A smaller V with the same
U dominates a larger one, since the next minimum V is
nondecreasing in the previous V. The maximum run lengths
agree at all seven capacities and decrease below each.
An initial extra assertion expected exactly one fewer
at every preceding capacity. At 65 slots the maximum
is two, then it jumps to four at 66.

Split 128 tiles evenly across \(\lceil128/r\rceil\)
runs of lengths r and possibly \(r-1\). Invert the
held tile and two ordinary tasks first. Clip forward
counts to available work in the first gap and first
carry. Reserve virtual slots for the held tile, skipping
its second inversion. Stop after 128 carries and drain
the 22 remaining tasks. Assign task j to slot j modulo
K in original order. The check rejects any same-epoch
reuse before a slot is released and verifies every input,
transition and final release. Each run choice reaches
its K, and every one-slot reduction produced a collision.
The held tile can use its wide addresses throughout.
This only decreases scratch usage relative to the
reservation calculation.

## Before the traffic replay

Assign the first eight forward tasks to the SMs without
carry or use inverse tasks if needed. Assign the rest
to paired SMs. Use the observed 1.395411 µs empty grid
cost and 4,999.562 µs scale from the original comparison.
For sum H of the largest SM loads and E epochs, the
proxy savings in microseconds per internal boundary are
\[
 \Delta=4999.562\,(264245-H)\,40\cdot512/W
              -(E-130)1.395411 .
\]
Use the larger shortened cost of 660, and also report
the old 770 carry. These are proxy weights from different
amounts of address work. Phase changes, warmup,
synchronization inside a block, table fetches, setup and
native resource limits remain open.

| Maximum run | Slots | Epochs | H at 770 | H at 660 | Extra barrier µs | Net µs before traffic |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 66 | 162 | 266300 | 252220 | 44.65 | 108.61 |
| 5 | 68 | 156 | 260168 | 246088 | 36.28 | 195.14 |
| 6 | 70 | 152 | 256080 | 242000 | 30.70 | 252.82 |
| 7 | 72 | 149 | 253014 | 238934 | 26.51 | 296.09 |
| 8 | 74 | 146 | 249948 | 235868 | 22.33 | 339.35 |
| 9 | 76 | 145 | 248926 | 234846 | 20.93 | 353.77 |
| 10 | 78 | 143 | 246882 | 232802 | 18.14 | 382.62 |

Replay the original sector model at 4 MiB, phase and
striped order, all seven choices. Require the original
three-slot and earlier retiming controls to reproduce.
Check lifetimes independently, including the held tile.
At 320 GB/s debit 3.2768 µs per additional MiB. For the
screening decision use the larger of the two .62 earlier
rate cuts, rounded up to 2.382%, with the lesser fraction
of internal launches 31/32. Compare with both orders at
full traffic conversion and also at 25%. A positive
timing sensitivity justifies a closer look. Keep native
rate credit at zero.

## First cache results and follow-up decision

The [sector replay](gfn_aligned_octet_traffic.py) reproduced the
three-slot loads at 360.140625 / 445.390625 MiB and the
former 80-slot retiming at 529.953125 / 572.018188 MiB.
The new schedules passed all actual held-tile lifetime and
issued-volume checks. The 78-slot schedule reduced the
former retiming by 69.6875 / 91.2649 MiB. The required
internal gain at the 4,999.562 µs scale is 122.9312 µs,
using one unchanged ordinary exit in 32 steps.

| Run | MiB phase / striped | Net µs at full conversion | Net µs at quarter conversion |
| ---: | ---: | ---: | ---: |
| 4 | 435.016 / 434.242 | −136.74 / 145.14 | 47.27 / 117.74 |
| 5 | 434.141 / 443.137 | −47.34 / 202.52 | 134.52 / 196.99 |
| 6 | 435.016 / 447.880 | 7.47 / 244.67 | 191.49 / 250.79 |
| 7 | 439.266 / 455.877 | 36.81 / 261.73 | 231.27 / 287.50 |
| 8 | 444.703 / 464.500 | 62.26 / 276.74 | 270.08 / 323.70 |
| 9 | 451.766 / 470.813 | 53.54 / 270.47 | 278.71 / 332.95 |
| 10 | 460.266 / 480.753 | 54.53 / 266.74 | 300.59 / 353.65 |

At full conversion every striped case passed and every
phase case failed. Run eight maximized the lesser margin,
still short by 60.673 µs. At quarter conversion every run
except four passed both orders. The orders and conversion
factors have no assigned probabilities.

Try a second scratch assignment. Reuse the most recently
released destinations first by taking slots from a stack.
Release in increasing task order after the epoch's inverse
allocations. Try both increasing and decreasing order
within a released batch. Require the same counts of
inverse, forward and carry tasks, no same-epoch alias,
and the original cyclic assignment as a control.
Use the same two 4 MiB orders and 122.9312 µs threshold.
Require both full-conversion margins to be positive
before advancing any choice to smaller capacities.

## Stack assignment

The increasing-release stack passed both 4 MiB margins
at runs seven through ten, and the decreasing-release stack
passed at eight through ten. Each of the seven survivors
now gets the same fixed test at 3.5 and 3 MiB. Use the
matched three-slot baseline at each capacity. Record all
negative margins. Keep both orders, with full conversion
as the primary stress. Use the same 25% sensitivity.
Require a positive lesser margin at all three capacities
before preferring an unmodified stack. Replay the strongest
4 MiB result independently.

## Capacity stress and next prediction

For full conversion the minimum margin in µs over the
two orders at each size was as follows. A positive margin
is an improvement beyond the required 122.9312 µs.
Each replay grants the original three-slot baseline
the same capacity, so its phase traffic rises sharply
at 3 MiB. This accounts for the apparent improvement
from 3.5 to 3 MiB.

| Release order | Run | 4 MiB | 3.5 MiB | 3 MiB |
| --- | ---: | ---: | ---: | ---: |
| Increasing | 7 | 1.330 | −10.581 | 69.324 |
| Increasing | 8 | 23.909 | −16.163 | 92.722 |
| Increasing | 9 | 24.609 | −32.271 | 95.470 |
| Increasing | 10 | 26.418 | −61.933 | 101.159 |
| Decreasing | 8 | 2.405 | −37.959 | 91.428 |
| Decreasing | 9 | 2.900 | −51.413 | 94.123 |
| Decreasing | 10 | 4.505 | −75.753 | 99.565 |

None passes the three-capacity gate. Every listed version
passes at quarter conversion. In the ten-run increasing
case at 4 MiB, an independent compressed LRU implementation
found 4,104,704 fills and 4,261,888 drains in phase order
and 3,877,588 fills and 5,652,472 drains striped. These
match 431.328125 and 466.834351 MiB including the middle
pass. It also recovered 143 epochs, 78 slots and H = 232802.

The first patterns used only two extra tasks on the last
inverse and the first forward around each gap. For runs
seven and eight test whether transferring more tasks away
from the gap improves the worst margin. Set the extra
count a to 4, 6 and 8 where feasible, keeping a fixed
within a schedule. Start from \((a,22)\). The gap does
\(22-a\) each way. The first carry does \(18+2r\)
inverse and a forward tasks. The last does a inverse
and \(18+2r\) forward. This preserves every interior
state and requires \(2\le a\le22-2r\). Keep the increasing
release order and test the 3.5 MiB phase first. Advance
only positive margins to all six cases. Check the original
a = 2 control. Use one independent compact replay to
test the traffic itself.

## Symmetric gap results

At 3.5 MiB, increasing a pushed the schedule in the wrong
direction. On run seven, a = 2, 4, 6, 8 gave respective
margins −10.581, −25.327, −40.072 and −54.818 µs. For
run eight the three allowed even counts yielded −16.163,
−27.995 and −39.935 µs. H stayed fixed. A [separate
row-compressed calculation](gfn_aligned_octet_lru.py)
reproduced all seven margins, as well as the 24 original
stack results for runs seven through ten.

A distinct possibility is to keep the gap full while
skewing its two ends. Fix \(a+b=4\) where a is the last
inverse and b the first forward, so the gap performs
\(22-a\) inverses and \(22-b\) forwards. Test every a
from zero through four on runs seven and eight. Retain
the increasing release order. Require the a = 2 control
and use the same 3.5 MiB phase gate before the full panel.

## Skew and decision

All five seven-run splits gave exactly 416.213135 MiB
and −10.580917 µs at the 3.5 MiB phase gate. For run
eight the results in increasing order of a were −15.707,
−15.920, −16.163, −16.439 and −16.763 µs. Neither
adjustment to the gap warrants a larger run. The
[independent LRU derivation](gfn_aligned_octet_lru.md)
provides the exact compressed replay for the symmetric
controls.

The closest fully charged miss is equivalent to
\(10.580917/3.2768=3.22904\) MiB per internal boundary.
The test does not account for using 40 blocks of 1,024
threads, named barriers in half blocks, plan lookup,
new root traffic, set conflicts or the bootstrap at
epoch two. A change that covers only this small margin
would still need to pay these costs. The next low-cost
question is whether changing the order in which tasks
are assigned to physical slots can preserve whole cache
lines across adjacent epochs. Test a specific reuse
distance inequality before spending on device work.
For the prime search keep the [matched prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
and the [fourth-moment quotas](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
separate. No new prime label, native timing or discovery
credit.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_placement.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_traffic.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_lru.py
~~~

The first two scripts, including pilots, the capacity
diagnostic and the separate skew verification, used
21.29 M4 CPU / 23.15 wall seconds, peak RSS 111,427,584
bytes. The last direct sector pass through the symmetric
tests used 7.16 CPU / 7.55 wall, and the skew-only pass
2.70 / 3.14. The independent compressed tests took
2.91 CPU / 3.02 wall seconds with 29,573,120 bytes peak.
No GPU or cloud use.
