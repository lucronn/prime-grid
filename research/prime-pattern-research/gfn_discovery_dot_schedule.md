# Could a different order remove the wait penalty?

## Result under the compiled prices · December 21, 2026

For the [linear variant](gfn_discovery_dot.md#native-tradeoffs),
the sum of the per-round peak wait counts is at least
**8,487.625 / 8,540.625** at the low and high endpoint for
**any** number of rounds in the specified geometry. The
paired 142-round plan already pays only 8,397.6875. The
best possible encoded distance also loses at all four
cases with at most 108 live half-field images. At the high
endpoint times three, relaxing that live cap admits an
exception. The mixed result on hardware remains open.

Use the [registered comparison](gfn_discovery_dot.md#scheduling-question-before-the-bounded-state-calculation)
and [existing 141-round protocol](gfn_discovery_shift_slice.md#matched-cache-sensitivity).
Hold each measured role profile fixed when moving it to
another epoch. Add twice the common entry to the sum of
the per-epoch maximum over 40 lower-plus-upper role pairs.
At n epochs adjust each half's 142-epoch entry by
\((n-142)\ell\), with \(\ell=59\) for encoded spacing and
1 for waits. This is a conditional arithmetic model. A changed
kernel must be rebuilt to check its actual resource usage.
The table gives the [verified inputs](gfn_discovery_dot_native.py).
The entry column is for 142 epochs.

| Price | Inverse | Forward | Lower idle | Carry | Bootstrap | Upper idle | Entry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Low spacing | 1628 | 1618 | 63 | 916 | 997.0625 | 42 | 8376 |
| High spacing ×1 | 1600 | 1621 | 63 | 912 | 992.9375 | 42 | 8376 |
| High spacing ×3 | 1600 | 1621 | 63 | 910 | 990.9375 | 42 | 8376 |
| Low waits | 40 | 42 | 2 | 19 | 20.625 | 2 | 142 |
| High waits | 40 | 43 | 2 | 19 | 20.625 | 2 | 142 |

## A counting bound for arbitrary length

There are 2,816 inverse columns, 2,816 forward columns and
128 distinct carry epochs. Each epoch has 40 lower slots.
A carry occupies any 32 upper slots. Its first occurrence
uses the bootstrap price. Hence \(n\ge141\). Write I, F,
i, C, B, j and e for the seven columns of the table and put
\(A=\min(I,F)-i,\ D=|I-F|,\ T=B-j\). Every epoch pays
at least \(i+j\) plus the active carry premium, if present.
Call a lower column counted if it is on a carry slot or
if its epoch has no carry at all.

Let m be the number of epochs with a counted column, and z
the number with columns only on the eight positions outside
an active carry. Then \(40m+8z\ge5632\), whence
\[
 141-m\le\lfloor(z+1)/5\rfloor\le z/4 .
\]
The first class pays an additional A or more. The second
class pays at least \(A-T\ge A/4\) more on every profile.
Together they therefore pay at least \(141A\). If h epochs
have a counted column of the more expensive type, add hD.
Each epoch can hide at most eight expensive columns or
fit at most 40 if paying the premium. Consequently
\(2816\le8n+32h\), yielding \(h\ge53\) at n = 141 or 142,
and \(h\ge53-(n-141)\) in general.

A uniform lower bound on the total price follows,
\[
 2(e+(n-142)\ell)+n(i+j)+127(C-j)+T+141A+hD.
\]
Plugging in the weaker h bound, the minimum is at 141
because the slope \(i+j+2\ell-D\) is positive. This
counting argument permits arbitrary widths, ordering,
idle positions and extra rounds, with no live cap.

| Profile | Floor at 141 | Added lower charge per extra round | Paired 142 |
| --- | ---: | ---: | ---: |
| Low spacing | 363,177.0625 | 213 | 360,193 |
| High ×1 spacing | 360,709.9375 | 202 | 360,704.75 |
| High ×3 spacing | 360,453.9375 | 202 | 360,704.75 |
| Low waits | 8,487.625 | 4 | 8,397.6875 |
| High waits | 8,540.625 | 3 | 8,397.6875 |

For high ×3 the bound already excludes every \(n\ge143\).
At 142, \(m\ge141\) since \(m+z\le142\) and
\(40\cdot140+8\cdot2<5632\). If \(m=142\) add A.
If \(m=141,z=1\) add \(A-T\). Either suffices.
The sole remaining case has 141 column epochs and a
single empty lower epoch. Without a carry this empty
epoch can be dropped, which only lowers its price.
With a carry it is included in the following computation.

## A finite calculation at the minimum live cap

Enforce the 108 live-image limit, counting images through
the end of their forward epoch. At 141 epochs, or at 142
with one empty lower epoch, there are just eight unused
slots in the 141 nonempty epochs. Every such epoch has
at least 32 columns. For high ×3, forwards are more
expensive. A forward incurs D exactly when at least one
is needed on a carry position, or any occurs in an epoch
with no carry. Putting forwards first realizes this rule.
Even if eight more expensive forwards sit outside a carry,
the difference D is smaller than the carry premium.
The price formula above is exact for these schedules
when using the actual h.

The [integer program](gfn_discovery_dot_schedule.cpp) stores
completed inverse, forward and carry counts \(u,v,c\) and
the number of empty epochs used. It keeps the smallest h
for each state. The lookup key uses total unfilled slots
in nonempty epochs, \(c\), and \(22c-v\). These determine
\(u,v\) at a fixed epoch and empty count. For each legal
width w and carry decision b, require
\[
 u\ge\min(2816,22(c+1)+11)\quad\text{if }b=1.
\]
Before the last tile the eleven extra jobs are its odd
halves required as initial seeds. A forward can only use
a tile carried in a strictly earlier epoch. For f new
forwards the full range is
\[
 \max(0,u+w-2816,u+w-v-108)\le f\le\min(w,22c-v).
\]
Increment by \((w-f,f,b)\) and charge \(1_{f>8b}\).
No future epoch depends on the earlier order once these
counts are known. Issue the odd seed halves first, then
the remaining inverses and all forwards in tile order,
to recover a legal individual-column schedule.

| Epochs | Transitions | Minimum h | Live peak | High ×3 distance |
| ---: | ---: | ---: | ---: | ---: |
| 141 | 10,323,555 | 68 | 108 | 360,768.9375 |
| 142, one empty lower epoch | 24,085,212 | 64 | 108 | 360,907.9375 |

The [second replay](gfn_discovery_dot_schedule.py) takes each
minimizing trace through the dispatch word encoder and
[physical ownership checker](gfn_discovery_shift_order.py).
Both pass all 5,632 column identities, 128 carry dependencies,
the seam and predecessor transfers. A separate implementation
obtained the same minima. It used the end-of-epoch-138 live
bound to restrict holes to the final four epochs at 141,
and permitted an empty epoch anywhere at 142. Its transition
counts differ due to pruning and empty-epoch handling.

For a negative control the existing path-first schedule at
cap 140 actually peaks at 137, pays h = 54 and costs
**360,474.9375** on high ×3. This beats the original
142-round distance, falsifying the stronger arbitrary-cap
claim. The paired version on this same schedule costs only
356,568.75. At cap 108 the path-first paired cost is
357,016.75. The universal wait bound holds in both cases.

## Reproduction and scope

Run gfn_discovery_dot_schedule.py with the [single-thread
offline prefix](gfn_direct_sass.md#reproduction). It builds
the C++17 checker with Clang in a temporary directory.
The preliminary profile and control probes, compiler, path
reconstruction and rerun used 6.04 CPU / 6.83 summed wall
seconds on the M4, peak 102,596,608 bytes. The standalone
integer search took .03 CPU / .04 elapsed seconds and
12,468,224 bytes. The separate 141 and 142 checks took
.04 / .06 and 2.51 / 2.56 CPU / wall seconds, peak
15,761,408 bytes. No allocation, new labels or target powers.

Keep the [full discovery and proof price](gfn_wave_grant_limit.md#result)
at 112,535.807783 / 113,653.136004 T4-years with zero
new elapsed saving. The [arithmetic sensitivity](gfn_discovery_dot.md#instruction-and-cost-comparisons)
uses the alternative grid, the same 1,600,003 / 1,616,167
primaries, protected fees and equal-score comparison.
Avoid additional table searches for simultaneous improvement
of the three proxies in this model. Deciding the time effect
requires a matched hardware comparison including the shortened
inverse, transfers, cooperative waits, exits and protected stops.
