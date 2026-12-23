# A bounded schedule for the pruned inverse trees

## Protocol · December 21, 2026

Use the existing [13,246-product construction](gfn_balanced_groups.md)
and both complete signed graphs. Independently check
a proposed schedule of 422 warp product issues, with
the last ascending level sharing an output pass
and the last three inverse levels assigned to two
warps. Compare to 506 on the [partitioned 391-ladder
plan](gfn_group_warps.md). Verify capacity within
1,024 triples and 416 threads. Require exact symbolic
values for every published seed, all 4,800 keys and
all three scaled sibling operations. Check incomplete
subtrees, duplicate labels, slot reuse, 32-byte sector
counts for the lookup table at the 18 previous
positions and both input and output order. Account
for warp shuffles and separate synchronization
before the ladders. Reject a scheduling gain if any
dependency fails or fewer than 10% of the reference
issues are removed. This is a count test only.

## First schedule

The [symbolic replay](gfn_balanced_warps.py) represents
each power by its positive rational base before raising
to \(L=2^{23}\). Thus a marked right seed p has
label \(1/(16p)\). All denominators are units after
the mask. The graph checks every forward and inverse
product, including the final signs encoded separately
in the right hash keys. Store the original rank above
the low 18 bits of each axis value. Insert the left
tags and probe with the right keys as in the
[reversed join](gfn_group_seeds.md#reversed-join-and-overflow-controls).

Count one warp issue per 32 lanes executing a full
Montgomery multiplication, including partially used
warps. A block contains 13 warps. The 255 forward
and 59 inverse ladders occupy eight and two aligned
warps. The exceptional powers of two finish early
within the same loops, costing \(8\cdot21+2\cdot23=214\)
issues in total. Call the four increasing levels of
forward tree products U1 through U4, and the five
levels from each inverse root to its leaves D1
through D5. The final group contains 30 real leaves.
Skip its empty pair and alias the unary parent
to its only child.

Interleave U1–U3 with the three forward graph
levels. Include the first and second scale squares
in the first two levels. In the third, prepare
three extra products by multiplying the scale into
the forward complements on group 2 intervals
\([24,28),[24,26),[24,25)\). Use them in place
of the ordinary siblings only for the children
\([28,32),[26,28),[25,26)\) on descent. This
moves all three subtree marks off the descent path.

| Stage | Work | Warp product issues |
| --- | --- | ---: |
| Ladders | 255 forward, 59 inverse | 214 |
| Forward 1 | 274 nodes, 127 U1, 1 square | 13 |
| Forward 2 | 149 nodes, 63 U2, 1 square | 7 |
| Forward 3 | 27 nodes, 32 U3, 3 shadows | 2 |
| Left outputs and upper tree | 2,400 keys, 35 third operands, 16 U4, 16 D1, 32 D2 | 79 |
| Lower tree and duplicates | Two warps of four-leaf branches, 17 extra marks | 15 |
| Right 1, 2, 3 | 242, 148, 29 nodes | 8, 5, 1 |
| Right outputs | 2,400 keys, 87 third operands | 78 |

The sum is 422, **16.60% below 506**.
In the second warp with a third operand only
three lanes need that multiply. Use 16 of the
remaining lanes to form the U4 siblings needed
by D1. Keep the ordinary key in a separate register.
The same warp computes D1 and shares those registers
with D2 lanes by shuffling three words per residue.
All other left outputs use completed inputs.

At peak the 314 starting powers, scale, 450 left
nodes, 222 lower tree products, three shadows,
32 D2 results and reserved zero occupy 1,023 triples.
The two lower-tree warps process 64 branches. Each
lane owns a four-leaf interval and performs one D3,
up to two D4 and up to four D5 operations. The
warps use 32, 64, 128 and 32, 62, 126 real products
respectively. In the first warp are all 16 common
odd seeds needing copies, the primes 5–61. After
a warp sync, form those marks and the mark of two.
This schedule has ten stages with nine block
barriers after the ladder stage begins, plus the
separate root preparation described below.

## Two tighter schedules after the initial test

An independent audit suggested doing U3 through
D2 inside a single warp and moving the final
descent into the left output stage. This requires
additional register lifetimes. Number the U3
registers 0–31. For D1 lane i below 16, form its
U4 sibling from registers \(2(i\mathbin{\mathrm{xor}}1)\)
and the next register, then multiply by the
corresponding inverse root. D2 lane j takes
D1 register \(\lfloor j/2\rfloor\) and U3 register
\(j\mathbin{\mathrm{xor}}1\). All source lanes are
in the same warp. The remaining 16 lanes of U4
and D1 can compute 27 forward nodes and three
shadows, all available from the preceding stage.
Use one common multiplication call after operand
selection in each pass. These four passes take
the place of the two forward-3 issues and the
upper-tree work. The D3–D5 warps finish before
starting their own left-output work. This gives
421 issues and eight intervening block barriers.

Use slots 1–255 for forward seeds and 256–705
for left nodes. Place nine depth-one labels with
no direct output consumer at 521–529. Their
values are 4, 10, 14, 25, 26, 35, 46, 49 and
121, all last used by the end of forward 3.
Use 706–755 for private seeds, 756 for inverse
two, 757–764 for roots, 765 for scale, 766–768
for shadows and 769–896 and 897–960 for U1
and U2. Allow a unit in the empty U1 slot.
Keep U3 in registers, with slots 961–992 available.
Use 993–1023 and slot zero for D2. Slot zero here
is a direct tree address outside the axis decoder.
The value occupying it later maps to a missing leaf.

For branch i from 0 to 63, publish the four
leaf results into the following four locations.

* U2 index \(i\mathbin{\mathrm{xor}}1\).
* U1 indices \(2i,2i+1\).
* For even i, scratch index \(\lfloor i/2\rfloor\)
  from 961. For odd i, D2 index \(\lfloor i/2\rfloor\).

Read the complements and D2 values before a
warp sync and the leaf writes. Adjacent owners
are in the same warp. The checked read and write
sets have no cross-warp conflict. Skip the last
two absent leaves. Use the eight retired root
slots and the nine released depth-one slots for
the 17 duplicate marks. Synchronize the first
warp before reading its own leaves. All 322
right seeds now occupy distinct slots above 419,
so right nodes may reuse 1–419 after the next
block barrier.

### Filling idle lanes

Of the 35 left and 87 right triples, 35 and 82
respectively contain at least two seed operands.
Choose the first 20 and 23 eligible rows in
original order. Precompute a seed pair in 13
and seven idle lanes of the first two left levels
and 14 and nine idle lanes of the first two
right levels. The signed labels check all 43
recompositions. The left batches now have 415
and 220 products and the first two right batches
256 and 157. The 23 late scratch slots 420–442
are clear of right seeds and nodes.

The 20 early left pairs use slots 961–980.
Arrange the first 15 left outputs as the remaining
triples, then one original binary, the 20 precomputed
pairs with their final operands, and all other
binaries. Physical warps zero and one own both
the preloads at output ranks 16–35 and the leaf
writes into their respective slots. Preload those
pairs into registers before the warp sync and
writes. The first warp uses 15 lanes for final
triple products and 17 for marks in the same
second multiplication. Preserve the ordinary
binary results. The right outputs now have
exactly 64 triples. Keep the original index in
the packed word throughout each permutation.

The issue counts are now
\(214,13,7,4,90,8,5,1,77\), totaling **419**.
The 13,246-call plan uses 5,352 forward and
1,351 inverse starting calls. With that 214-issue
ladder phase fixed, the remaining 6,543 scalar
products require at least
\(\lceil6543/32\rceil=205\) issues. The schedule
attains this count lower bound. A different
graph or ladder split could change the bound.
Further lane packing alone has no headroom here.

## Other work and limits

The table-sector comparison uses the same aligned
16-bit subtables and offsets at the 18 old positions.
Both plans requested 304 sectors in every case, or
9,728 bytes for 608 useful bytes before cache effects.
With five coefficient arrays of 32-bit words at
aligned addresses, eight 32-lane groups add 160
sector requests or 5,120 bytes. This excludes other
metadata. A warp reduction with five sums and
five shuffle levels per group needs 200 warp
shuffles and as many adds over eight groups. Add
carry handling, packing and writing eight triples
to shared storage. Before the ladders, synchronize
the block so their two inverse warps can read the
prepared values. This makes nine block barriers
including that exchange on the tighter schedules.
The U3–D2 exchange can use four three-word
shuffles, separate from the CRT reduction. The
lower-tree stage needs two warp syncs before
writes and one more before reading duplicated
seeds. The 1,024 triples, 2,048 heads and 2,400
links occupy 30,080 shared bytes.

The 419 versus 506 comparison gives 17.1937%
fewer warp products, a 1.20764× count ratio.
The price of a warp product varies by ladder
and assembly type. One warp now handles the
whole third stage and two handle the lower tree.
Serial dependencies, additional selections,
register pressure and synchronization may erase
the count gain. If the full high screen tracked
the same ratio, the difference would be 325.820
T4-years. A .1% campaign gain at the slower rate
would require 38.64% of that screen to scale
this way with zero other cost. No credit applies
to the discovery forecast. Further tuning of this
graph needs compiler evidence on spills and
uniform instruction issue. A more consequential
route would have to reduce the [main power
test or the number of paid tests](gfn_joint_exposure.md).

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_balanced_warps.py
~~~

A seed census and three successive checks,
including the two refinements, took 7.28 CPU /
10.01 wall seconds on the Apple M4, peak RSS
79,249,408 bytes. Independent graph and pair
counts used 1.77 CPU / 2.63 wall seconds, peak RSS
74,809,344 bytes. The independent schedule used
another placement of early pairs. The script
verifies the warp-zero and warp-one placement
above. No GPU work or target primality testing.
