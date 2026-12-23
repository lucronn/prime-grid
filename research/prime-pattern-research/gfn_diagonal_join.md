# Reusing the inverse gate square on grouped GFN keys

## Protocol before timing · December 21, 2026

The Euler stage consumes few of the counted
Montgomery products. Apply the [diagonal square](gfn_inverse_gate.cuh)
to the more expensive [grouped seed ladders](gfn_group_seeds.md).
On the same 391 starting values for each position
replace their 8,219 Montgomery squares, retaining
the conversions, CRT, all 6,386 assembly products,
expansion, and the two isolated scale squares.
Use the existing canonical multiply for 85–86 bits.
Reduce each high-band ladder only once at its end.
Require a proof covering the deliberately wide
starting inverses and verify noncanonical cases.

* Verify all original 56 positions including
  composites, with all 268,800 final keys checked
  against independent powers. Check direct
  confirmations, the 28 planted hits, 14 false tags
  and overflow boundaries. Also run the original
  group study unchanged through its usual command.
* Time the complete computation of 4,800 keys on
  the same 48 high-band positions from 73 through
  84 bits. Use one warm-up and six scored rounds,
  alternating order, writing into the same
  layout, checking outputs after each arm pair.
  Require 5% lower aggregate host time, improvement
  in both orders, and five or more wins. Include
  inverse table fetches, nodes and all sources of
  scale in the key calculation. Keep accurate scope
  on hash work, replay and transfer.
* Compare the square loops in virtual SM75 code.
  Price the complete screen share required to save
  .1% of the slower nominal bill under the host
  ratio as an explicit sensitivity. Reject timing
  credit without direct full comparable device tests.
  Use one local thread, low priority and no GPU.

## Arithmetic

Let \(R=2^{87}\), \(2^{72}<q<2^{84}\) with
\(q=1+2^{24}k\), and \(r=q/R\). The forward
conversions are the original canonical Montgomery
products. The inverse of 2 starts at \(2^{23}\).
For an odd group product P the [existing CRT
construction](gfn_group_seeds.md#initial-representatives)
returns \(X=(R+tq)/P\), \(0\le t<P\), with
\(1621\le P\le219826037\). It can exceed q.
Nevertheless \(X<q+R/P<R\) and
\[
 \frac{X^2}{qR}<r+\frac2P+\frac{1}{rP^2}
 \le .126237 .
\]
The right expression decreases in P and is
convex in r. Check the two endpoints \(2^{-15}\)
and \(1/8\) at P=1621. The first raw reduction
therefore lands below \(1.127q\). Every subsequent
square with input below \(2q\) returns below
\(q+4q^2/R<1.5q\). The [diagonal carry bound](gfn_inverse_gate.md#inverse-power-with-no-table-or-seed-conversion)
applies from the first step because all inputs
are below R. One subtraction at each ladder exit
restores the canonical representative before
assembly, negation and hashing.

There are \(254\cdot20+17+17+135\cdot23=8219\)
squares, so this removes 7,828 intermediate
canonicalizations. The [packed schedule](gfn_group_warps.md#masked-multiplication-counts)
issues \(8\cdot20+5\cdot23=275\) pure square
warps out of 506 grouped, partitioned product
warps. Keep the two later scale squares on ordinary
multiplication lanes shared with expansion. Counting
six input limb products instead of nine removes 825
wide multiplies from these warp instructions. These
are changes within the same 15,364 scalar Montgomery
calls per position. Multiplying earlier timing
sensitivities would double-count shared work.

## Correctness and counterexamples

The [replay](gfn_group_seeds.cpp) supports its
original input and output by default and selects
the new square with the diagonal option. It
checks every intermediate square range on the
audit path. On each of the 48 positions in the
73–84 bit bands the revised computation produced
the exact 4,800 expected keys. The remaining
eight positions above that range exercised the
original path. Both invocations matched all
268,800 direct modular powers and the same two
SHA-256 digests. The 134,400-key pilot digest
is the [archived value](gfn_group_seeds.py).
For the 134,400 edges it is
8393828630f9428820a3ec2f8b2cfdafb931f69032d965d58ad74569140ebd03.
The starting group inverses included 553 and
568 wide values respectively. The tag and
confirmation replay recovered all 28 planted
hits, rejected 14 deliberately incorrect tags,
and respected all four output-space cases.

An independent rebuild checked 10,166 ladders
and 213,694 squares at 26 positions. It used
integer REDC with a single 87-bit adjustment
and allowed even the forward conversions to
stay wide. For the smallest and largest P it
included k=1152921504606833602 and
1152921503752778873 respectively with
\(q\equiv R\bmod P\), forcing \(t=P-1\).
It observed 568 wide inverse starts, 23 wide
forward encodes and **78 final corrections**.
Dropping the last normalization would break
the canonical-key invariant.

## Host timing

The [driver](gfn_diagonal_join.py) compared all
48 high-band positions per pass with the same
CRT table and input plans. It initialized both
buffers, warmed up both paths, then used the
C++ steady clock. It checked byte equality after
each pair outside the timed region. Each arm
kept the same terminal range checks and disabled
per-square audit assertions during timing.

| First arm | Original seconds | Diagonal seconds |
| --- | ---: | ---: |
| Original | .007332208 | .005583667 |
| Diagonal | .007236125 | .005570917 |
| Original | .007408167 | .005654375 |
| Diagonal | .007094542 | .005809833 |
| Original | .007134417 | .005549667 |
| Diagonal | .007212000 | .005529625 |
| **Total** | **.043417459** | **.033698084** |

The new routine won six pairs and used **22.385868%
less host time, 1.288425×**. Savings when timed
second and first were 23.255458% and 21.502871%.
The short repeats use the same inputs on one M4.
This is timing for full grouped key generation,
including CRT reads and scale work. It excludes
hash walks, confirmations, sieve dispatch, table
setup and accelerator transfer. The isolated
23-square SM75 virtual loop fell from 82 to
49 instructions per iteration. Counting its setup
and exit gives 1,917 versus 1,184 virtual operations,
a 38.2368% reduction with no explicit local
accesses or calls in this compilation.

To save .1% of the [125,907.976-year slower bill](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
at this host ratio, at least **29.6804%** of the
1,894.998724-year high-band screen would need to
scale that way, with zero additional cost. This
mix has yet to be measured. The archived device
uses different seed groups. The next fair test is
a full comparison of both ordinary and grouped
seed layouts, giving **both** the diagonal option,
on identical complete windows. Include the
mask, Euler, key assembly, hash collisions and
direct confirmations. Add the setup and transfer
price before assigning any discovery credit.

Run gfn_group_seeds.py and gfn_diagonal_join.py
using the [same offline prefix](gfn_inverse_gate.md#price-relevance-and-reproduction).
Both parent runs including compilation, UB checks
and the compiler experiment took 5.25 CPU /
6.34 wall seconds, peak RSS 129,220,608 bytes.
The independent ladder calculation used .19 CPU /
.21 wall seconds with peak RSS 18,038,784 bytes.
No GPU, cloud billing or target prime test.
