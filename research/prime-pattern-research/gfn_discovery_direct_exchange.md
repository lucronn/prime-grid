# Seven values crossing a carry tile

## Protocol · December 21, 2026

The [scaled carry](gfn_discovery_direct_gain.md#two-small-matrix-products)
passes six words \(f_j=t_j-p_j\), then the single
rounded h. Each transfer uses the signed predecessor.
Test the [cooperative grid](gfn_ring_kernel.cuh) at its
full index limits with abstract signed tags. Require
agreement on every position for the two predecessor
dependencies, correct narrow-buffer rotation and last
wide tile, independent of whether a transfer uses a
register shuffle or shared memory. Check wrap at the
physical zero, bootstrap outputs, per-warp disjointness,
all read and write bank groups for 1, 2 and 4 consecutive
words and the lifetime at both barriers. Reject any
misrouted tag, unsafe overwrite or width overflow.

Compare the [33-slot rule](gfn_aligned_octet_ring.md#layout-and-sign-proof)
to reversing the shared row on odd tiles, and to two
32-slot halves with strides 64 or 65. Predict a bank
conflict in the stride-64 seed path. Test wrong signs,
negation before rounding, stale edges, wrong lane 31,
the use of scratch for the last input and aliasing of
a predecessor slot. Include all-shared, all-shuffled
and hybrid storage costs as logical requests. Use a
single low-priority M4 thread and no target arithmetic,
prime labels, accelerator or cloud.

### Extension to the matched dispatch

The [full-loop comparison](gfn_discovery_direct_kernel.md)
uses the [shortened ten-run schedule](gfn_aligned_octet_seam.md#matched-result).
Repeat the address check with a tile-major image, one
upper half for each 16-row group and a separate lower
column half. Count all eleven seed planes, verify their
natural draw indices, check contiguous row coverage,
and try epoch parity in place of tile parity. Keep the
original rotating scratch test as a second layout control.

## Signed seeds and reversible rows

The [implementation](gfn_discovery_direct_ring.cuh) uses the
upper 512 lanes of blocks 8 through 39. Reduce the lane
modulo 512 before deriving the warp w and column c.
The row is \(r=16(\mathrm{block}-8)+w\). Its tile t uses
natural draw index \(4096r+32t+c\), with field j stored at
\((11t+j)16384+32r+c\). Each lane reads and writes its
own eleven words. The [shortened seam](gfn_aligned_octet_seam.md#seam-timing-and-original-root-charge)
preloads only the required second halves of tile 127.
In upper warp zero, lanes \(2w+k\) read
\((32r-2+k)\bmod16384\) there for \(k=0,1\).
All lanes recover the six components of f, then exchange
each component with the partner whose low lane bit
is flipped. Each odd lane evaluates h at its own position
with the even partner's f and the draw at
\((4096r-1)\bmod 2^{21}\).

For row zero both positions are positive indices at the
end of the image. Negate the outgoing f **and the completed
h** at that row only. Negating before the floor can change
the result, for example
\(\lfloor4/65536+1/4\rfloor=0\) and
\(\lfloor4/65536-1/4\rfloor=-1\).
The [word bounds](gfn_discovery_direct_gain.md#a-two-word-projection)
are 1,964,018,451 for f and 10,034,809 for h, also valid
with [raw intermediates](gfn_discovery_direct_raw.md#uniform-bounds-without-six-reductions).
Both signs fit. Digit zero receives both negatives.
Digit one receives the ordinary h of digit zero, which
itself used the negative preceding f. Store f at slot
\(33w\) and h in its own scalar per warp. Named barrier
2 with 512 participants publishes these seeds to the
upper half, separate from the column barrier.

Let \(b=t\bmod2,\ i=33w+(c\operatorname{xor}31b)\).
Store the six f words in aligned groups of four and two
at \(i+1-b\). Issue a full-mask warp barrier, then load
at \(i+b\). Even tiles write slots 1 through 32 and
read 0 through 31. Odd tiles write 31 down to 0 and
read 32 down to 1. The first incoming slot is disjoint
from every write and equals the last outgoing slot of
the preceding tile. The remaining 31 reads select
exactly the previous lane's store.

After computing h, send the current value from lanes
0 through 30 and the previous tile's saved h from
lane 31. The full-mask shuffle reads lane \((c+31)\bmod32\).
Save the current h in each lane, using only lane 31's
copy on the next iteration. The grid barrier between
epochs completes all shared reads before the next
tile's writes. Both types of edge persist over idle
epochs. A register shuffle provides no shared-memory
ordering. The alternative 65-slot layout stores at
\(65w+((32t+c)\bmod64)\), reads at the same expression
with c replaced by \(c-1\), and seeds slot 63.

## Address checks and costs

The [independent tag test](gfn_discovery_direct_exchange.py)
passed all 2,097,152 physical positions for both dependency
chains. It used the [placement counts](gfn_aligned_octet_placement.py)
to check 142 nonempty epochs and 11,264 distinct seed
addresses across eleven fields. Epoch parity would select
the wrong direction on **69 of 128 tiles**. Omitting
either sign failed at the first digit. Substituting the
current lane 31 at a seam failed at every one of 65,536
row-tile starts. In the original three-slot control a
scratch source for the last tile failed on all 512 rows.
Using the local offset for the sign would add 127 false
wraps. These are index tests. The [arithmetic experiment](gfn_discovery_direct_kernel.md)
tests actual words separately.

In a two-tile reverse-order execution with poisoned
initial memory, aliasing the incoming and outgoing
edge produced 32 wrong vector reads. Removing the
warp barrier permitted 992 wrong reads. Delaying the
bootstrap writers for the other warps gave 15 wrong f
and 15 wrong h seeds. Damaging the earlier bootstrap
partner changed all 16 initial h tags.

For width u words each consecutive group of \(32/u\)
lanes visits all banks once, also when reversed. The
four layouts passed 768 regular bank checks and 8,192
warp iterations. At stride 64, odd bootstrap lanes
write distinct addresses with the same starting bank.
Modeled service waves at widths 1, 2, 4 were 16, 16, 16.
At stride 65 or either 33-slot layout they were 1, 2, 4.
These counts use aligned lane subgroups and ignore
compiler splitting.

If s words use L shared slots and the remaining words
use register shuffles, the carry payload is
\(4\cdot16(Ls+7-s)\) bytes including scalar seeds.
Repeated counts include 65,536 warp tiles, excluding
the once-per-row bootstrap. Each shared word pays one
read and one write. The last row shares h too and
therefore needs a second warp barrier.

| s | Bytes at L = 33 / 65 | Shared waves | Shuffles |
| ---: | ---: | ---: | ---: |
| 0 | 448 / 448 | 0 | 458,752 |
| 2 | 4,544 / 8,640 | 262,144 | 327,680 |
| 4 | 8,640 / 16,832 | 524,288 | 196,608 |
| **6** | **12,736 / 25,024** | **786,432** | **65,536** |
| 7 | 14,784 / 29,120 | 917,504 | 0 |

The 76-block control can reuse the 32,768-byte column
allocation. Concurrent halves need separate storage.
The 33-slot hybrid and column payloads total 45,504
bytes. Two full storage unions reserve 65,536 bytes.
The forwarded control uses twelve shared and six
shuffled words, totaling 1,572,864 shared waves and
393,216 shuffles. Logical one-way word transfers fall
from 37,748,736 to 14,680,064 per square, a 61.11%
reduction or 2.5714× by count.

The transfer count earns **0% elapsed credit, 1×**.
At [matched success probabilities](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
of 50.008836246% / 50.008867697% retain 112,524.879600 /
113,642.206628 T4-years including screening, recovery,
proof, audit and independent verification. This exchange
adds no candidate features, training or inference. Native
allocation, barrier behavior, sustained time and
conversion costs still need measurement against the
[full-loop hurdle](gfn_discovery_direct_price.md#retimed-paths).

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_direct_exchange.py
~~~

The final run used .33 M4 CPU / .37 elapsed seconds.
Including the original control, hazard and tile-major
pilots gives 1.41 CPU / 1.63 elapsed seconds, peak
20,758,528 bytes. No accelerator or cloud use.
