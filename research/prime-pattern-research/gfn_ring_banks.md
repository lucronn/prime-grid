# A conflict-free shared row for the cooperative carry

## Protocol before local compilation · December 21, 2026

The [signed ring](gfn_ring_kernel.cuh) publishes 15 words per
carry position. Most lanes use their own lane index as a
shared address. Lane 31 uses one of two edge banks separated
by 16 elements. When the edge maps to a bank already used
by the other lanes, the block may need another shared-memory
transaction. A cooperative epoch waits for its slowest role.
Check whether a row-local remapping can remove the extra
wavefronts without introducing register spills or extra
cross-warp dependencies.

For a 16-warp block let A = 33 times the warp index. Use
the same offsets in both 64-bit slope arrays and all eleven
32-bit quotient planes. Positions A+1 through A+31 hold
the first 31 columns. On an even tile read the old edge
at A and write the new one at A+32. Reverse this on an
odd tile. At startup have warp zero publish the 16 initial
records to A. Check its overlap with the bootstrap scratch.
Keep the end-of-initialization block barrier, and consider
using warp synchronization in place of both block barriers
inside a regular carry epoch.

Check all 128 tile times, owners, the read before overwrite
rule and both signs for the full 512-row shape using exact
position tags. Check the 16 initial pairs for shared hazards.
Require rejection of damaged strides, bank choices, wrap
and bootstrap records. Compare transaction counts with
32 banks using one 32-lane request for a scalar 32-bit
word and two 16-lane requests for a 64-bit word. Count
distinct words per bank. Treat this as a model of shared
requests only. Check the emitted access widths and address
selection in Clang virtual sm_75 assembly. Measure both
multipliers and preserve the original native experiment
and its pinned source files separately.

Require conflict-free regular requests, no local memory
or calls in the virtual kernels, no increase in shared
allocation and no material growth in static instructions
(ceiling +1% in each kernel). A pass justifies a later
native occupancy and timing comparison. Give this change
no reduction in the discovery estimate here.

## Ownership and bank proof

The regular stores of a warp occupy either A+1 through
A+32 in order or their cyclic rotation onto A through
A+31. The loads occupy the complementary window, likewise
rotated when needed. Each load gets its predecessor: lane
zero sees the last tile's edge, and lanes 1 through 31 see
the preceding lane. Each warp's two windows together cover
one interval of 33 elements, disjoint from every other
warp. The current input is indexed by a unique field, row
and column. Both data exchanges inside the tile therefore
need only a full warp barrier. All lanes of a given warp
enter both barriers. The cooperative grid barrier still
separates every two epochs.

During initialization the first warp writes the 32 slopes
at addresses 0 through 31. Odd lanes read their even
partners after a warp barrier. Their new edge destinations
0, 33, ..., 495 intersect the old slope reads only at
zero. Lane 1 reads zero and then writes it itself. The
end-of-initialization block barrier is essential for the
other 15 warps. The quotient of the final position uses a
positive predecessor. The wrap applies at physical zero.

Each scalar plane covers every bank once per request.
Each half-warp in a naturally issued 64-bit request covers
all 16 bank pairs once. The plane base just rotates the
banks. For the older layout, 31 interior positions occupy
bank indices 0 through 30. The remaining address lands on
bank 31 for only one of 32 warp and parity choices in
each direction. Counting both directions over the two
parities gives 62 two-way conflicts per 64 scalar requests.
The old 64-bit half-warp including the exceptional lane
needs the remaining bank pair 15. This is available for
warp 15 at either parity, giving 60 two-way conflicts in
128 subrequests overall.

| Regular work over 16 warps and two tiles | Original | Row of 33 |
| --- | ---: | ---: |
| Wavefronts per 32-bit plane, reads and writes | 126 | 64 |
| Wavefronts per 64-bit plane, reads and writes | 188 | 128 |
| Eleven scalar plus two wide planes | 1,762 | 960 |
| Full 32 blocks and 128 tiles | 3,608,576 | 1,966,080 |

This removes 1,642,496 modeled wavefronts per carry,
**45.516459%**. The number of instructions and the data
payload for these requests are identical. At one wavefront
per SM cycle, evenly divided over 40 SMs at 705 MHz,
the difference corresponds to 0.058245 ms of bank service.
The time visible in a whole square depends on the actual
machine instructions, cache and concurrent transform work.
The cold bootstrap is excluded from the table.

## Validation

The [row checker and generator](gfn_ring_banks.py) matched
2,097,152 signed positions, rejecting five damaged cases.
An independent replay of 131,072 endpoint-block positions
reproduced both counts. The storage field drops 32,640
to 31,680 bytes. The union still needs 32,768 bytes.

For both shifts and both multipliers, the sm_75 Clang 22
virtual kernel went from 4,325 to 4,327 instructions
(+0.046243%). Block and warp synchronization counts went
from 7 and 1 to 5 and 3, including the grid placeholder.
The 32-bit shared stores and loads remained 70 and 59
across all branches. The 64-bit counts remained 6 and 4.
Separate inspection found two predicated address selections
before the regular slope stores, with two 64-bit stores
and two 64-bit loads. This passes the static test. Next
check native register count, spill traffic, exact device
outputs and time against the original ring. Preserve the
earlier [timing experiment](gfn_ring_sustained.md) independently.

Low-priority single-thread M4 checks took 17.27 CPU / 50.52
wall seconds, peak 191,528,960 bytes. The independent replay
took 0.18 / 0.48, peak 29,065,216 bytes. Virtual address
inspection took 9.45 / 38.49, peak 186,253,312 bytes.
No GPU run of this revision or price credit.
