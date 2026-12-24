# Two adjacent columns across all 512 rows

## Protocol before the address replay · December 24, 2026

Test whether the [512-row square](gfn_discovery_resident.md)
can keep two whole columns on chip with the same 512 by
4,096 transform split. That would eliminate four 88 MiB
intermediate transfers on an internal square. Use 40 strips
with a two-column halo and a single grid fence. A pair has
1,024 words per field. Allocate eleven slabs and one incoming
seven-word record per row. Allow 64 registers per thread
in the 1,024-thread exterior. The existing full carry needs
two predecessor digits. Each pair has one lane per digit.

* A proposed sector contains four consecutive physical rows
  of a field and two consecutive columns. Try serving it by
  two exterior warps per field, each issuing two columns at
  16 physical rows, and a 512-thread middle block doing
  two successive pairs of rows. Load two rows per lane as
  one 64-bit word. Check both ports, every row mask, each
  aligned half-warp request and both the 32-byte sector
  and 128-byte line counts. Challenge this against an
  ordinary one-row middle and a mismatched predecessor.
* Charge the global root accesses of the two-column
  [column model](gfn_discovery_resident_cost.py). Try swapping
  a root index bit to pack the two active rows into one
  sector, preserving mirrored addresses at each shallow
  level. Check against separate requests and charge the
  entire table conversion once per 1,584-step interval.
  Test paired parity inputs, aligned draws, outputs, seam
  rotation, signs, predecessor and halo charges.
* Compare sector bytes before caches against
  [B](gfn_family_local128.md#cost-and-decision). Require at
  least 10% headroom after charging auxiliary conversions,
  roots, headers and halo, exact coverage on every port and
  a feasible shared allocation before further engineering.
  Quantify spill tolerance. Charge zero elapsed savings
  until compiled, verified end-to-end and timed on hardware.
  Use only a single low-priority host thread and no labels.

## Measured checks and decision

The [address replay](gfn_family_local512_pair.py) gives an
**18.05093% reduction in modeled sector requests** with paired
loads and repacked transform roots over a 1,584-step interval.
The [host differential check](gfn_family_local512_pair_middle.cpp)
matched **23,068,672 signed words** on all eleven fields against
the archived B middle arithmetic with ordinary tables. It
caught all eleven deliberately incorrect row indices. The
[compiler replay](gfn_family_local512_pair_middle.py) emitted
16 aligned 64-bit image loads and 16 aligned 64-bit stores in
both paired variants. Those widths are necessary for the gain.

| Middle | Virtual instructions per two rows per lane | Block barriers | Root sectors per 32 lanes per row | Modeled MiB per internal step |
| --- | ---: | ---: | ---: | ---: |
| B, two calls | 3,924 | 4 | 42 | 772.338 |
| Paired, plain tables | 3,910 | 4 | 70 | 671.127 |
| Paired, permuted tables | 3,942 | 4 | 42 | 632.627 |

The two-row figures count straight-line PTX sites. The compiler
test covers the middle only. The host test exercises the actual
field operations and shared exchange functions one row at a time
on identical signed inputs. It uses the ordinary and repacked
root initializers separately. Device memory ordering, native
spills, packed global transfers and the complete carry still
require a connected implementation. Elapsed credit is zero.

## Layout and checks

A line holds eight physical rows by four consecutive columns.
Its four aligned sectors each hold four rows by two columns.
A one-row warp would need 16 sectors to access 32 columns.
Instead one block owns a quartet of physical rows starting at
a multiple of four. In thread 2j+b, b selects the row pair.
Swap bits 2 and 4 and bits 3 and 5 of j on the outside of the
middle. Each 16-lane group moves four complete sectors across
two lines. Load both rows into registers before the first pass
and retain the first output until the second pass finishes.
The quartet has the same low two bits of the row root index,
so the two halves of each 64-bit access need the same mask.

The [existing middle](gfn_discovery_middle_nine_map.py) uses
17 vectors per padded row in its original form. Offset the
second row by 1,092 vectors to shift its service by 16 banks.
The 34,880-byte arena covers both rows. All four exchanges
preserve ownership between a read and the next write, even
across passes. The two outer exchanges move 7,680 words across
warps apiece. The inner exchanges stay within their warps.
Both middle and exterior access 2,883,584 sectors and 1,441,792
lines per image direction for the regular 23,068,672 words.

In the first two shallow root layers the two logical rows
of one warp differ in bit 5 or 9 of the index within the
plane. Swap that bit with bit zero on table construction and
lookup. This permutation is its own inverse and commutes with
bitwise complement on the power-of-two plane. It preserves
every reflected index. Adjacent aligned twins now share a
sector. All 4,096 pairs of shallow index groups give the same
count. Keep signs and permutations expressed in logical
indices. The count assumes the reuse in the B comparison.

Two warps per field process both columns. Use the same shared
address at the outer transpose and the carry. In carry warp g
use row g+32t for pair t. Store each of the seven edge planes
at 16g+t in its odd lane. Direct row order has a 16-way bank
conflict. The saved edge feeds the even lane, then the current
even digit feeds the odd lane. The slab and edge storage fit
in 59,392 bytes. Every strip must finish its two predecessor
reads before the grid fence. Rotate one row back at column zero,
negating the six sent words and slope only at global zero.
Using the same row at every strip gives 512 wrong predecessor
addresses. The rotated wing index must use the actual column
modulo eight. Using its low bit alone fails at 3,072 columns.

## Sensitivity

The [B accounting](gfn_family_local128_cost.py) uses 1,583
internal steps, 1,584 middles and identical standalone ends.
The new bill includes 1.71875 MiB for the halo field reads,
10.1171875 MiB for regular and halo side arrays, and the
two-column root model plus six header and rotation sectors
per exterior warp. Charge 427.40161 MiB per interval for
a read and a write of all eleven root banks, both directions
of field conversion and the side conversions. Aligned
8 × 32 field and 16 × 32 side transposes fill the lines
and pass all 32 bank checks on both sides. The empty grid
synchronization and cache effects have no sector charge here.

* Splitting the middle transfers into scalar words turns
  the reduction into a **4.7471% increase**. Splitting
  every exterior root vector increases requests **52.4053%**
  in the repacked case. The spill allowance before a tie,
  if only one stage spills, is 202.69 bytes per physical
  middle thread across both passes or 69.72 bytes per
  exterior thread per regular pair. The exterior has
  only 64 registers per thread at 1,024 threads.
* The [cold, drained cache traces](gfn_family_four_handoff.md)
  already reuse much of B's exterior traffic. Even granting
  free halo reads, the original input, final writes and draws
  require 5,898,240 sectors. At 320 GB/s the optimistic
  difference on these items alone is 28.03–43.26 microseconds
  with the 4 MiB model. Shared transfers, arithmetic, roots,
  fewer grid fences and a drop from 24 to 16 resident middle
  warps can change elapsed performance. The earlier eight-column
  trial lost 61.96% despite a favorable request count.

## Replay

Use the [pinned environment](gfn_direct_sass.md#reproduction)
and the same Clang CUDA frontend as the 128-row comparison.

~~~sh
nice -n 19 python -B gfn_family_local512_pair.py
nice -n 19 python -B gfn_family_local512_pair_middle.py
~~~

The final address run took .26 CPU / .27 wall seconds. The
compiler and UBSan run took 5.18 CPU / 5.51 wall seconds
with 200,572,928 bytes peak RSS on a single M4 thread.
Next test the exterior register budget, native load widths
and spills. Require agreement on a connected square before
requesting device timing.
