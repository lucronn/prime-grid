# A staged 17-field dispatch for the five-field ternary exit

## Protocol before the physical replay · December 23, 2026

Use the geometry of the [timed binary schedule](gfn_family_column_middle.md)
and the [ternary carry](gfn_discovery_trit_coset.md). A field-count
pilot found a 218-epoch assignment with two compact banks per block.
Test the assignment on the actual word offsets and shared records.
Keep the binary launch decomposition, 40 blocks, 16-column tasks,
the 512-thread upper role on blocks 8 through 39, and both halves
of every 32-column tile. Use only the host and one low-priority
thread. No candidate labels, accelerator sessions or timing credit.

* Generate and independently decode the whole padded table. Test all
  sixteen nonzero cyclic displacements for the second staged bank.
  Require the work lower bound, one copy of each transform task,
  ordered carries, and strictly separated producers and consumers
  under arbitrary block ordering within each epoch. Include the
  special inverse halves at the end of the image, all 512 preceding
  row ends, and the negacyclic sign on row zero.
* Reconstruct the two column lane maps and the in-place carry addresses.
  Store five projected words and h together in 33 positions per warp.
  Check the shared offsets, bank groups, bootstrap publication,
  tile changes, direction reversal and every predecessor. Reject
  corrupt selectors, plane addresses, field tags, carry order,
  bootstrap dependencies, signs and shared slots.
* Compare constant storage, live shared storage, register limits,
  launch counts and middle waves to the 142-epoch reference.
  At fixed binary transform instructions per field, bound the room
  for the new carry and extra terminal work. Keep arithmetic,
  native code generation and elapsed time separate from the
  scheduling result.

## Result

The [host replay](gfn_discovery_trit_dispatch.py) fits all 8,704
column jobs in **218 epochs**, the minimum with one half-column
per block per epoch. It needs two fixed root banks per block.
All 2,097,152 predecessor records reached the intended digit.
The schedule leaves a narrow implementation question. At the
binary transform costs, even a 650-instruction carry warp leaves
less than 73 extra instruction visits per middle warp for the
cube terminal and all other increments.

## Jobs, root choices and ordering

The [binary table](gfn_family_column_slots.md) issues one 512-lane
job on the lower half of each of 40 cooperative blocks. A job
transforms 16 positions on each of 512 rows in one field. Each
of the 128 tiles has two halves, an inverse and a forward pass.
For 17 fields there are $128·2·2·17=8704$ jobs. Dividing by 40
and rounding up gives 218 epochs, with room for 16 idle jobs.
Every field needs 512 jobs and hence at least three different
blocks at this length. A single root bank per block could support
only 40 of the required 51 incidences. The construction proves
that two banks suffice. These minima assume the same indivisible
jobs and immutable banks for the whole cooperative launch.

Enumerate tuples of tile, half and field in that order, field
fastest. Use this sequence for forward work. For inverse work
move the last 17 tuples to the front. These are the second
halves of tile 127. The two lists advance independently.

| Epochs, zero based | Inverse jobs per epoch | Forward jobs per epoch |
| --- | ---: | ---: |
| 0–2 | 40 | 0 |
| 3–213 | 20 | 20 |
| 214 | 12 | 28 |
| 215–216 | 0 | 40 |
| 217 | 0 | 24 |

Write $i$ for completed inverses at the start of an epoch. Run
the next carry tile t if $i≥\min(4352,17+34(t+1))$. A carry
uses the upper 512 threads of blocks 8 through 39, each with
its own 16 rows. At t = 127 only 17 additional inverses are
needed because the other half was done in epoch zero. There
are 128 carry epochs from epoch 2 through 215. For each tile
the replay reconstructs the maximum inverse epoch, every
carry group's epoch and the minimum forward epoch. The counts
for the two consecutive gaps are (1,2) × 62, (1,3) × 61,
(1,1) × 4 and (2,2) × 1. All producers and consumers thus lie
on opposite sides of a grid barrier. The row seeds have an
additional ordering test below.

Give block b the root choices $b\bmod17$ and $(b+7)\bmod17$.
For each epoch, match the jobs to the lower roles by augmenting
paths. Either direction can use either bank. This permutation
leaves the upper tile byte attached to its original block.
Among shifts 1 through 16 only 7 and 10 passed all epochs.
Shifts 3 and 14 miss just epoch 214. At shift 14 the fields
6, 9 and 12 demand nine jobs but touch eight blocks. At shift 3
the set 2, 5, 8, 10, 11, 13, 14, 16 demands 21 and touches 20.

## Physical image

The [binary decoder](gfn_aligned_octet_dispatch.cuh) has 11 bits
for a plane and four for a field. The last of the 2,176 planes
and field 16 require wider indices. In each 32-bit word use
bits 0–1 for idle, forward or inverse (0, 1, 2), bit 2 for
the half, bit 3 for the bank, bits 4–8 for the field check,
bits 12–23 for $17t+q$ at field index q and bits 24–31 for
the carry tile or 255. Bits 9–11 are zero. This exchanges the
half and bank bits relative to the binary schedule so that the
word offset is still a single mask and shift.

~~~cpp
const unsigned offset = (word & 0x00fff004u) << 2;
const unsigned bank = (word >> 3) & 1u;
~~~

Each block row holds 218 commands, the two five-bit field tags
in word 218 and five zero words, for 224 words aligned to
32 bytes. This costs 35,840 bytes. Adding one 24,320-byte binary
table fits in 64 KiB at 60,160 bytes. Keeping both old tables
in the same constant space would take 84,480 bytes. The new
table alone can serve all three multipliers. Its little-endian
SHA-256 is
`e072db761fa446d7cb57701da59baf4612bb61e945fa807186af540fc5c1c1c2`.
The replay decodes the padded image, resolves the field from
the offset and checks the selected tag and the job multiset.

For lane x and word d in a lower job the inner word address
relative to offset is $1024d+32\lfloor x/16\rfloor+(x\bmod16)$.
The other side interchanges bits 4 and 8 of x. Both maps visit
the same 8,192 positions once. Adding the opposite half gives
the exact domain of the upper groups at offsets $32r+j$ for row
r and lane j. Plane bases are disjoint multiples of 16,384.
Consequently each full pass covers 35,651,584 words, or 136 MiB,
against 88 MiB in binary. The test factors the proof by plane
and lane so it can check all addresses without storing that image.

## One predecessor and six shared words

The binary [seed calculation](gfn_discovery_direct_ring.cuh)
needs positions −2 and −1 relative to the start of each row.
The [ternary equations](gfn_discovery_trit_coset.md#why-the-short-exit-works)
compute h and all five p words using the current twelve S
inputs and draw. The only initial read is the previous digit,
at draw index $(4096r-1)\bmod 2^{21}$. In each of the twelve
input planes its word is at $(32r-1)\bmod16384$ within tile 127.
The replay checks the entire seventeen-field address envelope
of 8,704 words. The twelve S planes alone require 6,144 reads.
All second halves precede the first carry. The replay also
checks the seed read against the epoch that overwrites its
source row, including the preceding group's last row.

In each upper group the first sixteen lanes form the row seeds.
Negate the five p words and h together for row zero, after
projection with the original draw. Publish each seed at record
$33w$ for local warp w and use a 512-thread upper barrier.
For tile t set $f=t\bmod2$ and $b=33w+(j\mathbin{\mathrm{xor}}31f)$.
Lane j writes its six words at $b+1-f$, synchronizes its warp
and reads the predecessor at $b+f$. On an even tile position
zero survives and 32 becomes the next seed. On an odd tile
position 32 survives and zero becomes the next seed. The replay
tracks one signed position label per complete record over all
512 rows. Using epoch parity breaks this on a gap in the carry
sequence.

Store the first four p words as an array of 528 aligned 16-byte
vectors and the last p with h as 528 aligned 8-byte vectors.
The arrays begin at byte 32,768 and 41,216. The 387 distinct
service groups tested across seed writes and both warp directions
use all 32 banks once per 128-byte group. The vector-width
assumption requires a native instruction check.

| Per cooperative block | Binary | Ternary |
| --- | ---: | ---: |
| Lower transpose bytes | 32,768 | 32,768 |
| Upper state bytes | 12,736 | 12,672 |
| Two compact banks | 8,736 | 8,736 |
| Total | 54,240 | 54,176 |
| Spare in the 65,536-byte allocation | 11,296 | 11,360 |

The ternary banks start at 45,440 and 49,808. This assumes
the [same compact view](gfn_family_column.md) of 70 eight-byte
roots and 238 sixteen-byte pairs, with the field-specific
arithmetic still to be implemented. The single shared record
replaces the binary separate h seed and lane-to-lane h exchange.

## Launch and instruction limits

Carry over the [launch split](gfn_discovery_shift_segment.cuh)
for a segment of m steps. One forward launch opens it. Use
m row middles, $m-1$ cooperative inverse/carry/forward launches,
one final inverse and a standalone carry. That is $2m+2$ launches
before resets, checks or conversions. The standalone columns
grow from 2,816 to 4,352 blocks at 512 threads, targeting two
blocks per SM. The cooperative kernel has one 1,024-thread block
per SM, a maximum of 64 registers per thread, and 217 grid
barriers versus 141. Spills, local memory, synchronizations and
the 1, 3 and 9 paths require compilation and testing.

The [B middle](gfn_discovery_middle_reuse.md) uses 256 threads,
80 registers each and 17,408 shared bytes per block. On a T4,
allocation in units of 256 registers per warp makes 80 the
largest count supporting three resident blocks in 65,536
registers. At 81 the rounded allocation is 88 per lane and
three blocks need 67,584 registers. On 40 SMs the 5,632 binary
blocks need at least 47 waves at three per SM. The 8,704 cube
blocks need 73 at three or 109 at two. The wave count describes
capacity. Overlap and elapsed times remain unmeasured.

Subtract 1,584 old middles of $45056·1327$ warp instruction
visits and 82,636,468 standalone visits from the [S total](gfn_family_column_forty.md#results-of-the-linked-t4-builds)
of 233,341,003,838. Divide by 1,583 internal boundaries to
obtain 87,525,014. Adding the B middle at $45056·1286$ gives
145,467,030 visits per steady binary step.

At the [binary column rates](gfn_family_column_base.md#whole-interval-count),
the two wings and one B middle in seventeen fields cost
$69632(641+591+1286)=175333376$ visits. Applying the same
[loop and preload paths](gfn_family_column_forty.py) to 80
staged banks, 218 epochs and one successful poll per grid
barrier adds 41,200 setup, 2,784,000 loop and 4,739,280 grid
visits. The difference from $145467030\log_2 3$ is 47,661,931.64
visits. With C visits per active carry warp, M additional visits
per middle warp and E covering all other increments, break-even
in this model requires

$$
65536C+69632M+E < 47661931.65.
$$

| Assumed C | Maximum M, granting zero E |
| ---: | ---: |
| 600 | 119.7773 |
| 650 | 72.7185 |
| 700 | 25.6596 |

The intercept is 727.2634 visits per carry warp. Include idle
roles, seeds, address changes, extra polls and altered transforms
when testing a compiled implementation. The threshold compares
steady aggregate visits. It omits the ends and reset costs and
does not model warp stalls, throughput or elapsed time. The
[measured comparisons](gfn_family_column_middle.md) used a known
binary composite. Campaign credit from this test is zero.

## Replay

~~~sh
nice -n 19 python3 -B gfn_discovery_trit_dispatch.py
~~~

The final single-thread M4 run used 0.85 CPU seconds, 0.88
elapsed seconds and 29,032,448 peak resident bytes. Eleven
deliberate changes failed at their intended checks, including
a premature carry, a delayed bootstrap half, a lost wrap sign
and a 32-slot stride. The script needs only Python 3.11 or newer.
