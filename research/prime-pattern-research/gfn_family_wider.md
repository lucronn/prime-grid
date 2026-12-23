# Moving one transform layer into the middle across 142 epochs

## Protocol before the schedule search · December 22, 2026

The [paired transpose](gfn_family_column_pairs.md) preserved the
existing image-line traffic and missed the device timing criterion.
Try splitting the same 2²¹ positions into 256 rows × 8,192 columns.
Use two sets of four levels in the synchronized columns. Move the
ninth level into the middle with the remaining 4 + 4 + 1 levels.
This is a proposal to reduce column synchronization costs. The
ninth layer's products and communications still have to run.

First test the structural requirements with a one-thread offline
replay. Keep 40 blocks, 512 lower lanes and 32 carry half-blocks.
Keep the 128 tiles, the 512 carry strips of 4,096 and both signed
predecessor reads. A new half-field owns a full 32-column span in
each of 256 rows of one strip parity. The first carry now needs
all 22 inverse jobs of the final tile, up from eleven.

* Minimize the peak count of live half-fields during 142 epochs.
  Include a job until the end of its forward epoch. Charge an
  inverse from the start of its epoch. Require all inverse and
  bootstrap dependencies strictly before each carry and all
  affected writes strictly afterward. Check feasibility with
  two persistent root banks per block, compare to the old peak
  of 89 and include startup and finalization.
* Check logical row, register, global sector, 128-byte line and
  shared bank counts against the existing layout. Require a
  complete invertible middle mapping in 32 KiB, including the
  register masks, warp-local inner exchanges and two block
  barriers. A 512-thread middle needs at most 64 registers per
  thread for two resident blocks. The present 256-thread middle
  uses 80. Reject line savings if they increase the sector count.
* Require separate proof of the signed orientation and root
  arithmetic, register and timing checks before using the shape.
  This geometry experiment assigns zero elapsed saving.

## Exact schedule bound

The [replay](gfn_family_wider.py) attains a minimum peak of **114
live half-fields** for the specified schedule with 142 epochs and
141 grid barriers. For the lower bound, use one-based epochs. Each
of the 128 tiles requires 22 inverse jobs, a carry across all groups,
then 22 forward jobs. Each job occupies one of 40 places. Count an
image as live from the start of its inverse epoch to the end of its
forward epoch, inclusive. Write L for the peak.

* Inverting tile 0 and the two parities of tile 127 takes 44 jobs.
  The earliest first carry is epoch 3. Only tile 0 can have forwards
  in the first four epochs, and those can run only in epoch 4. All
  inverses in this quartet are simultaneously live in epoch 4. At
  most L + 22 jobs fit.
* Carry 127 must run by epoch 141 and carry 126 by epoch 140.
  All inverses for tiles 0 through 125 must finish before epoch
  139. Tile 127 was inverted at startup. Only tile 126 can have
  inverses in the final quartet, all in epoch 139. All images
  forwarded in this quartet are live in epoch 139. Again at most
  L + 22 jobs fit.

Thus 5,632 ≤ 2(L + 22) + 134 × 40, giving L ≥ 114. The witness
fills all interior epochs and 136 of 160 places in each end quartet.
The first and last carries have **zero-based** indices 2 and 140.
An independent count reproduced the peak and cumulative total.

| Image occupancy | [Current schedule](gfn_discovery_parity_native.md) | Wider |
| --- | ---: | ---: |
| Peak live half-fields | 89 | 114 |
| Peak image data, MiB | 2.78125 | 3.5625 |
| Sum of live counts over epochs | 11,033 | 13,518 |

Each half-field holds 8,192 four-byte words. For block b keep roots
for b mod 11 and (b + 1 + floor(b/11)) mod 11. Fill idle places
with temporary jobs so demand for each field lies between two and
five. For every nonempty subset of s fields, at least
min(5s, 40 − 2(11 − s)) blocks have a bank for a member of the
subset. The replay checks all 2,047 subsets, solves each matching
with the [existing assignment algorithm](gfn_family_column_slots.py),
restores the directions, removes the temporary jobs and verifies
every dependency. The 24,320-byte dispatch has SHA-256
`59ed663d170def07240020b067d67c2f016870fca00986073b24e8e665ff5938`.

## Column and middle addresses

The new job fixes strip parity h. In strip 2R + h, lane c owns tile
offset 64R + 32h + c. Each warp now accesses a single aligned row.
Across the four column reads and writes per square, counting each
warp instruction separately, the number of **128-byte line touches**
falls from 5,767,168 to 2,883,584. Both layouts touch 11,534,336
32-byte sectors. These address counts do not measure traffic to
DRAM. Both column transposes preserve the low five bank bits c.
Bootstrap reads the last two words of the preceding strip, 512
words from each parity per field.

After the moved split, give sibling b and logical word 256g + 16r + c
the following shared word, with g, r and c in 0 through 15.

~~~text
column = c XOR floor(r/2) XOR (8 × (g mod 2)) XOR (8 × b)
word = 4096b + 256g + 32 floor(r/2) + 2 column + (r mod 2)
~~~

For warp w and lane l the outer pass uses c = 8(w mod 2) + (l mod 8)
and r = 2 floor(w/2) + (floor(l/8) mod 2). Lane bit 4 selects the
high bit of g before the shuffle and the sibling afterward. The
partner is l XOR 16. For prefix P, child 2P + b has forward mask
8(P mod 2) + 4b and inverse mask 8b. The inner stride-16 pass loads
pairs at consecutive r. The stride-1 pass fixes g and r. The replay
checks all 8,192 words in 32 KiB and 1,792 bank groups across the
mask panel. Inner exchanges stay in one warp. Middle global accesses
touch two lines and four sectors per warp.

## Decision and reproduction

Test signed orientation before compiling. Moving the split changes
root packing and the order of signed reductions. Compare exact
representatives at the carry input or justify a different bounded
normalization. Price the added middle work. Replacing groups of
four with pairs at four stride-16 ports could cost 16 extra shared
instructions per warp, 720,896 per square. Two resident 512-thread
blocks on a T4 would need at most 64 registers per thread, below the
current 80 in the 256-thread middle. Device timing is still open.

Run `python -B gfn_family_wider.py` with the [offline environment](gfn_discovery_survival.md#reproduction-and-resources).
The initial single-thread M4 check took 0.78 CPU / 0.86 wall seconds
and 81,084,416 peak resident bytes. A repeat took 0.82 / 1.02 seconds
and 81,952,768 bytes. No GPU use.
