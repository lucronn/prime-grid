# Lane and bank checks for the direct column transpose

## Result · December 21, 2026

Both [column layouts](gfn_skip_bank.md) transfer all 8,192 words
to the same logical registers as the [wing layout](gfn_skip_wings_address.md)
in each direction. Every 128-byte shared transaction uses all 32
banks once. The vector layout removes 12 issued shared instructions
per warp and direction. Both layouts require the same number of
shared transactions. The vector arrangement increases the number
of 128-byte lines touched per wide image instruction from two to
four.

| Per cooperative square | Scalar | Vector |
|---|---:|---:|
| Shared column instructions issued | 2,883,584 | 1,802,240 |
| Shared 128-byte transactions | 2,883,584 | 2,883,584 |
| Image 32-byte sector requests | 11,534,336 | 11,534,336 |
| Narrow image 128-byte line requests | 2,883,584 | 2,883,584 |
| Wide image 128-byte line requests | 2,883,584 | 5,767,168 |
| Total image line requests | 5,767,168 | 8,650,752 |

Count distinct aligned regions per instruction per warp and sum
those counts, including repeated requests. Each direction has
22 blocks × 128 tiles × 16 warps. The inverse includes one held
tile and 127 regular tiles. These counts cover column data.
[Root traffic](gfn_skip_stripe.md) has separate addressing and
broadcast behavior. The counts give no estimate of cache misses,
memory latency or elapsed savings.

## Bit-level equivalence

Write h for lane bit 4, c for its low nibble, and t for bits
4–7 of the original outer lane after exchanging bits 4 and 8.
For each outer register d the [old transfer oracle](gfn_skip_wings_address.py)
gives inner logical lane 16(16h+d)+c. Its inner register is
t XOR m, where m is 4(d mod 4) XOR 8h forward or 8(d mod 2)
inverse. The forward pass writes the outer side, the inverse
writes the inner side.

* **Scalar.** In word units the low four bits are c, bit 4 is
  h XOR (d mod 2), bits 5–8 are t XOR m, bits 9–11 are
  floor(d/2), and bit 12 is h. Both helpers generate this
  representation. The inner helper adds 32 times the register
  to a single base. The low five bits visit every bank once
  across a warp at fixed register.
* **Vector.** In units of four words the address is
  1024h + 64t + 16 floor(d/4) + c. Component d mod 4
  chooses the word. In the inner helper, applying m again
  recovers t. The inner physical lane swaps bits 3 and 5
  with respect to its logical lane. Thus its low three bits
  span eight columns while the two low bits of d span four
  components. Together they reach every bank. On the outer
  side a 16-byte access per lane splits into four groups of
  eight lanes. Each group uses all four components of eight
  vectors with consecutive low three column bits.

For each direction and layout the stores and loads separately
cover all 8,192 words exactly once. In each case 7,680 words
cross warp boundaries. The transpose requires its block
barrier. On the wide side the vector warp reaches four rows
of eight words apiece, versus two rows of 16 for scalar.
The [narrow row map](gfn_skip_weave_map.md) preserves the
two 16-word groups on that side in both layouts. Both halves
of each 32-column tile gave four aligned sectors per request.

## Source and native checks

The [checker](gfn_skip_bank_map.py) extracts the actual address
helpers, lane expressions and per-register lvalues from the
staged C++ headers. It replaces data operations with offset
recording and compiles them with Clang C++20 and UBSan. The
old slot permutation provides independent sender and receiver
tags. Check all 512 lanes, both directions, alignment, all
shared requests, the two image ports and the orientation at
each register. The following mutations count wrong word
positions across both directions.

| Mutation | Scalar | Vector |
|---|---:|---:|
| Use opposite direction's mask | 12,288 | 12,288 |
| Toggle outer bank bit 4 | 16,384 | — |
| Omit inner lane exchange | — | 8,192 |
| Exchange adjacent vector components | — | 16,384 |

The two sm_75 listings agreed on both multipliers for all
six compiled cases below. The native check traces the
register dependencies of each STS and LDS address back
to the hardware thread index, then evaluates the contributing
integer instructions, address scaling and immediate byte
offsets. For each side match the multiset of full 512-lane
address vectors and widths to the emitted C++ expressions,
allowing instruction reordering. Check one block barrier
between the final write and first read. Scalar uses 16 stores
and 16 loads. Vector uses four 128-bit outer instructions
and 16 scalar inner instructions.

Each binary contributes one held inverse, two consecutive
forward passes and two consecutive regular inverse passes.
Across all 12 kernels this matched 1,680 instruction address
vectors, 860,160 lane starts and 983,040 scalar word accesses.
This check concerns addresses. The full-pitch replay covers
the data computations and synchronization histories.

Run from the project with staged native directories under
`ROOT` using the single-thread Python 3.12 environment.

~~~sh
python -B gfn_skip_bank_map.py ROOT/packed_one ROOT/wide_one ROOT/joined_one ROOT/add_one ROOT/quad_one ROOT/packed_four
~~~

The M4 run including the host compiler used 0.62 CPU seconds,
0.81 elapsed and 71,516,160 bytes peak RSS. Preliminary
extractions and address checks were additional.
