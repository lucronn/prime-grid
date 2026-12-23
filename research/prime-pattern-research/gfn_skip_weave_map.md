# Three address bases for both narrow column passes

## Result · December 21, 2026

Both [generated layouts](gfn_skip_weave.py) attain the three-base
minimum for a common permutation of the 512 scratch rows. The
[independent address check](gfn_skip_weave_map.py) compared every
instruction in all 16 warps and both halves of a 32-column plane.
Each signature
subtracts lane zero's address from every lane's address for one
memory instruction. Instructions using the same vector of lane bases
and different scalar offsets must have identical signatures.

| Layout | Store bases | Load bases | Distinct signatures | Narrow sectors per square |
| --- | ---: | ---: | ---: | ---: |
| Original | 4 | 2 | 6 | 11,539,968 |
| Inverse, bias 5 | 1 | 2 | 3 | 11,539,968 |
| Forward, bias 7 | 2 | 1 | 3 | 11,539,968 |

## Why three are necessary

Fix two lanes in a warp, one in each half, with the same column.
Take a register digit i and its mate j = i XOR 7. Let A and A′
be the physical addresses of the first lane at digits i and j.
Let B and B′ be the second lane's addresses for the high row
digits i XOR 5 and i XOR 2. The two original masks differ by 7,
so across these two registers the second lane exchanges its two
addresses between the inverse and forward.

The four lane differences are B−A, B′−A, B−A′ and B′−A′. Because
the row map is injective, B differs from B′ and A differs from A′.
The differences form two distinct translates of a two-element
set. Their union has at least three elements. Each base plus
instruction constant fixes the lane difference, so even counting
shared bases across both passes requires at least three. The
checker confirmed all eight digit pairs per warp. This argument
assumes fixed register-to-instruction assignments, both warp
halves participating, and offsets within one plane. Predication,
extra data shuffles and other addressing schemes have different
cost models.

## Construction

Write a logical row as `r = a + 32u`, where a is the low five
bits and `h = a >> 4`. Define `g(i) = i XOR (5 if i & 2 else 0)`.
The row map with bias b sends the high digit u to
`g(u) XOR (b*h)` and leaves a unchanged. The digit map is linear
over bits and preserves bit one. In particular g(5) = 5, g(2) = 7.
The two original high digits therefore become

~~~text
inverse    g(i) XOR ((5 XOR b)*h)
forward    g(i) XOR ((7 XOR b)*h)
~~~

One coefficient vanishes and the other equals two. The unsplit
side takes g(i) as its constant offset in units of 1,024 words.
The split side uses a base displacement `(i & 2) XOR (2*h)`
and an immediate `g(i) - (i & 2)` in the same units.

For bias 5, XOR the row with 160 when bits 4 and 6 differ. Bias 7
also XORs bit 6 when bit 4 is set. The first map is an involution.
The second has order four. Every port maps a logical row to its
physical location in the same direction. The wide inside offsets
still select the original register digit. The checker compared
each to the original decomposed wide address.

## Carry and bootstrap

The two narrow column traces each visit every word of the 16,384-word
plane exactly once. Carry lanes read and overwrite that same location
for each logical coordinate. The maps preserve row bits 8 and 4 used
by the root tables. Draw and parity indices retain the logical row.
The bootstrap takes the logical predecessor first, including the
row-zero wrap to 511, then maps its row. The 11 fields account for
11,264 predecessor reads, including 704 across carry groups.

Each column or carry instruction touches four aligned 32-byte
sectors per warp. Each plane contributes 2,048 sectors for each of
inverse store, carry load, carry store and forward load. Translating
by a slot, field or wide tile base preserves alignment. Across 128
tiles and 11 fields this gives 11,534,336 sector requests. The 32
bootstrap warps each request 16 sectors per field, adding 5,632.
These are scalar request counts. Cache behavior and execution time
require separate measurements.

| Damaged address expression | Changes, bias 5 | Changes, bias 7 |
| --- | ---: | ---: |
| Omit digit map on split side, per plane | 8,192 | 8,192 |
| Exchange half selectors on split side, per plane | 16,384 | 16,384 |
| Permute logical carry index, per plane | 8,192 | 12,288 |
| Omit bootstrap row map, per field | 512 | 768 |
| Permute before subtracting predecessor, per field | 56 | 56 |

Run `nice -n 19 python3 -B gfn_skip_weave_map.py`. One Python 3.12
process used 0.14 s user CPU, 0.02 s system CPU and 0.26 s elapsed.
Peak RSS was 19,660,800 bytes.
