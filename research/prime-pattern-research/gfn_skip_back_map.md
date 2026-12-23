# Final inverse roots at the carry input

## Protocol · December 21, 2026

Check the physical map for moving both final inverse products
from regular pitched columns to the carry input. Preserve the
standalone and held products and use already weighted values
at bootstrap. Compile the old final join and original output
addresses of the [packed pipeline](gfn_skip_scale_edge.py)
on both timing bases. Require all eleven signed planes to match
at every position. Include the two narrow held fields with
their virtual lanes. Check signed edge cases, the raw difference
direction, the three-quarter cap and deliberate mapping faults.
One low-priority CPU and no device work.

## Result · December 21, 2026

The [independent map replay](gfn_skip_back_map.py) matched the
signed word at every position on both timing bases. The control
uses the actual final inverse call and store expressions of the
[original shared-edge sources](gfn_skip_scale_edge_rows.md).
A second path sends raw sums and differences through those same
stores, then evaluates the roots with signed 64-bit arithmetic
using only the physical coordinates.

| Per timing base | Signed matches |
| --- | ---: |
| Regular inverse, 127 tiles with 32-column pitch | 22,888,448 |
| Held inverse, last tile at full pitch | 180,224 |
| Bootstrap reads included in the held count | 11,264 |
| Total distinct words | 23,068,672 |

### Address calculation

Let \(l\) be the original column lane, \(u\) the result of
interchanging its bits 4 and 8, \(h=\lfloor u/256\rfloor\),
\(r\) the output register, t the tile and b the piece offset.
The generated stores scatter to

\[
 \operatorname{row}=\lfloor u/16\rfloor+32(r\mathbin{\mathrm{xor}}5h),
 \qquad \operatorname{col}=32t+b+(l\bmod16).
\]

XOR by 5h leaves register bit 3 intact. Output registers 0
through 7 therefore land in rows 0 through 255, and registers
8 through 15 land in rows 256 through 511. Row bit 4 equals h
and is constant on an aligned 16-row carry block. Every piece
offset is divisible by eight. The low three column bits agree
with the low three lane bits, including in the virtual lanes
used by held fields 4 and 5. Tagged stores verified that every
slot in each distinct 16,384-word layout was visited once.

For an original inverse pair a, b, form the unsigned word
sum a+b and difference **b−a**, then reinterpret the low
32 bits as signed. Select the final pair with index \(8h+i\).
Use \(i=\mathrm{col}\bmod8\) in the first six fields and i=0
in the last five. The latter still require the orientation h.
Apply the pair's first root to the lower rows, its second to
the upper rows, before any of the lift projections or parity
extraction. The [signed root bound](gfn_skip_divide8_native.md#physical-factors)
gives \(4|x|\le3q\), including when a raw word has magnitude
\(2^{31}\). Each tested signed result met that bound.

Only the regular inverse needs to emit raw words. The held
array supplies both the last tile and the preceding row's
last two digits at bootstrap. Those reads must bypass the
carry-side multiplication when the held inverse retains the
original weights. The held comparison independently recovers
the required input words. The controller still needs to enforce
the bypass. The standalone inverse retains its own weights.

### Controls and reproduction

Across both bases 176 wrong arm selections, 176 wrong
orientations, 176 reversed differences, 176 doubled roots
and 96 first-group degree changes altered the reference word.
The stress inputs included both signed 32-bit extrema, both
signs of 2,141,433,607, zero, ±1 and deterministic random
signed words. The raw add and subtraction use unsigned
arithmetic throughout.

Use the original packed_one and packed_four directories from
the [edge replay](gfn_skip_scale_edge_rows.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u \
  gfn_skip_back_map.py /tmp/gfn-front.h3g7pqfm/edgebuilt
~~~

Clang C++17 with undefined-behavior sanitizer on one
low-priority M4 thread used 1.24 CPU seconds, 1.61 elapsed
seconds and 122,781,696 bytes peak RSS including compilation.
This local identity moves a multiplication and changes root
traffic. Elapsed device savings remain unmeasured.
