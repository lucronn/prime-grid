# Four adjacent digits per output lane in the generalized Fermat carry

## Protocol · December 21, 2026

The [byte trial](gfn_byte_carry.md) returned both 16-bit chunks
of each field to the digit's thread. Leave them with the field
owner instead. Four neighboring threads jointly own four adjacent
digits. Each holds one of four fields across all four digits.
Only the last quotient of each quartet crosses a thread boundary.
Keep the scalar lift, projections, parity and input field order.
Transpose the twelve scalar inputs once into the byte layout.
Compare broadcasting the 64-bit scalar correction against folding
it into the spare three bytes of the lift word by splitting each
of the other eleven weights at bit 16. Preserve exact integer
rounding and both multiplier plans.

Before device work, require the following.

* Prove the 24-bit residual bound on the complete admitted strip
  for guarded coefficients and the original centered lift. Check
  the two benchmark inputs and strip ends, both multipliers, edge
  words, original quotient parity, wrap and repeated powers against
  direct integers. Reject wrong signs, omitted predecessor, omitted
  split term and misplaced fields. Obtain an independent replay.
* Check every launch position including the last partial block
  at length 2^21. Compare 252 outputs from 256 threads with the
  original 254. Price 32-byte field requests per warp instruction
  and shared transpose traffic. Include padding and both phases of
  the predecessor exchange. Examine sensitivity to vector store
  alignment, synchronization and table loads.
* Keep the prior 16 byte MACs per integer unit and two units per
  wide MAD. Charge shared traffic at 128 bytes per 64 units. Apply
  the 10% local gate to the affected region with the same costs on
  both sides. Include the original scalar dot product's ability
  to fold a common correction once. Require matched complete device
  transitions before changing any campaign estimate. Keep all
  checks local and single-threaded.

## One spare word suffices

Let x be the first eleven centered lift weights, h the signed
twelfth weight and s the original integral rounding correction.
For \(A_j=[aM_j/B]\) and the original signed 54-bit fractional
projections \(F_j\), the target quotient before reduction is
\(\sum x_j A_j + h A_{11} + s\). Put
\[
 x_j=l_j+2^{16}u_j,\quad 0\le l_j<2^{16},\qquad
 d_j=[F_j/2^{38}],\qquad s'=s-\sum u_jd_j .
\]
Use arithmetic right shifts, including on negative words. The
top byte of the last word encodes signed h. Its low three bytes
encode signed s' in two's complement. The original scalar parity
calculation still uses s. Use these byte multipliers for the
first eleven columns and the last word respectively.

\[
 (A_j,256A_j,2^{16}A_j+d_j,256(2^{16}A_j+d_j)),
 \qquad (1,256,65536,A_{11}).
\]

The new dot equals the old one by expansion. Only two low
bytes of the final word are unsigned. Use XOR 0x00008080
and adjust the preloaded bias accordingly. The original
[accumulator bounds](gfn_byte_carry.md) cover this version.

The sum of the absolute upper halves is bounded by
\(\sum\lceil\lfloor q_j/2\rfloor/65536\rceil\). Their
coefficient rounding contributes at most half that bound.
The lower halves and h together contribute at most
\((11\cdot65535+6)(1/2+2^{-54})\). Under the existing
[guard](gfn_dither.md), the incoming slope has magnitude
below 45,700 including projection error. With two units
for the draw and floor this gives **455,787** as a safe
absolute bound. The low 24 bits of s' suffice even when
intermediate products are accumulated modulo \(2^{32}\).

The [host replay](gfn_byte_quad.py) passed 2,816 edge
congruences, 67,584 output words, parity, both signs of the
wrap and repeated powers at four D values with both multipliers.
It detected incorrect residual sign, deleted adjustment,
wrong field lane, missing predecessor and wrong wrap. Peak
absolute residuals were 142,760 on edges and 115,329 on
trajectories. A separate unbounded implementation at the
packed points tested 6,416 genuine lifts and 70,576 field
congruences, reaching 161,858. Omitting the adjustment changed
6,384 integers and 3,179 parities.

## Layout and costs

Present the twelve words from each digit to the existing
three input transposes. After the matrix operations lane
\(4g+t\) owns both chunks of fields \(4k+t\) on all four
adjacent digits \(4g+s\), where \(0\le s,t<4\) and
\(0\le k<3\). Suppress the dummy field's global stores.
A lane needs only the last digits of the previous quartet,
available from lane minus four through shared memory. The
other three predecessors are local. Four left halo lanes
give a vector-aligned output, with eight outputs in the
final block. Each real field uses an aligned store of four
words. The warp spans eight such vectors for that field.
The scalar slope and quotient parity exchanges still apply.

| Affected operations per launched digit | Original | Broadcast | Packed |
| --- | ---: | ---: | ---: |
| Dot arithmetic, input XOR and assembly | 264 | 204 | 204 |
| Input transposes | 0 | 48 | 48 |
| Field predecessor movement | 44 | 12 | 12 |
| Correction | 2 | 40 | 24 |
| Padded quotient and emit | 0 | 11 | 11 |
| Total | 310 | 315 | 299 |

The scalar common product can be subtracted from s once.
The broadcast uses eight shuffles at two units each and
twelve wide additions. Packing uses eleven shifts and
multiply-adds plus two packing instructions. Dummy-lane
work includes two Montgomery reductions, two wide products
and one canonicalization. This is optimistic about registers,
bias and matrix loads, field-specific constants, barriers,
sign handling and halo overhead on the other scalar stages.
The three input transposes also supply the weights for emit
after undoing the byte bias or preserving pre-XOR words.

The [full-width schedule count](gfn_rotated_carry.md)
gives 6,545,704 field sectors with 252 outputs per block
and 5,860,448 with 248. A separate computation agreed.
The latter needs 8,457 blocks. At 252, 8,323 blocks
against the original 8,257 reduce the affected arithmetic
and shared work by 2.7774% with packing. Broadcast costs
2.4251% more. Even adding two units per row for original
row initialization while allowing free bias loads for the
new method gives 9.2199% savings with packing. Neither
clears the 10% threshold. The scalar lane rotation removes
more total sector requests than either quartet layout.
No discovery budget change.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_byte_quad.py
~~~

The run took 1.36 CPU / 1.53 wall seconds on one M4 thread,
peak RSS 68,501,504 bytes. The original byte regression
reproduced every result in .93 CPU seconds. Independent
packed-correction checks took .34 CPU seconds. No device
work for this method.
