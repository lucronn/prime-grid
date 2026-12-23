# Native T4 cost of wrapping generalized Fermat arithmetic

## Protocol before the physical replay and compilation · December 21, 2026

The [logical square](gfn_discovery_torus.md) predicts a
1.603499% reduction against the compiled transform role count
if the correction is folded into both additions. The arithmetic
model also predicts 440 more high products per thread across
the two columns and middle. Test the actual layout and compile
the complete parity payload including carry at both multipliers.

* Keep the pinned [parity trial](gfn_discovery_parity_native.md)
  as control. Require identical source files except the generated
  transform header, the same field plan, draw policy and 142-epoch
  schedule, unchanged bank size, same NVCC options and same
  launch sizes. Verify the results under the physical shuffled
  host replay, signed endpoints, parity, restarts and both wraps.
* Use one low-priority core. Compile offline for sm_75 in a
  temporary one-core guest with 1 GiB memory. Check both
  disassemblies, local memory, spills, resource use, occupancy
  and instruction counts. Inspect whether the correction feeds
  both additions. Compare the actual role sums, issue spacing
  and dependency wait sites, including the busiest block and
  separate exit at slice lengths 32 and 33.
* Prefer a hardware trial only if counts and dependency pricing
  support a material gain across the integrated square. Retain
  all adverse results. Give elapsed credit only for measured
  independent gains at matched total cost and discovery odds.
  Use the previously checked [candidate pools and price gates](gfn_discovery_match.md).

## Lowering controls before additional builds

The first wrapping build expands signed products into
unsigned highs, sign shifts and additional integer operations.
The 128 plain corrections also appear to have separate adds.
Test two precise changes before pricing the design. Force
the low multiply-add of the encoder to be a single PTX
operation. Then also expose two separate three-input sums
with distinct two-input partials, so neither needs to use a
common corrected plain word. Preserve the exact modular
operations, wrap constants and permutations. Compare both
forms to the original result and control with identical
compiler settings. Check equivalence in the physical host
path and inspect the assembled operands.

## Sign control before the final compile

The explicit low multiply-add still produced 64 / 72 / 140
unsigned high instructions in standalone forward, inverse
and middle. The split sums reduced additions while retaining
that high count. Test storing the negated low limb and
subtracting the rounded high product in the encoder. This
gives the opposite half-tie choice within the same bound B.
For deep constants reverse the residual sign before
reconstruction as well. Retain separate two-input partials.
Require the field and full physical checks again, compare the
native paths and retain the first three arms.

## Decode boundary control

The subtraction trial preserved all three unsigned high
counts. They track the number of decoded inputs passed on
to a second high product. Test whether the compiler forwards
a widened intermediate. At each decoder return the exact
same 32 bits through an inline PTX move, keeping the split
sums and original signed low limbs. Include the 16 octet
input decodes. Require the same physical replay and price
all compiler effects including the extra register moves.

## Physical implementation

The [layout generator](gfn_discovery_torus_layout.py) fills
two free slots in the existing 2,831,232-byte bank with the
unit and first forward root. The final inverse uses the
ordinary signed fourth root. Shallow layers reuse the twinned
planes. At depth 17 the forward, octet wrap and inverse
planes still occupy one word each per thread. The wrap
root goes through the existing signed decoder.

For the inverse at local depth 2 the receiving lane corrects
registers 0, 3, 4, 7, 8, 11, 12 and 15. At local depth zero
of the four-layer runs it corrects registers 0 to 3 and
12 to 15. The predecessor puts the sum on opposite sides
in consecutive groups. This fixes the signed contribution of
the correction before the weighted difference. The global
last join instead decodes each output once, using \(b-a\)
with the forward fourth root because \(w^{-1}=-w\).

The subtraction variant stores \(-u\) and uses
\(yt-[-yu/R]\) in place of \(yt+[yu/R]\). They differ by
one exactly at a half tie. This preserves the absolute
rounding bound. At the deep root use the opposite residual
since the revised encoder applied to \(-v\) yields the
negative of the original result at v. The narrow variant
returns the original decoded signed word through a PTX
32-bit move before any further multiplication. Its mathematical
map agrees with the ordinary split-sum version.

## Compiler results

The [fusion check](gfn_discovery_torus_fusion.py) traces
each correction's low product, rounded high, and the signs
and operands of the two output additions. It also recognizes
the unit limb and q in the same physical bank, distinguishing
the two deep root expansions. The reference compiles to zero
correction chains of this type. Counts cover one standalone
forward, inverse and middle warp path through the exit.

| Build | Forward | Inverse | Middle | Fused corrections | Signed / unsigned high |
| --- | ---: | ---: | ---: | ---: | ---: |
| Signed control | 638 | 657 | 1,422 | — | 315 / 0 |
| Wrapping | 966 | 1,004 | 2,323 | 0 of 128 | 471 / 276 |
| Explicit low multiply-add | 966 | 1,004 | 2,323 | 0 of 128 | 471 / 276 |
| Explicit partial sums | 942 | 976 | 2,271 | 128 of 128 | 471 / 276 |
| Subtract rounded high | 942 | 976 | 2,273 | 128 of 128 | 471 / 276 |
| Decode to 32 bits | 656 | 657 | 1,389 | 128 of 128 | 755 / 0 |

The explicit sums saved 104 visits. Extra negations cost
24 of the available 128. In the four expanded builds each
unsigned high of y and t, where y was a decoded word, used
two additional products \((y\gg31)t\) and \((t\gg31)y\)
and an addition for sign restoration. Their supporting code
accounted for 1,227 distinct sites including 399 shifts.
The explicit decode eliminated all 276 such expansions.
Pairs of adjacent high and multiply instructions rose from
173 to 429 in the final version. All but one of these final
pairs have encoded issue spacing four. One inverse pair
using the first result in the second multiplication has six.

All six builds had eight kernels, zero stack and spills and
matching native disassemblies. Their scheduler fields were
checked directly against the corresponding binary. The
final cooperative kernel uses 64 registers with one block
per multiprocessor. The two columns use 64 each with two
blocks. The middle uses 80 with three blocks.

## Complete slices and decision

The [native cost replay](gfn_discovery_torus_native.py) includes the
142-epoch dispatch, both multipliers, the standalone boundary
and the final carry. Each triplet below counts instruction visits,
encoded issue spacing and instructions with nonempty wait masks.
A mask may impose zero delay. Other warps can hide issue spacing.

| Warp path | Control | 32-bit decode |
| --- | ---: | ---: |
| Cooperative forward | 650 / 1,378 / 36 | 669 / 1,602 / 34 |
| Cooperative inverse | 672 / 1,399 / 39 | 670 / 1,566 / 34 |
| Middle | 1,422 / 2,908 / 67 | 1,389 / 3,324 / 71 |

For the cooperative sum at 33 steps the ordinary and explicit
low multiply-add versions each increased visits by 46.580929%.
Partial sums increased visits by 43.479548% and subtraction by
43.538623%. Only the 32-bit decode reduced visits. Positive
entries below mean fewer units than the control.

| 32-bit decode | Visits saved | Spacing saved | Wait sites saved |
| --- | ---: | ---: | ---: |
| 32 steps, sum | 0.471690% | −10.925601% | 1.707806% |
| 32 steps, peak | 1.005404% | −10.537854% | 3.255467% |
| 33 steps, sum | 0.471709% | −10.926153% | 1.709380% |
| 33 steps, peak | 1.005908% | −10.538032% | 3.258328% |

An independent enumeration of both multipliers recovered these
33-step totals directly from the dispatch and native paths.

| Model | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Control sum | 5,033,723,572 | 10,694,708,084 | 253,037,671 |
| Decode sum | 5,009,979,060 | 11,863,228,276 | 248,712,295 |
| Control peak | 5,289,860,276 | 11,186,687,092 | 265,496,679 |
| Decode peak | 5,236,649,140 | 12,365,543,796 | 256,845,927 |

The signed high-product counts are 72 / 72 / 171 versus
176 / 184 / 395 in forward, inverse and middle. The standalone
and two cooperative column paths agree. Carry counts agree
between builds. Charging an extra
\(23,744,512/(33\cdot45,056\cdot440)=0.036294766\)
visits per high product erases the entire summed advantage.
This sensitivity and the increased spacing make this a poor
standalone prospect. Keep explicit narrowing as a compiler
technique. Credit zero elapsed improvement. The separate
[matched device experiment](gfn_discovery_match.md) used the
original parity arithmetic.

## Reproduction and resources

Use the [offline host environment](gfn_discovery_survival.md#reproduction-and-resources)
and an empty TRIALS directory. Run the layout replay with MODE
set successively to wrapping, mad, sums, subtract and narrow.
The fourth command runs in the same [Debian ARM64 guest](gfn_discovery_parity_native.md#reproduction-and-decision)
with one core, 1 GiB memory, g++-13 13.3.0 and NVCC 13.0.88
from CUDA 13.0.2. Copy gfn_direct_sass.py, gfn_discovery_parity_native.py
and gfn_discovery_torus_native.py with the staged directory.
Return the builds to the host for both audits.

~~~text
gfn_discovery_torus.py
gfn_discovery_torus_layout.py --mode MODE
gfn_discovery_torus_native.py stage TRIALS
gfn_discovery_torus_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
gfn_discovery_torus_native.py audit TRIALS
gfn_discovery_torus_fusion.py TRIALS/{control,wrapping,mad,sums,subtract,narrow}/parity
~~~

Each 18-file payload passed its manifest check. The binary
comparison normalizes twelve instances of one build-specific
internal symbol tag. The control reproduced the archived digest.
Both disassembly audits used the actual module bytes. The six
guest builds used 19.655 CPU seconds with peak RSS 352,616 KiB.
The guest was deleted after extraction. Final low-priority M4
runs used the following resources.

| Run | CPU s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Opposite half ties | 5.28 | 5.52 | 154,304,512 |
| Wrapping | 12.99 | 13.47 | 351,322,112 |
| Explicit low multiply-add | 12.98 | 13.37 | 345,980,928 |
| Partial sums | 12.96 | 13.56 | 350,797,824 |
| Subtract rounded high | 13.09 | 13.50 | 351,813,632 |
| 32-bit decode | 13.26 | 13.75 | 350,797,824 |
| Native cost audit | 1.49 | 1.56 | 104,792,064 |
| Independent fusion audit | 0.37 | 0.41 | 47,022,080 |

The logical replay covered 99,712 words and 32,768 small
outputs per encoder, 23,068,672 full-size words and 22 controls.
Each physical version passed all 142 epochs, 46,137,344 inverse
and carried words, five damaged transfers and both consecutive
squares. Nearest-only rounding missed 636,298 positions. Each
of the two parity restarts checked 25,165,824 words and rejected
three faults. Witness draws were 1212 and 1220.
