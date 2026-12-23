# Eight simultaneous modular transforms at the column boundary

## Protocol · December 21, 2026

Try to move the first three forward and last three inverse levels of
the [outer columns](gfn_skip_wings.md) to signed byte tensor operations.
Share one matrix over eight independent offsets in a single square.
The alternative of drawing from eight jobs has to move at least the
same data. Keep the next two levels scalar. Use the [scaled inverse
root](gfn_skip_root_lift.md) and all eleven production fields.

* Expand each shifted coefficient in four signed bytes. Use a constant
  bias, recombine as two 16-bit chunks and reduce using one rounded
  high product. Prove the signed ranges for all words, for the two
  neighboring scalar levels, and at the carry interface. Test extreme
  inputs and random signed words against direct modular arithmetic.
* Emulate 32 lanes with two input words per lane, two accumulator
  outputs per instruction and no register exchange. Verify complete
  small negacyclic squares with the inherited depth-four orientation.
  Require independent checks and rejection of wrong biases, weights,
  byte packing, scales, orientation and transpose. Check all shared
  bank, logical address and sector requests for one physical block.
* Compare with cached native scalar builds. Charge 16 byte MACs per
  integer unit and report one- and two-unit high products. Include
  matrix loads, input packing, output reconstruction, shuffles and
  remaining scalar levels. Also test the optimistic case of distinct
  execution pipes with two issues per integer unit. Report exclusions.
  Retire a direct replacement that loses the additive comparison.
  Consider a hardware trial only if the resource model identifies a
  plausible net saving after addressing and staging costs.
* Recheck the conditional campaign prices and compare with actual
  device evidence before crediting any time savings. No GPU allocation
  for this host experiment.

## Sanity check

The [replay](gfn_discovery_tiles.py) matched all **90,112 coefficients**
of the 512 × 16 block on the eleven fields. An early address check
passed a broken upper-half permutation. Independent review located the
error and a new end-to-end block control reproduces it. The direct
substitution loses the additive work comparison. No measured improvement
in discovery time follows from the corrected result.

The [two archived T4 trials](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
used different code. Their offline replay passed both device and cost
gates. On 4,680 timed steps per arm at each point, the cooperative
implementation saved 15.4421% and 10.3804% against the faster paired
control at each slice. The matched campaign price for that trial fell
10.0442% nominally. Its price was 0.8081% above the earlier historical
benchmark. These differences use the schedules of that experiment.
The current estimate already includes the cooperative rates.

Replaying the [wider screening model](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
and the [bounded retry calculation](gfn_wave_grant_limit.md#result)
gave the following conditional budgets. The last column spreads every
charge over the number of initial jobs.

| Assumed relative density | Initial jobs | Modeled discovery and proof | T4-years | T4-days / job |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,562,424 | 50.008836% | 112,535.807783 | 26.308 |
| .99 | 1,578,221 | 50.008868% | 113,653.136004 | 26.303 |

Screening, restarts, proof, independent replay and audit are included.
The nominal budget is 0.150091% below the 112,704.968230 matched
schedule. The measured supply is 3,129,803 survivors to 46 bits out
of 3,600,000 products. Deeper survival, prime density, dependence,
failure rates and long-run throughput remain assumptions. The two rows
are scenarios. Neither gives a calibrated uncertainty interval or a
guarantee of priority.

## Exact byte reduction

Write q for one field, R = 2³², Q for the product of the fields,
n = 2²¹ and A = R⁵/((n/8)(Q/q)) in the field. Let w be the order-16
root from the same first quadratic nonresidue as the scalar table.
For rᵢ = w raised to 1 + 2 bitreverse₃(i), the forward entry at
(i,j) is rᵢʲ and the inverse entry at (j,i) is A/rᵢʲ. Summing
the eight geometric series gives GF = 8A I. The two adjacent scalar
splits use the ordinary forward roots. Depth four retains the
[parent swap](gfn_skip_wings_range.md#which-pairs-can-change)
needed by the next stage. A switched pair of child squares receives
the two opposite reciprocal scales, then joins as (w′(x−y), x+y)
using its local root w′. Depth three joins in ordinary order.

For row a expand each centered aⱼ·256ᵇ modulo q into four balanced
bytes. XOR each signed input with 0x00808080. The four signed bytes
now represent x−0x00808080. Initialize the low and third accumulators
with the centered low 16 bits and remaining high part of the centered
residue of 0x00808080 times the row sum. The other two start at zero.
The four signed dot results Y give the required residue as L+65536H,
where L = Y₀+256Y₁ and H = Y₂+256Y₃.

There are 32 products per accumulator. The high weight byte has
magnitude at most 34. The initial increments have magnitudes at most
32,768 and 8,421. Consequently each partial sum fits int32,
|L| ≤ 134,774,784 and |H| ≤ 36,184,293. With t the nearest integer
to 2⁴⁸/q and k = floor((Ht+2³¹)/R), the returned word is

    signed32((L + 65536 H − q k) mod R).

Use a signed 64-bit multiply and add for the rounded high product
and unsigned wrap for the low operations. The true magnitude is at
most |L| + q/2 + |H|·|2⁴⁸−qt|/R. Across all fields this is below
0.629065q. Two consecutive rounded splits then give at most
2,054,034,632, inside the existing depth-five bound field by field.
On return, the opposite depth-four orientations give the corrected
sum and difference at depth three a magnitude bound of 1,408,639,348.
The tile accepts any signed word. The inverse caps have normalized
sum 6.887186 rounded up, with weighted sum 7,939,661,897,314,817,610
below 2⁶³. The [scaled carry](gfn_skip_root_lift.md) still meets the
projection bound using its original wider caps.

## Layout and falsification

Lane 4g+t owns words t and t+4 of vector g, at each of four scalar
offsets and two groups of eight columns. Each 8 × 8 × 16 operation
consumes one input word and one weight word per lane. In the weight
operand that lane supplies bytes 4t through 4t+3 of column g. It
receives the adjacent pair of accumulator columns 2t and 2t+1.
Two input steps, two output halves and two limb pairs give eight
operations per 64 outputs. This layout removes the half-warp shuffles.

For branch j = 4i+v and column c the low bank bits are c XOR
8(i mod 2) XOR 16((floor(i/2) XOR v) mod 2). The high address bits
store the lower row, v, the high bit of i and the high bit of c.
The first version checked its own proposed forward mask against
itself. It missed the upper-half bit in the scalar consumer. The
correct mask is 4((j AND 3) XOR ((j >> 3) AND 2)), independently
recovered as eight times the depth-four parent swap plus four times
the depth-five swap. The inverse uses eight times the depth-five
swap. The cross-warp transpose still needs the block barrier.

* All 1,024 outer global requests used four sectors per warp. All
  1,024 shared requests used all 32 banks. The two directions
  covered 8,192 words each. Removing the bank mix damaged 512
  requests. Omitting the upper-half correction misrouted 4,096
  forward words while keeping all banks distinct.
* All 11,264 signed dot outputs and 176 length-32 and length-64
  squares matched direct arithmetic. The replay rejected 506
  perturbations of packing, weights, bias, scale, orientation and
  addresses. A separate scalar implementation checked all 704
  entries of GF, then 16,896 outputs including 5,632 compositions.
  An independent check of the first six levels matched 693 roots.
* The full block uses exact length-16 polynomial squares inside the
  two transposes. It compares against direct length-512 negacyclic
  squares, recomputing the scale from the other moduli. The missing
  upper bit damaged 7,680 of 8,192 outputs in the first field.
  This validates the host boundary with an exact interior substitute.
  A compiled, connected GPU trajectory would still need verification.

## Work comparison

The [24 native traces](gfn_discovery_tiles_price.md) use the same
input and inverse scale. The [newer carry](gfn_discovery_tiles_price.md#why-the-newer-carry-needs-a-separate-comparison)
changes those factors. The three replaced levels alone cost 20 or
23.5 units together, compared with 28 or 30 for the byte calculation
before constants. For the full five levels give the hybrid two
40-site forward splits, a 56-site and a 40-site inverse join and
32 high products within those four levels per 16 positions. Each
direction also needs eight matrix words, four bias words, one
reciprocal and six two-word scalar roots per lane. The packed model
uses three vector loads for matrix and bias and three for roots.
The other model uses twelve individual words and six root loads.
Both amortize constants over all sixteen positions. Both assume
free zero partners and sufficient registers.

| Cost of high product | Loads | Matched | Hybrid additive | Ideal overlap | Tensor work to hide to break even |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | Packed | 32.875 | 39.875 | 23.875 | 43.750% |
| 1 | Separate | 32.875 | 41.375 | 25.375 | 53.125% |
| 2 | Packed | 38.375 | 43.875 | 27.875 | 34.375% |
| 2 | Separate | 38.375 | 45.375 | 29.375 | 43.750% |

The ideal column takes the maximum of 16 tensor units, ordinary
work and half the issue count over the two complete passes.
It assumes enough independent warps to hide dependencies. The
comparison omits common transfers, address generation, register
moves, spills, barriers, scheduling effects and the rest of the
square. Retire direct additive substitution. Any revival needs a
compiled layout that can beat the overlap thresholds after these
costs. A [three-accumulator four-point construction](gfn_discovery_tiles_width.md)
saves a quarter of the raw byte products but still pads twelve
columns to sixteen. [Narrowing the fields](gfn_discovery_tiles_fields.md)
raises direct terminal products from 103,809,024 to 309,329,920
for the native 24-bit basis under the same product requirement.

## Reproduction

Use the [one-thread offline prefix](gfn_skip_wings_range.md)
with the following scripts. The receipt replay reads saved local
timings. The M4 runs used the following resources.

| Script | CPU s | Elapsed s | Peak RSS in bytes |
| --- | ---: | ---: | ---: |
| gfn_discovery_tiles.py | 2.14 | 2.23 | 78,217,216 |
| gfn_wave_late_signs.py | 5.91 | 6.32 | 94,011,392 |
| gfn_wave_grant_limit.py | 3.59 | 3.88 | 93,929,472 |
| [gfn_ring_sustained_replay.py with both receipts](gfn_ring_sustained.md#reproduction-and-checks) | 3.02 | 3.18 | 82,558,976 |

The tile passes including development and an intermediate stale
variable name used 6.38 CPU seconds. Independent arithmetic used
.29 CPU / .48 elapsed seconds, peak 18,907,136 bytes. Native trace
and field experiments have their own resource records. No new
accelerator, paid resource or target candidate was used.
