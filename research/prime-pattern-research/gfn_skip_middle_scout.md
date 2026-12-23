# Shared data addresses and signed folds in the middle square

## Result · December 21, 2026

The [selected middle](gfn_skip_direct.py) uses four input bases,
two output bases and a rounded high product with constant four.
It keeps the original two-high-word Montgomery finish. The
[native replay](gfn_skip_middle_scout_counts.py) counts **63,893,504**
warp instruction visits, saving 2,998,272 (4.48227%) relative to
the [inverse permutation](gfn_skip_weave_counts.md). This component
alone would save 1.92008% of its 156,153,352-visit internal step.
The [integrated comparison](gfn_skip_direct.md) also charges the
changed carry. No GPU throughput or discovery credit follows from
these static counts.

## Three local transformations

The [layout generator and checks](gfn_skip_middle_scout.py) use
the same input and output words, root tables and row permutations.

**Address groups.** The global input index is
`pos + 256*(i XOR m)`, where `m = 4*(row & 3)`. Write i = b+j,
with b a multiple of four and j in 0…3. Since the low two mask bits
are zero, `i XOR m = (b XOR m) + j`. Compute one pointer at
`pos + 256*(b XOR m)` per group, then use four constant offsets.
The output mask `8*(row & 1)` permits groups of eight. Each group
starts at a multiple of its width within the 16-element row.
The exhaustive check covered all 16,384 row, direction and digit
choices. The lane permutation covers 256 distinct low offsets,
giving 4,194,304 accesses per field. Dropping the lowest live
mask bit damaged 8,192 digit choices.

Before grouping, the compiler generated 13 input and 9 output
pointer calculations. The checker tracks native base definitions
through register reuse. The selected version has four loads per
input base and eight stores per output base, with byte displacements
from zero in steps of 1,024. The address-only control saves 48 sites
per path × 45,056 warps = 2,162,688 visits. The number of data
requests stays fixed.

**Half fold.** Let R = 2³² and K = R/4. Exact integer division gives

\[
\left\lfloor\frac{x+2^{29}}{2^{30}}\right\rfloor
=\left\lfloor\frac{4x+2^{31}}{2^{32}}\right\rfloor.
\]

Both expressions subtract the same multiple of q, including negative
ties. The [signed schedule](gfn_skip_layers.md#signed-range-certificate)
bounds the old inputs and raw outputs below 3K/2 in magnitude. The
new numerator fits in a signed 64-bit word for any signed 32-bit x.
The original code emitted a bias add, arithmetic shift and low
multiply-add. With shared addresses, the constant-four version saves
14 visits per S warp and 24 per T warp after scheduling. This
accounts for the remaining 835,584 visits. S uses the six fields
with terminal division, T the five ordinary fields.

**Combined finish.** For the signed 64-bit accumulator v, take
c as the signed low word of v(2−q). Every field has q ≡ 1 modulo
2¹⁹, so q(2−q) = 1−(q−1)² ≡ 1 modulo R. The two low words of v and
cq coincide. Subtracting cq generates no low-word borrow, giving

\[
\lfloor v/R\rfloor-\lfloor cq/R\rfloor=(v+c(-q))/R.
\]

The table already holds −q. A wrap-defined variant uses unsigned
64-bit addition and reinterprets the high word as signed. Placing
the sign on c before signed narrowing changes the representative
at c = −2³¹. All 44 targeted midpoint controls exposed the error.

With maximum folded input X and adjusted wrapped input Z, the
absolute accumulator at row k is bounded by
`(k+1) X² + (7−k) X Z`. Its corrected magnitude adds at most
`2³¹ q`. The field-wise maxima were as follows.

| Quantity | Upper bound |
| --- | ---: |
| Input magnitude | 1,408,639,919 |
| Half-folded input | 566,755,329 |
| Wrapped input | 624,629,280 |
| Octet accumulator | 2,799,295,414,575,930,081 |
| Corrected accumulator | 5,169,314,720,627,137,249 |
| Raw signed result | 1,203,574,873 |

The corrected bound is below 2⁶³. Unsigned addition also matches
the high-word result modulo R for arbitrary 64-bit accumulator bits,
including 66 tested word-boundary cases. The earlier octet products
still rely on their signed input bounds.

## Native comparison

The checker compares both sm_75 textual listings and locates the
instruction bytes in each cubin. It follows the uniform field branch
through EXIT, verifies the correction load only on S and cross-checks
each length by subtracting skipped PCs. Each field contributes 4,096
warp traversals. The encoded issue distances and nonempty dependency
masks describe the static schedule. Other warps, runtime dependencies
and memory latency determine elapsed rates.

| Shift-one middle | S / T visits per warp | Total visits | Distance sum | Wait masks | Registers |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 1,501 / 1,465 | 66,891,776 | 136,318,976 | 2,908,160 | 80 |
| Both arithmetic changes, original addresses | 1,500 / 1,464 | 66,846,720 | 139,845,632 | 3,133,440 | 76 |
| Shared addresses only | 1,453 / 1,417 | 64,729,088 | 130,551,808 | 2,277,376 | 80 |
| Shared, combined finish only | 1,447 / 1,407 | 64,376,832 | 138,330,112 | 2,502,656 | 80 |
| Shared, both arithmetic changes | 1,452 / 1,417 | 64,704,512 | 139,616,256 | 2,727,936 | 76 |
| Shared, both with runtime four | 1,459 / 1,429 | 65,122,304 | 138,076,160 | 2,772,992 | 76 |
| **Shared, constant-four half fold only** | **1,439 / 1,393** | **63,893,504** | **131,284,992** | **2,187,264** | **80** |

All use 17,408 shared bytes and 256 threads per block, three blocks
per SM, with zero stack, spill and local traffic. Each S path issues
57 loads of 588 logical bytes per lane and each T path 56 loads of
580 bytes. IMAD.WIDE visits per warp decrease from 102 to 86 on
the selected layout. The encoded distance drops 3.69280% against
the original. Address-only has the lowest distance sum. The selected
one minimizes visits and nonempty wait masks.

Both selected builds at shifts one and four gave the same counts.
The field test at PC 574 drives the branch at 832. The T path
uses 833–849 and skips to 913. The S path uses 850–912. Each
warp executes through the exit at 1,455.

Combining nominal instruction savings would overstate the effect.
In the first pilot, all sixteen Montgomery corrections lower to
IMAD.HI with a register-pair addend, but T PCs 844–873 expand
rounded high products into address arithmetic and sign shifts.
The compiler also changes instructions in other parts of the kernel.
Since −q ≡ 7 modulo eight, `nq & 4` is exactly four. Substituting
that runtime factor for the two rounders increased visits further.
The separate controls therefore select only the constant-four fold
and shared addresses.

## Checks and reproduction

The arithmetic replay passed 11,462 fold checks and 11,605
Montgomery finishes, including random signed values and exact
thresholds. Clang with undefined-behavior checks compared the original
generated octet bodies against five changed versions in both signs
across eleven fields. All 901,120 signed outputs agreed.

Use the [offline environment](gfn_skip_divide8_native.md#reproduction)
with the compiled folders. The counter accepts one or more folders.

```sh
python -B gfn_skip_middle_scout.py --host woven/inverse_one
python -B gfn_skip_middle_scout_counts.py woven/inverse_one piloted/linear_one tried/{signed,joined,fold,address}_one
python -B gfn_skip_middle_scout_counts.py tested/{constant,runtime,finish}_one
python -B gfn_skip_middle_scout_counts.py tested/constant_{one,four}
```

| Single-thread M4 replay | User s | System s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: | ---: |
| Arithmetic, addresses and generated C++ | 1.43 | 0.35 | 2.15 | 74,530,816 |
| Original, pilot and four trials | 1.22 | 0.12 | 1.38 | 86,769,664 |
| Three final shift-one variants | 1.22 | 0.15 | 1.47 | 86,523,904 |
| Selected shifts one and four | 1.48 | 0.20 | 2.07 | 84,787,200 |

Development checks and exploratory listing inspections are additional.
