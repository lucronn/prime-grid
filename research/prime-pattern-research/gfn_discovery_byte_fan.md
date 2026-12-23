# Reusing the first half of a tensor product on two prime-test outputs

## Protocol · December 23, 2026

The [five-sum exclusion](gfn_discovery_byte_five.md) is about
sharing complete dot products. Test an alternative where one
set of four **partial** sums supplies both branches. Each lane
keeps its partials in registers. Run two m8n8k16 instructions
for the common half with zero initial accumulators, two adding
the second half for the even output and two adding a different
second half to the original partials for the odd output. Use
unsigned input bytes, signed matrix bytes, and no interchange
of the raw sums. Six instructions and five decoder operations
per output could fit the [paired-port budget](gfn_discovery_byte_ports.md)
if the partials can be reused cheaply.

Pair consecutive physical rows. For the forward transform
use the even natural powers as the common half. Permit an
output sign only if it persists uniformly through a complete
square and disappears at multiplication. For the inverse
use the first four physical inputs as the common half. Use
i = rho⁴, i² = −1 modulo q, and small integer pairs (L,H)
representing each input coefficient times a byte place as
L+iH. The last inverse join should give u+v and −i(u−v).
The latter should then need just a swap of L and H and the
negative weight. Test both branches against generated K.
Use input offsets of 2q for the forward, and 2q or 3q for
the inverse. Require exact producer ranges and unchanged
forward parity. Measure actual positive and negative chunk
sums before considering any additional bias.

Require the construction for **all 64 fields**, including
both directions and every matrix entry. Independently test
warp lane placement, unsigned byte order, accumulator reuse,
coefficient ranges, two adjacent skipped forward stages and
the inverse output cap. Compare the generated K source on
complete 512 × 16 tiles. Verify row tags, signs and masks
through both sides of the transpose. Check aligned outer
four-word and inner two-word accesses by service group and
count global and root sectors, including the proposed inner
lane swap. Check that each signed output subtree is an
independent square in the following stages. Deliberately
damage partials, sign handling and addresses. Count loads,
shifts, live operands, different accumulator-copy scenarios,
and additive price against the existing K comparison. Report
the remaining hardware assumptions. The actual device build
and timing gate still applies to any campaign credit. Use
one low-priority host thread, offline, on public constants.
No new candidate outcomes, GPU use or Colab allocation.

### Native test after the host result

All 64 field panels passed the lane checks and the complete
plane replays at the two limiting primes preserved residues.
Use the existing local Clang 22 PTX frontend and cached CUDA
13.0.88 assembler in a temporary one-core, 1 GiB Debian guest.
Compare the two directions independently against the identical
generated scalar K in the same 512-thread standalone harness.
For each direction require 48 tensor instructions per warp
and verify reuse of live C operands. Charge each matrix site
as two integer units. Compare executable sites before exit,
extra high-product sites, loads, barriers, spills and maximum
registers. Inspect all memory widths, addresses and bank
groups. Include the cost of the two new producer shifts.
An isolated comparison that fails to beat K after these
charges rules out those particular generated bodies at that
price. A passing one justifies considering integration into
the resident schedule. Native instruction counts do not
measure runtime or an end-to-end campaign speedup.

### Predeclared follow-up after the first assembly

Move the outer and inner static strides into the instructions'
address offsets. In the first remaining scalar layer of the
forward transform the reversed case uses (b−wa,−b−wa). Swap
the two inputs, replace w by −w in that table entry and use
the ordinary split to get (b−wa,b+wa). Any change of rounding
at ties is a multiple of q. Test the additional sign on the
second subtree against K and through the whole square. In the
inverse negate w in the swapped entries so the difference
always has the same order. Count both passes again. Compare
the baseline in the same harness. All prior arithmetic, address
and resource checks still apply.

## Construction and bounds

The [generator](gfn_discovery_byte_fan.py) found a six-instruction
implementation for every field. It shares **unfinished** sums.
For a transform coefficient m and byte place j write z = m·256ʲ
mod q. The unit i is the fourth power of the same order-16
root as the column transform. Euclidean descent starting from
q and the smaller representative of ±i gives a verified pair
a²+b² = q with a+ib = 0 mod q. Define

    x = nearest(za/q)          y = nearest(−zb/q)
    L = z−ax+by                H = −bx−ay.

The vectors (a,b) and (−b,a) are orthogonal relations on
(1,i). Subtracting x and y copies leaves z ≡ L+iH mod q.
Before rounding this subtraction leaves zero, so each
coordinate has magnitude at most (a+|b|)/2 ≤ √(q/2).
Here that is less than 23,500. Each coordinate splits into
two signed bytes low + 256 high by reducing the low byte
to [−128,127]. This accommodates −128 even if negating
a coefficient changes the carry into its high byte.

For each four-lane group, let t be the lane index within
the group and s the output side. The forward common inputs
are physical positions 0,1,4,5 and the private ones are
2,3,6,7. They have natural powers 0,4,2,6 and 1,5,3,7
respectively. The inverse uses 0…3 and 4…7. For adjacent
rows 2t and 2t+1 use the even row on both halves. The
odd row needs the same common coefficients and negated
private coefficients, up to a single scale. The generator
checks the exact ratio at each position of both matrices.

One m8n8k16 operation with unsigned input and signed weight
bytes produces the low and high sums for L. Another does
this for H. Both start with zero C. Use these two register
pairs as C twice each, first adding the positive private
coefficients and then the negative ones. Each lane packs
two L and two H sums. Forward decode both as L+iH.
Inverse decode the second as H−iL = −i(L+iH). The two
packs, rounded high, low multiply-add and correction cost
five arithmetic operations for each result under the
single-price high-product convention.

Two signs matter on the forward side. Immediately after
decoding, branches i = 5 and 7 carry a minus sign relative
to K. Reversing the first remaining split by interchanging
inputs and negating the root adds another minus on the
second child for odd t. For physical row r, put i =
floor((r mod 32)/4). Flip the first sign if bit 1 of
both i and r is set. Every further column operation joins
positions in the same branch r mod 32. The middle transform
processes each physical row independently and is homogeneous
of degree two modulo q. The sign disappears there. For the
inverse, negating both the root and its quotient when
interchanging inputs preserves the product **before**
rounding. Exact half ties therefore agree.

### Unsigned producer words

In the carry output replace each constant cross by
cross − 2q·2³² modulo 2⁶⁴. The low word and hence the
correction are identical. The high word increases by 2q
which preserves parity, and |x| < q gives 0 < x+2q < 3q
< 2³². This changes a constant in each of the eleven
existing output rows. There is zero additional run-time
addition in that formula. Imports must also supply the
offset. In the inverse the two existing final addends
absorb the shift. Its loads and arithmetic are included
in the assembled inverse. Both offsets are multiples of
q, so the matrix products can start at zero.

Write R = 2³², K₀ = R/4, and use the [producer bounds](gfn_discovery_byte_offset.md)
with pad = max(q−K₀,2(K₀−q),ceil(floor(q/2)/2)).
The inverse join has magnitude at most m = q+2 pad.
Use a shift of 2q in 53 fields and 3q in the eleven
with 5q < R. In the latter case m+3q = R, so strict
upper bounds matter. The fold lies below q+pad for
each possible high two-bit pattern. The product bound
is also strict as pad exceeds the rounded product
allowance. Thus the plain sum after subtracting q is
strictly below m. The weighted difference is bounded
by the rounded product allowance at input m, below m.
All encoded inputs fit unsigned 32 bits.

The exhaustive coefficient envelopes use 255 times the
larger of the positive and absolute negative sums of the
packed coefficients. For each subsequent multiplication
use the [rounded high bound](gfn_discovery_byte_ports.md).
The independent [warp replay](gfn_discovery_byte_fan_check.py)
also constructs endpoint vectors attaining each sign bound.

| Direction | Largest packed bound | After decode | At handoff | Least fieldwise slack |
| --- | ---: | ---: | ---: | ---: |
| Forward, two more skipped splits | 50,660,340 | 603,500,381 | 1,943,059,170 | 141,840,234 |
| Inverse | 54,819,900 | 602,770,154 | 602,770,154 | 172,197,941 |

Each direction passed 16,384 byte-coefficient identities
and 49,152 outputs across 768 tiles. Feeding the completed
first result into the second branch corrupted 19,712
outputs per direction. The [sanitized host replay](gfn_discovery_byte_fan.cpp)
matched generated K on 1,048,576 column outputs. The wrong
address switch broke 524,288 and omitting signs broke
196,608. Public d = 484 carry rows for both multipliers
gave 1,408 exactly shifted words with all 128 parity
decisions preserved. Inverse checks covered 4,718,592
producer words plus 17,360 boundary words including
488 tie cases.

At q = 1,103,626,241 and 810,024,961 each full 2²¹-value
square matched K modulo q. Respectively 29,467 and 166,550
final representatives differed as signed words. Restart,
export and exact redraw still need an integrated carry
check with the real eleven-field schedule.

## Addresses and traffic

On the outside take warp 8C+floor(l/2), lane 4g+t and
column c = 8C+g. For side s and v in 0…3, the branch
is j = 4(2t+s)+v forward and 4(t+4s)+v inverse. Put
L = floor(l/2), toggling bit 2 when forward and v ≥ 2.
The shared word is

    32 (32L + 16C + 8s + 2t + floor(v/2))
      + 4 (g XOR 2t) + 2 (v mod 2) + (l mod 2).

On the inside use j = 2 warp + bit₃(lane) and c =
(lane mod 8) + 8 bit₄(lane), exchanging the two lane
bits within K's warp. Its register index is l XOR 4v
forward and l XOR 8(v mod 2) inverse. This yields the
two inside bases per direction and two outside bases
forward or one inverse used by the [header](gfn_discovery_byte_fan.cuh).
The immediate offsets carry all remaining static strides.

The [actual address replay](gfn_discovery_byte_fan_map.py)
checked 8,192 matching tags each way. Dropping the odd
orientation corrupted 4,096 each way. At each shared
port all 256 service groups use each bank once. Each
global image port has 256 scalar warp requests of four
32-byte sectors. The outside shared access uses four
128-bit instructions per warp, the inside eight 64-bit
instructions. Both directions keep the block barrier.

The six coefficient words per lane take 768 B. Add 192 B
for neighboring roots, 8 B for the unit, 4 B for the
shift and 20 B for alignment. Two panels add 1,984 B per
field. For one 512-thread block in each direction the
standalone global Bank requests before cache reuse are

| Body | Outer table | Inner table | Uniform Bank | Total table sectors |
| --- | ---: | ---: | ---: | ---: |
| KF | 128 | 128 | 32 | 288 |
| MF | 496 | 128 | 32 | 656 |
| KI | 128 | 128 | 48 | 304 |
| MI | 512 | 128 | 16 | 656 |

The proposed outer totals include 384 coefficient sectors,
96 neighboring sectors, 16 for the unit and 16 more
for the inverse shift. The last two share a cache line.
Including 4,096 image sectors gives 4,688 versus 5,408,
**15.36% more requests**. Physical memory traffic depends
on caching and table placement.

## What the compiler actually emitted

The [matched build](gfn_discovery_byte_fan_native.py) uses
Clang 22, signed wide products plus the rounding constant in
both arms, CUDA 13.0.88 ptxas for sm_75, 512 threads and a
two-block launch bound. In the first wide-product build the
proposed bodies had 649 and 677 instruction sites. Hoisting
the addresses reduced these to 574 and 611. The final sign
rewrite brought them to 534 and 604. The [native audit](gfn_discovery_byte_fan_audit.py)
requires cuobjdump and nvdisasm to agree, counts all sites
before EXIT, and tracks the actual writes to each half of
each accumulator pair through its second use.

| Body | Registers | Sites | High products | IMMA | Unit high cost | Double high cost |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| KF | 64 | 612 | 72 | 0 | 612 | 684 |
| MF | 64 | 534 | 64 | 48 | 582 | 646 |
| KI | 61 | 665 | 72 | 0 | 665 | 737 |
| MI | 64 | 604 | 56 | 48 | 652 | 708 |

Each body used 32 KiB shared, one barrier and zero spill
or stack bytes. Both proposed bodies used zero warp shuffles.
All 16 zero-seeded register pairs per warp fed exactly two
private products. The last use overwrote its own C in
16 forward and 13 inverse cases. A diagnostic deliberately
clobbering either half before each nonzero C read in the
hoisted build failed all 128 times.

Pricing IMMA at two gives **1,234 vs 1,277** or **1,354
vs 1,421**, a 3.37% or 4.71% reduction in this two-pass
instruction model. The break-even prices per IMMA are
235/96 and 259/96. An additional 43 or 67 scalar units
per warp across the two passes would spend the margin.
The standalone result justifies testing table placement
and restart integration before a matched device timing.
The additional sector requests and the rest of the square
are outside this arithmetic comparison. No time reduction
credited to the campaign.

### Reproduction

Use the [offline environment](gfn_discovery_trits.md#validation-and-resources)
and an empty build directory. For the native build, use
the Linux CUDA tools with gfn_direct_sass.py alongside the
build script. Pass the PTX between machines as necessary
and return the cubin, log and both disassemblies to the
build directory for the final two checks.

~~~sh
nice -n 19 python -B gfn_discovery_byte_fan.py
nice -n 19 python -B gfn_discovery_byte_fan_native.py prepare BUILD --wide
nice -n 19 python -B gfn_discovery_byte_fan_native.py build BUILD --toolkit CUDA_ROOT
nice -n 19 python -B gfn_discovery_byte_fan_audit.py BUILD
nice -n 19 python -B gfn_discovery_byte_fan_map.py --native BUILD
~~~

Final SHA-256 digests in build order

~~~text
PTX    26ea34844fe486411d149e9e1f0c567f09a42c2b1d9347b235e4251ab07e8881
cubin  9172125cae43a9efeb9b2aeb913385e7266ecef7b85245fb44bb57cb8251a609
~~~

The final host, PTX, native audit and address checks used
4.99, 1.72, 0.05 and 1.77 M4 CPU seconds, at most
194,248,704 resident bytes. Earlier builds and probes add
work. The temporary one-core, 1 GiB Debian guest used
cached tools. The four final ptxas compile times summed
to 45.118 ms. The guest was shut down and deleted.
No Colab, GPU allocation or reserved labels.
