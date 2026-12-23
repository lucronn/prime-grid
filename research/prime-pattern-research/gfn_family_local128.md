# Keeping the carry in shared memory across 128 rows

The [native compiler check](gfn_family_local128_native.md#decision)
found register spills on all four paths. The smallest instruction
count was 33.69% above the baseline over a whole interval.

## Protocol before the integrated test · December 23, 2026

For the current eleven-field probable-prime test, move depths
7 and 8 of the signed transform to the middle. Test a 128 by
16,384 split with an eight-column group per block iteration.
Compare with [B](gfn_family_column_middle.md) on the same jobs
and the [earlier resident attempt](gfn_discovery_resident.md).
The older 512-row version lost on device. Here all eleven fields
of the 1,024 positions fit in 45,056 bytes, so the carry stage can
use one thread per digit without going to the extra global image.
The upper target is four avoided 88 MiB transfers per square.
Other accesses, especially twiddles, can erase the advantage.

First establish an address and arithmetic contract. Use the
same d = 484 composite, 2^21 positions, all eleven fields,
unchanged signed floor/round conventions, eight-term products,
parity and draw indices and both multipliers. Compare against
the existing host implementation at the word level. Require
explicit rejection of altered mapping, carry history, wrap sign
and root choices. Include a separate check of the row exchange
and strip boundaries. Do not touch the reserved outcomes.

Count sectors, synchronization, live shared buffers, useful
warps, predecessor cost, uneven strips and the middle transpose.
Target one resident block per T4 SM, at most 64 registers at
1,024 threads and at most 65,536 bytes shared. Reject any
incorrect mapping. If the middle forces another global image,
or the storage budget fails, look for a smaller exact alternative
before committing to a device test. Keep the same candidate
population, verification and proof costs. Compute price
sensitivities separately from any measured gain. Use a single
low-priority local thread for numerical replays. No Colab or
GPU time in this study. Require native resource evidence and
a paired device comparison before assigning a speedup.

## Result on the host

**The four 88 MiB intermediate image transfers can be removed.**
The [full replay](gfn_family_local128.cpp) used the actual
[shared-offset B middle](gfn_discovery_middle_reuse_chain.py)
as its materialized reference, with the 142-round exterior on
the first step. The 128-row alternative keeps K's inner arithmetic
with −q computed from q. They agreed word for word after and
before depth nine, across all 23,068,672 words each way on
both dense steps. Every local carry also matched the materialized
inverse, emission and next forward through depth nine on both
dense multipliers and on the two sparse draws 1212 and 1220.
Per boundary this checks 46,137,344 inverse and emitted words,
2,097,152 parity bits, 5,120 predecessor records and 262,144
outgoing records. Both the separate integer checks and the GMP
checkpoint and restart passed.

The first local run has four binary levels at fixed row modulo
eight, the second three levels per eight-word half. For prefix p
on entry to depth four, XOR the forward register index with
2(p mod 4) on read and the inverse index with 4(p mod 2) on
write. Keep the signed product's original rounding before changing
its sign at depth four. Direct checks matched 11,220 oriented
root pairs plus headers and the first level in all fields. The
wrong sign at exact half ties changed the answer by one modulus
in 74 depth-four and 1,188 depth-eight checks. A wrong index
changed all 81,920 sampled dense words. On multiplier three,
**all 127 distinct stale neighbor records escaped detection by
the emitted value at position zero**. On multiplier one all 127
were visible. Check the saved records themselves. Flipping a
slope bit, shifting a carry by its modulus and dropping either
wrap sign each changed the answer on both multipliers.

[Exterior address checks](gfn_family_local128_check.py) independently
cover the full input, eleven deliberate errors, and the two-column
predecessor read before the single grid barrier. Strip zero rotates
its source row after inversion and negates the seven-word record only
at global zero. The eight lanes on a row take their preceding value
from lane seven at the seam. The carry has 32 useful warps, the
exterior transforms 22. Eight strips have 52 groups and 32 have 51,
making the longest 1.5625% above the mean. Extra inverse work at
the strip boundaries is 80/16,384 = 0.48828125%.

[Middle address checks](gfn_family_local128_middle.py) verify
16,384 words each way, all 4,096 bank groups, warp scope and the
owner of each shared location when it is reused. Write a lane as
32w + 8u + t. At depths seven and eight each lane splits four
quartets. For distance d in 0 through 3, route child u XOR d to
lane L XOR 8d, register 4d+j. On inverse output swap the bits
of u, writing K(u) for the result. Pull register
4(floor(b/2) XOR K(d))+j from sibling b = u XOR d. This supplies
the inverse mask while keeping the register map bijective.
Swapping column bits 3,4 with 10,11 halves B's data line
touches to 1,441,792 for both directions combined with the same
5,767,168 sectors. These count warp requests before caching.

## Cost and decision

The [request replay](gfn_family_local128_cost.py) checks a
59,904-byte exterior with 45,056 bytes for the eleven fields,
3,584 for the edges and 11,264 for the roots. Pair the fields
in each two-column warp. Within a pair put the two sets of
eight consecutive root slots in separate halves of each
16-root line. Reverse the row index for the top half of each
depth-four through depth-six layer so the reflected index
uses the same low three bits. The last field occupies half
lines with no padding. This passes 2,871 half-warp root groups,
assuming aligned 64-bit reads. The middle needs **65,536 bytes**
of opt-in shared memory, with no spare space. At 1,024 threads
the register budget is 64 per thread. Neither occupancy nor
register allocation has been verified on the device.

| Requested MiB per interior step before caches | B | Local, four root reloads | Local, reuse |
| --- | ---: | ---: | ---: |
| Exterior data including predecessor | 538.218750 | 187.875 | 187.875 |
| Exterior roots | 0.368958 | 0.429688 | 0.429688 |
| Middle data | 176 | 176 | 176 |
| Middle roots | 57.75 | 90.75 | 82.5 |
| Total before spills | 772.337708 | 455.054688 | 446.804688 |

The base-512 root loads now span four children per warp and
each touches two sectors. The base-8,192 root pattern still
spans two adjacent indices. Budget a separate single and an
aligned pair at the two new levels in each direction. That
gives 66 sectors per warp or 60 if the compiler can reuse
four twin loads. The [B control](gfn_discovery_middle_reuse.md)
requests 42. Charge another 16 MiB per interval for reordering
draws and parity, using one 128-thread transpose per four rows
and 32 columns with a fence. This assumes aligned full-sector
accesses and 4 MiB for a copy of draws. Use 1,583 internal
boundaries for 1,584 middles. With equal endpoint work, these
requests fall **41.07% to 42.14%** before any spilling, grid
protocol traffic or changes to the standalones. This model
does not measure DRAM bytes or time.

Each middle thread processes 16 words. This corrects an
[earlier spill estimate](gfn_family_wide_signed.md). In W the
two scalar stores at PCs 0x1c80 and 0x2490 and two scalar loads
at 0x4010 and 0x5ac0 cost 16 bytes per thread on every path,
or **22 MiB** per square. W still loses on instructions and
encoded spacing. The local estimates tolerate a combined
230.58 to 236.58 local bytes per middle thread if exterior
spills are zero. The prior [compact B](gfn_discovery_middle_nine.md)
reported 104 store and 132 load bytes, enough to use almost
the whole allowance if issued once. The earlier compact K
deriving −q fitted 64 registers without spills. This motivates
using its arithmetic for the new replay.

Including a root preload fence, the exterior needs 8,272 block
fences, 90,352 warp fences and one grid fence. Its shared
lane requests before roots rise from 448.076 to 719.855 MiB.
The middle adds 24 warp shuffles per warp, or 1,081,344 per
square. Its 1,408 blocks take at least 36 waves over 40 SMs,
with eight blocks in the last wave. Both layouts have 90,112
warp arrivals at middle block barriers. The proposed single
block per SM gives no other block to cover a barrier. A 10%
reduction of the [nonmiddle budget](gfn_family_square_link.md)
would cover just 194 more middle instructions or 411 additional
encoded spacing units per warp. The older resident attempt
lost 61.96% on the T4 after a 28.81% request reduction.

**Next test:** compile the two middle variants for sm_75 with
the 64-register limit and measure real spills, shuffle routing
and issue spacing. Check both carry multipliers and both
standalone ends before a device comparison. Each 1% actual
saving on the 5.269105334318 ms eligible mixed rate would mean
857.75 to 869.55 conditional T4-years under the [current list
bounds](gfn_family_square_plain.md), before changes in other
fees. Credit zero so far. The reference remains 93,490.705158
conditional T4-years for 0.500089126765061 discovery and proof.

## Reproduction

Use the [single-thread environment](gfn_discovery_survival.md#reproduction-and-resources)
and run these separately on the M4 at low priority.

~~~sh
python -B gfn_family_local128_check.py
python -B gfn_family_local128_middle.py
python -B gfn_family_local128.py
python -B gfn_family_local128_cost.py
~~~

The [driver](gfn_family_local128.py) generates transient headers
and runs clang++ with UBSan. The final integrated run took 25.73
CPU seconds, 26.77 elapsed and 522,027,008 peak resident bytes.
The first exploratory build used the K-style inner arithmetic
on both sides and took 25.00 CPU seconds, 530,153,472 peak bytes.
Its earlier compile stopped on unused host helpers. Adding the
original boundary replay exercised both. The final address and
cost checks used another 2.25 CPU seconds plus initial development
passes. No GPU, Colab or reserved outcomes used.
