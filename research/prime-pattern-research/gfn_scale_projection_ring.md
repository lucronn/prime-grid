# Single predecessor in the signed cooperative boundary

## Protocol before generating the connected kernel · December 21, 2026

Insert the [one-word carry](gfn_scale_projection_kernel.md)
into the three-slot [cooperative kernel](gfn_ring_kernel.cuh)
and its [row-local variant](gfn_ring_banks.md).
Preserve all row positions and bank addresses modulo
32. Keep the octet inverse normalization \(2^{21}/8\)
and retain the original paired plan in its own namespace.
Use the two actual shift-four and shift-one timing
radices. For each multiplier check every recovery
constant against the inverse transform normalization
and test 128 seeded signed coefficients plus the guard
edges and zero. Verify a signed quotient on each seam
using the previous two coefficients, a fresh draw and
independent exact integer congruences. Include the
negative wrap, both signs, scale damage and stale
records. Use Random(20261221636).

Recount regular shared wavefronts using the same bank
assumptions. Compare both layouts to the prior recorded
[Clang sm_75 results](gfn_ring_banks.md#validation)
for each shift and multiplier. Require at least 1%
fewer static virtual instructions, elimination of
one of the two 64-bit planes and associated accesses,
no new barrier, no virtual local operations or calls,
and the same 32 KiB total shared budget. Reuse the
earlier control counts to save CPU. Preserve the prior
device sources and receipts. Only local generation
and static compilation. A native timing or identical
intermediate image is a separate question because
the new slope can choose a different valid floor.

## Connected plan and seam checks

The [generator](gfn_scale_projection_ring.py) adapts a
temporary copy of the [sustained comparison](gfn_ring_sustained_t4.py).
In the compact octet plan multiply the original
two-term recovery weights by four modulo their
fields. Each updated weight w satisfies
\(wM_j(2^{21}/8)=2^{192}\bmod q_j\).
The two-term normalization fails for every updated
weight. The experiment uses the actual radices
\(C=(55826137939\cdot2^4)^4\) and
\(C=(425666959249\cdot2)^4\).
For each point and multiplier use 131 coefficients,
including zero and both endpoints, with random
lazy signs. Replay each as a seam with both incoming
signs and an independent draw. Recover the prior
quotient using the coefficient one position further
back. Require the approximate quotient in the
[certified interval](gfn_scale_projection.md#a-one-sided-rounding-bound)
and the emitted digit modulo all eleven fields.

The 1,048 seam cases passed. In each of the four
panels all 130 nonzero coefficients detected the
wrong input scale in the first field. Using a stale
slope changed 262 of 262 quotients. Switching the
incoming sign changed 260. Both cases at a zero
predecessor agree as expected.

## Static boundary results

The [original mapping](gfn_ring_kernel.cuh) has
544 slots and the [row-local mapping](gfn_ring_banks.md#ownership-and-bank-proof)
has 528. Delete the second 64-bit array and its reads
and writes at initialization and regular epochs. All
indices in the other arrays are preserved. The
removed byte counts are multiples of 128, preserving
the bank alignment of the quotient planes. The union
still has a 32,768-byte column member.

| Layout | Carry bytes before / after | Virtual instructions before / after | Static reduction | Block / warp barriers |
| --- | ---: | ---: | ---: | ---: |
| Original | 32,640 / 28,288 | 4,325 / 4,241 | 1.942197% | 7 / 1 |
| Row-local | 31,680 / 27,456 | 4,327 / 4,242 | 1.964410% | 5 / 3 |

All eight new virtual kernels passed. Counts agree
for both multipliers and both physical inputs at
each layout. The 64-bit shared stores and loads fell
from six and four to three and two. The 32-bit counts
remain 70 and 59 respectively. No virtual local
accesses or calls. The local compiler stub uses a
block barrier to stand in for a cooperative grid
barrier. The counts span different roles and paths,
including startup, so they cannot predict how long
an epoch waits for its slowest role.

The [bank model](gfn_ring_banks.py) counted regular
shared wavefronts for 32 banks with subrequests of
up to 128 bytes. Each block alternates two endpoint
layouts over the 128 tiles. Multiply the counts for
one pair of tiles and 16 warps by 32 blocks and 64
pairs. The original layout drops from 3,608,576 to
3,223,552 (10.669694%). The row-local layout drops
from 1,966,080 to 1,703,936 (13.333333%). Against
the original two-plane mapping the combined change
is **52.780931% fewer modeled regular carry wavefronts**.
This comparison excludes the column transforms,
other memory traffic, barriers and setup.

## Validation boundary and reproduction

The two versions may legitimately choose different
digits at a floor boundary. The old sustained timing
harness expects identical word images from these
two implementations. This compiler test generates
the kernel in isolation and uses an independent
integer seam oracle. A subsequent connected test
needs to compare decoded residues, including restored
state and negative wraps. The [existing equivalence
checker](gfn_dither_equivalent.cpp) tests a different
pair of representations. No native timing or
full-width run here.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scale_projection_ring.py
~~~

The low-priority M4 run used 10.75 CPU / 14.27 wall
seconds, peak RSS 197,885,952 bytes. No GPU or cloud.
The [existing full campaign](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
and its proof, independent replay and fault charges
still apply. A .840478% measured uniform reduction
would reach the earlier prices at both densities.
