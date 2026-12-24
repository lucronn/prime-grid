# Root and array requests in the paired XOR square

## Protocol · December 23, 2026

Audit the physical [scaled J square](gfn_discovery_lift_radix.md)
using the [paired XOR schedule](gfn_discovery_lift_radix_cost.md).
Keep its 128 threads, five register phases, 256 blocks per
kernel and scalar feedback producer and consumer. Test these
hypotheses before assigning any runtime credit.

* Count lane requests, 32-byte sectors per warp instruction,
  sectors distinct inside a block and sectors distinct across
  a kernel. Use the literal traversal order, shear and scaled
  tables and two-float terminal entries. Compare against
  prefix planes and a packed terminal. Require exact coverage
  and bitwise agreement with every binary32 terminal pair
  under fixed quarter turns, including signed zero. Reject
  compression on any mismatch.
* Check scalar transform endpoints on separate real and
  imaginary halves, aligned two-word endpoints, and scalar
  pairing across half a 16-column strip. Check internal vector
  transfers by warp. Charge both external carry contacts.
  Report shared movement separately.
* Test cache sensitivities with no reuse, reuse confined to
  the root set of a block, and cold unique root sectors.
  Compare the resulting byte demands with the folded budget
  at a hypothetical 320 GB/s. Quote savings only as static
  sensitivities. Consider loss of cache locality, incomplete
  stores, root indexing, guards and low occupancy.

Use one short low-priority host replay. Read only the root
generator and price constants, with no candidate data or
accelerator work.

## Result

The literal traversal with adjacent scalar endpoint loads
and stores touches **95 MiB of warp sectors** per step.
The [earlier 90 MiB estimate](gfn_discovery_lift_radix_cost.md#complete-static-comparison)
used uniform four-float roots and full use of every array
sector. The actual terminal reads two floats. Repeated
root addresses collapse within each warp, while the
adjacent scalar endpoints request half-filled sectors.

The proposed packed table plus aligned two-word transform
endpoints reduces this count to **68.375 MiB**, including
the coalesced scalar producer and consumer. At the folded
break-even time of 0.285886 ms, serving all those requests
from DRAM would need **250.79 GB/s**. The static comparison
also has 96 MiB of shared movement. Actual throughput,
recovery and the full carry remain unmeasured.

## Canonical traversal

Let $m=2^{20}$ and number layers from zero. At layer
$\ell$ the [existing implementation](gfn_discovery_lift_radix.cpp)
looks up traversal prefix $p$ at four-float slot
$(4^\ell-1)/3+p$. Layer 9 instead loads two floats at
slot $p$ in the terminal array. The scaled root replaces
the inverse layer-zero record in a third array. Use
separate 32-byte-aligned bases. This comparison counts
only the records used by scaled J.

Write $t$ for a local thread number, $u=\lfloor t/8\rfloor$
and $V=t\bmod8$. A two-layer register phase at prefix
$p$ reads $p$ and the four children $4p+j$. The forward
column kernel uses phases starting at layers 0 and 2
with prefixes 0 and $u$. The inverse reverses those
phases. Middle row $r$ uses phases at layers 4 and 6
with prefixes $r$ and $16r+u$. Layer 8 has two parents
per lane,

$$
p=16(16r+u)+2V,\qquad p+1.
$$

Read their two records, the eight terminal pairs at
$4p$ through $4p+7$, then the two parent records again.
The earlier layers reload in reverse order. Keeping the
two layer-8 records live would require more register
lifetime and is excluded from both prices.

Each kernel issues 1,024 warps. The first five column
loads each take one sector per warp. Layer 2 uses three
sectors because four adjacent four-float slots start at
an odd slot. Each of the four layer-3 loads uses four
sectors, giving $5+3+16=24$ per warp. Layers 4 through
7 repeat this pattern. At layer 8 a warp strides by
32 bytes, at the terminal by 64 bytes. Each of those
twelve instructions touches 32 sectors. The middle
therefore requests $2(24)+12(32)=432$ sectors per warp.

## Packed prefix planes

For a fixed layer-8 parent the four terminal values are
$z,iz,-z,-iz$. The [replay](gfn_discovery_lift_traffic.py)
regenerated all 262,144 complex terminal records from
the [physical root generator](gfn_discovery_lift_radix.py).
All 524,288 component bit patterns matched the signed
permutations, including sign bits. Store a four-float
record holding $z$ for each of the two adjacent parents.
Apply sign and coordinate changes to the **root operands**
before the existing FMAs to preserve their rounding order.
Materializing signs or register moves could cost extra
instructions on the target.

Place these 32,768 records first. Append layers 8 down
through 0, then the scaled record. Within a layer use
the following slot relative to its start,

$$
(p\bmod s)(4^\ell/s)+\lfloor p/s\rfloor,
\qquad s=4\text{ at layers 3 and 7},\
s=2\text{ at 8},\ s=1\text{ elsewhere}.
$$

All layers from 2 through 8 now start at 128-byte
boundaries. Each of the second five column instructions
uses two sectors. Each of the four layer-8 instructions
uses 16 and the terminal uses another 16. This gives
15 sectors per column warp and 110 per middle warp.
The plane offsets can be fixed at compilation. The host
audit checked disjoint slots, coverage and binary32
record reconstruction. Live table bytes fall from
3,495,264 to 1,922,400 before allocation rounding.

## Per-kernel counts

Warp sectors sum distinct 32-byte sectors within each
issued instruction. Block sectors sum distinct sectors
within each block. Kernel sectors count the union across
all blocks of that kernel. Every column block reads the
same roots. The step union also merges sectors shared by
kernels, including boundary records.

| Table and kernel | Loads per lane | Lane MiB | Warp sectors | Block sectors | Kernel sectors |
| --- | ---: | ---: | ---: | ---: | ---: |
| Canonical forward | 10 | 5 | 24,576 | 11,008 | 43 |
| Canonical middle | 32 | 14 | 442,368 | 110,336 | 109,185 |
| Canonical inverse | 10 | 5 | 24,576 | 11,264 | 44 |
| Packed forward | 10 | 5 | 15,360 | 11,008 | 43 |
| Packed middle | 25 | 12.5 | 112,640 | 60,160 | 60,032 |
| Packed inverse | 10 | 5 | 15,360 | 11,008 | 43 |

| Root table | Lane MiB | Warp MiB | Block MiB | Step union MiB |
| --- | ---: | ---: | ---: | ---: |
| Canonical | 24 | 15 | 4.046875 | 3.333374 |
| Packed | 22.5 | 4.375 | 2.507813 | 1.833344 |

### Cache sensitivities

The 32 KiB shared tile permits at most two blocks per
SM with a 64 KiB shared carveout. A single middle block
touches 431 unique canonical root sectors or 235 packed
sectors. For an L1 sensitivity, interleave pairs of
adjacent middle blocks. Issue one instruction across
the first four warps then the second four. Start a cold
fully associative LRU of 32-byte sectors for each pair.
Reserve the given effective capacity for roots alone.
The trace checked the same relative address pattern
in all 128 pairs.

| Root space | Canonical middle fills | Packed middle fills |
| --- | ---: | ---: |
| 4 KiB | 416,000 | 103,680 |
| 8 KiB | 186,752 | 87,296 |
| 16 KiB | 154,112 | 60,032 |
| 32 KiB | 109,824 | 60,032 |

This partitions the cache by assumption. Each block also
reads and writes 32 KiB of data. The real issue order,
cache policy, conflicts and simultaneous blocks determine
the usable space. At L2, even if 4 MiB could hold either
root set alone, a single image is 8 MiB. The one-fill
case needs roots to survive until their last use within
the step. It needs no persistence across steps. A cold
step has at least 109,228 canonical or 60,075 packed
distinct root sectors. Cache bypass, contention and
evictions can demand more.

## Data arrays

The input and output each have two separate real halves.
With the original adjacent pair assignment a fixed
scalar instruction addresses $2W+w'$ for $W=0,\ldots,7$
and fixed $w'\in\{0,1\}$. Each eight-lane row group
uses two 32-byte sectors for eight words. The companion
instruction touches the same sectors again. This doubles
transform endpoint requests from 16 to 32 MiB over
both kernels. Consecutive input loads can hit in cache.
If partial output stores cannot merge, reads of old
sector contents may add traffic.

An aligned two-word access per half covers both adjacent
words in one instruction. Alternatively, keep scalar
accesses but assign $W+8w'$ at the endpoints. All earlier
transform phases act independently of the low digit.
Interleave the corresponding physical pairs in the
internal work image and permute the sixteen final
register positions to natural order before the last
phase, reversing that assignment on return. The sector
audit checked the two endpoint address sets and internal
coverage. An implementation must also verify the register
permutation through the full arithmetic.

| Pass | Adjacent scalar MiB | Aligned pairs or half-strip MiB |
| --- | ---: | ---: |
| Carry producer, coalesced scalar | 8 | 8 |
| Forward column input and output | 24 | 16 |
| Middle input and output | 16 | 16 |
| Inverse column input and output | 24 | 16 |
| Carry consumer, coalesced scalar | 8 | 8 |
| Array sectors | 80 | 64 |

The four internal global passes use aligned four-float
loads and stores. The six shared reorders each write
and read one image, 96 MiB total. The carry rows assume
one contiguous scalar pass each. Additional carry
accesses or rearrangements must be priced separately.

## Pass budget

Use [the folded core ceiling](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win)
of 113.702224 lane operations at 65,536 visits each,
137,338,550 reference visits and 5.269105334318 ms.
The proportional allowance is 0.285886 ms, or 87.245569
MiB at 320 GB/s. Hold data sector requests fixed as
above and vary only root reuse.

| Endpoints and roots | Warp MiB | Block MiB | One root fill MiB | GB/s at warp count |
| --- | ---: | ---: | ---: | ---: |
| Adjacent scalar, canonical | 95 | 84.046875 | 83.333374 | 348.44 |
| Adjacent scalar, packed | 84.375 | 82.507813 | 81.833344 | 309.47 |
| Aligned or half-strip, canonical | 79 | 68.046875 | 67.333374 | 289.76 |
| Aligned or half-strip, packed | 68.375 | 66.507813 | 65.833344 | 250.79 |

The packed table saves $7/64$ issued loads per real.
The aligned pairs save one more instruction per real
across both transform endpoints. With the previous
31-operation correction and reused XORs the projected
105.765625 would become **104.656250** before new
addressing, sign handling, guards or spills. At the
warp count the cheapest traffic still needs 78.37%
of hypothetical peak bandwidth to fit the entire
break-even time if every request reaches DRAM. Compute,
shared memory, synchronization and memory stalls have
to fit that same time. This audit provides a layout
to test against the full connected chain. Keep the
existing campaign estimate.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_traffic.py
~~~

One low-priority M4 thread used 1.40 CPU / 1.56 wall
seconds and 183,517,184 peak resident bytes. No GPU
work or candidate labels.
