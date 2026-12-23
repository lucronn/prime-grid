# Single-transpose outer transforms for the eleven-field square

## Geometry and equivalence · December 21, 2026

The [original outer kernel](gfn_dither_transform.cuh) performs nine
levels on each column of a 512 by 4,096 array. Its schedule is 1+4+4.
The [new 32-word kernel](gfn_dither_columns.cuh) groups these as 4+5.
Both schedules use exactly the same ordered butterflies, inverse signs
and physical row order at the interface to the middle kernel.

Use 256 lanes \(16h+c\) for a tile of 16 columns. Lane \(16h+c\)
starts with rows \(32i+16s+h\) for \(0\le i<16,\ s=0,1\).
Perform the first four levels in i independently for each s. Exchange
i and h in shared memory, giving lane \(16h+c\) the logical rows
\(32h+16s+i\). Root \(16+h\) crosses s for each i. Finish each half
in i starting at root \(32+2h+s\). Write physical row \(32i+2h+s\).
The existing middle kernel recovers the logical row by multiplying the
physical low five bits by 16 and adding the high four bits. The inverse
reverses these operations including the fifth-level mirror \(31-h\).

A single barrier separates the stores and reads. In shared memory
replace row r by \(r\oplus((r\gg5)\mathbin{\&}1)\). The bank on both
sides is \(16((i\oplus h)\mathbin{\&}1)+c\). Each warp covers every
bank for a fixed i and s. In-place inverse stores are safe because each
block consumes its entire disjoint tile before overwriting a word.

The [16-word alternative](gfn_dither_shuffle.cuh) uses eight columns
and 256 lanes \(8h+c\), \(h=2a+b\). Start with \(32i+h\). After the
first four levels gather \(32a+16s+8b+k\) for k from 0 through 7.
Use root \(16+a\) across s. Interchange s and b by sending only the
eight words with \(s\ne b\) to lane xor 8. This involution gives each
lane a contiguous group of 16 with root \(32+h\). Store physical
row \(32i+h\). The shared address flips row bits 0 and 1 by bits 3
and 5 respectively. At fixed register index the four groups of eight
lanes visit distinct groups of eight banks on both sides.

Both alternatives eliminate one shared store and load per field word
per direction, 352 MiB per square. Global image bytes are constant.
The first uses 32 KiB per block, limiting a T4 SM to 16 active warps
even if the compiler fits two blocks. The second uses 16 KiB per
block and eight warp shuffles per thread per direction. It could
reach 32 active warps with at most 64 registers per thread, or 24
at 80. Physical occupancy and spills require a device measurement.

## Arithmetic checks

The [host driver](gfn_dither_columns.py) substitutes the new outer
passes into a temporary copy of the original block emulator.
The [checks](gfn_dither_columns_test.h) verified each shared address,
all 768 scalar warp bank patterns and the physical interfaces. Both
canonical implementations matched the original on 23,068,672 forward
and as many inverse words per layout. Each deferred inverse matched
modulo its field on all 18,874,368 narrow words, with representatives
on both sides of q in each field. The full square matched the
[independent natural-order square](gfn_dither_ntt.h) at every output.

With the [lazy carry](gfn_dither_lazy.md), keep the two wide fields
canonical and permit narrow inverse words below twice the field prime.
Check each layout at both packed D values. Each runs a tripled square
and a plain square at full length with the new lift, checking the
signed wrap, refresh and wide exports against the independent formulas
for the square and fourth power. All eight full steps passed. The two
runs per layout also repeated 16,384 GMP lift cases and 432 small
power steps. Three quotient row corrections are necessary over the
four input and multiplier combinations. The lazy plan has range checks
for these two D values. A broader rollout requires checking each plan
and providing the existing arithmetic as a fallback.

| M4 check including compilation | User + system seconds | Wall seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Both layouts and natural-order square | 3.04 | 3.43 | 143,310,848 |
| Connected 32-word | 11.56 | 12.28 | 417,398,784 |
| Connected shuffle | 11.79 | 12.80 | 415,629,312 |
| Final PTX comparison | 2.41 | 2.52 | 146,210,816 |

## Static comparison and next experiment

[Clang 22 PTX replay](gfn_dither_columns_ptx.py) uses the same scalar
root-pair declarations as the earlier counts. No local accesses or
calls appeared in these virtual kernels. A first standalone build
needed the host attribute declaration for Clang's algorithm wrappers.

| Per thread | Narrow forward | Narrow inverse | Lazy narrow inverse | Wide forward | Wide inverse | Barriers per pass |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 16 words | 1,375 | 1,410 | — | 1,486 | 1,524 | 4 |
| 32 words | 2,205 | 2,281 | 2,217 | 2,444 | 2,522 | 1 |
| 16 words with shuffle | 1,245 | 1,276 | 1,244 | 1,355 | 1,389 | 1 |

Multiply by \(2^{21}\) divided by the words per thread for two wide
and nine narrow fields. Add \(2^{17}(2\cdot3228+9\cdot2961)\) for
the middle. The original total is 8,413,511,680. The 32-word total
is 7,635,992,576 with canonical outputs and 7,598,243,840 with lazy
outputs. Shuffle gives 8,032,354,304 and 7,994,605,568 respectively.

Charge 2,113,792 threads for the paired carry. Counts per thread at
low D with multipliers 1 and 3, then high D in the same order, move
from (908,899,906,902) to (849,847,840,836). Compared with the
existing paired eleven-field engine, the combined static count falls
8.970–9.252% for 32 words and 5.127–5.411% for shuffle. This counts
predicated instructions, omits refresh and export, and cannot price
occupancy or memory latency. The discovery budget retains the
[previous measured rates](gfn_dither_export.md).

For a matched T4 pilot, compare ordinary eleven-field paired, the
original geometry with lazy carry, 32 words with lazy carry and shuffle
with lazy carry. Rotate order and include mixed and plain blocks with
matching protected inputs and independent mathematical endpoints.
Record register and local bytes, active blocks and complete transition
costs. Require a replicated saving on both inputs including boundary
fees before repricing. A change of rounded representatives can alter
the redundant digits at a tie, so check modular equivalence.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_columns.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_columns.py --connected columns
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_columns.py --connected shuffle
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_columns_ptx.py
~~~
