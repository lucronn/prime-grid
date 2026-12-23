# Static placement of the shift-four fraction join

## Protocol before mapping

Preserve each deployed five-level graph, the assembly stride of 416,
every seed group, the 2,048 heads and 2,400 links, and the 242 / 262
greedy operand choices. Require 16-byte alignment for four-word weights
and ordinary word alignment for triples. Include seven shared setup
digits and the common rotation. Target at most 8,192 shared words and
zero extra block barriers. Treat each interval between existing barriers
as unordered across lanes. Reject conflicting writes, any cross-lane
read/write hazard, any stale symbolic input, or a mismatched output row.
Check every level, expansion and terminal remap, including inputs needed
by later stages. Report any changes required in the global plans.

Try an overlap of early left temporaries with the future link array.
On the right, try eliminating stores of triples needed solely as weights,
or use a late assembly phase for an in-place conversion. This is a static
dataflow check at the fixed exponent. It changes neither the candidates
nor their arithmetic and cannot supply a device speed measurement.

## Result

The [plan builder and symbolic replay](gfn_theta_fraction_slots.py) fit
the [27-bit join](gfn_theta_fraction.md) in **32,592 bytes**, leaving
176 bytes under 32 KiB. It uses all 15 existing block barriers and no
additional ones. A first inspection showed that the five assembly stages
are lightly loaded at the end. That permits keeping the original link
array separate throughout, dispensing with the proposed overlap.

| Side | Level sizes | Preserved ordinary slots | Preload lanes | Weight lanes |
| --- | --- | ---: | --- | --- |
| Left | 283 / 211 / 101 / 5 / 0 | 907 | 154–237 | 154–395 |
| Right | 298 / 174 / 88 / 26 / 3 | 870 | 154–257 | 154–415 |

Every preload source exists by the end of level three. During level four
its lane reads a three-word X into a local variable. That variable
survives one existing barrier. During level five the lane forms its
four-word weight and stores it. Other weight lanes read X in level five
from the preserved ordinary region. This includes the one chosen right
operand computed during level four. The three actual level-five nodes
and their inputs also lie in the preserved region. A separate source
and destination for every weight is unnecessary. A block barrier must
still separate level five and the terminal loop, including for the left
axis where the original level five contained no nodes.

### Shared addresses

Use a flat 16-byte-aligned array of 8,148 unsigned 32-bit words. Triple
slot i occupies words \(3i\) through \(3i+2\). Use scalar word accesses
for triples and for aliased regions, avoiding any requirement to align
each 12-byte triple to 16 bytes. The weight bases and all four-word
weight offsets are multiples of four words.

| Inclusive words | Use |
| --- | --- |
| 0–3691 | Phase-dependent cache, expansion scratch or weights |
| 3692–3699 | Seven streamed quotient digits and common rotation |
| 3700–5747 | 2,048 atomic bucket heads |
| 5748–8147 | 2,400 packed tails and links |

Lane 391 prepares the quotient during the seed wave. The existing first
assembly barrier publishes it. The 391 seed lanes and all 416 lanes'
strided head initialization retain their original responsibilities.
The [original expansion](gfn_wave.cuh) is addressed as follows.

1. Left slots 1–516 hold retained nodes, 517–771 forward primes,
   772–906 the 135 inverse starts, 907 the inverse of two and 908–991
   the 84 disposable nodes. Left weights start at word 2724, exactly
   slot 908, and finish at word 3691. The forward seeds, inverse starts
   and inverse of two all survive left insertion. The terminal loop
   still uses \(i=\mathrm{lane}+416j<2400\).
2. After the insertion barrier, lanes 0–167 write temporary products
   in slots 975–1142. Lane 168 stores the scale in slot 1143. This
   reuses the dead weight area. The following barrier precedes the
   305 unmarked inverse writes. A second barrier precedes the 80
   marked writes. The first right assembly barrier publishes them.
3. Right seeds occupy slots 1–353 and 943–974. The 32 relocated
   seeds avoid the preserved left values and the expansion scratch
   even when all expansion lanes run in arbitrary order. Right nodes
   take 354–870 for retained values and 871–942 for 72 disposable
   values. Preload the latter and the 32 relocated seeds. The right
   weights occupy words 2640–3687, beginning at triple slot 880.
   This leaves nine of the preloads redundant but gives one branch
   cutoff and a contiguous, stable assignment. Heads and links are
   disjoint from all right writes.

### Plan encoding and checks

Start with the exact [deployed plan generator](gfn_group_seeds.py).
Greedy ties use the original compiler's index before forward remapping.
For each internal node put its two physical inputs and its physical
destination into successive 10-bit fields of the existing code word.
The assembly kernel must call the two-input multiply and use the last
field as the store index. For each terminal row encode its one-based
weight index, ordinary Y slot and optional third slot likewise. Keep
row indices, axis values, levels and the group factorization unchanged.
Remap the groups' forward and right references, the mark pairs and the
inverse-of-two destination. The size and contents of the external
566,152-byte residue table are unaffected.

The unused part of the left code array, indices 856–1023, holds
exactly 504 source indices packed three per word. For weight w numbered
from zero use \(j=w\) on the left or \(j=242+w\) on the right. Read
code \(856+\lfloor j/3\rfloor\), shift by \(10(j\bmod3)\), and mask
to ten bits. The resulting 56,464-byte global plan has SHA-256
`83eaf0cba3ce751ef893f6bb81301f55a7de39a9d417b960acbef08f4eb5be1b`.
The builder returns these words in memory.

The checker walks every phase and every physical word with symbolic
values. It rejects even same-lane read/write aliases within a phase,
checks that each read sees its expected producer, and replays all
4,800 remapped output rows against the original operand multisets.
Atomic head updates are modeled as serialized exchanges per initialized
head. The checker covers the full range of links and heads available
to the right probes. Numeric tags, chain traversal and confirmations
were checked separately in the [packed replay](gfn_theta_unit_limb.md).

For the existing optional exact-key sample, save the preloaded X values
to 104 additional triples of global audit scratch (1,248 bytes per
sample buffer), indexed by w, before the final assembly barrier. The
terminal loop can then reconstruct the original Montgomery product for
the audit, including the signed right key. The post-insertion barrier
permits reuse of this scratch on the right. For sample injection the
synthetic key can use operands \(R x^L\bmod q\) and \(R\bmod q\).
The audit and injection paths still require a device implementation.

This validates address and synchronization feasibility on the exact
graph. The new lane branches, extra register lifetime, potential spills,
bank conflicts and actual occupancy require a compiled kernel and a
paired timing. No campaign speed credit follows from the layout alone.
On the local M4 the initial graph inspection took .62 user + .06 system
CPU seconds, .71 elapsed, peak 73,924,608 bytes. The complete checker
took .74 + .08 CPU seconds, .97 elapsed, peak 76,431,360 bytes. Total
1.50 CPU seconds and 1.68 elapsed, with no GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_fraction_slots.py
~~~
