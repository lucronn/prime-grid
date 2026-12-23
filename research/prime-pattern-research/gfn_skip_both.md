# Moving both outer products into the carry

## Result · December 21, 2026

The [forward transfer protocol](gfn_skip_front.md#next-test--move-the-inverse-products-too)
predicted a better balance among the 76 cooperative blocks.
Moving both products gives 1.26–1.32% fewer compiled warp instruction
visits than [Wings](gfn_skip_wings.md) on the direct intervals. The
busiest processor has fewer visits in all 352 matched placement types.
It can have .026% more when block placement changes. The calculation
gives zero credit toward elapsed search time.

## Arithmetic and addressing

The [generator](gfn_skip_both.py) changes the temporary interface
between inverse, carry and forward. On each regular tile the final
inverse pair a,b emits a+b and b−a, using 32-bit unsigned arithmetic
then reinterpreting the bits as signed. The carry restores the two
products before forming any parity or projections. At row r and column c
the pair index is 8 × ((r div 16) mod 2) plus c mod 8 for fields 0–5,
or just 8 × ((r div 16) mod 2) for fields 6–10. Rows below 256 use
the first member of the pair. Rows 256–511 use the second.

Tile 127 performs the original weighted inverse in place. Its last
two columns supply bootstrap values for the following row, including
the wrap to row zero. Bootstrap reads them directly. The last carry
uses a synthetic value 1 with quotient 0 to preserve each exact
representative. Its first warp has staged 53 inverse roots and 53
copies of this identity. The **both** variant also stages 53 forward
roots, giving a 14,008-byte carry member in a 32,768-byte union.
It moves the first forward products into carry output. The **middle**
variant applies the [forward weights at depth nine](gfn_skip_late_weight.md).
Both use the [scaled checkpoint convention](gfn_skip_scale_checkpoint.md)
and the ordinary entry and exit.

## Correctness checks

* The [independent inverse address replay](gfn_skip_back_map.md) used
  the preceding packed layout and compared 46,137,344 signed words.
  All 800 deliberately wrong mappings or arithmetic choices changed
  their reference result. Independent tag tracing on the new layout
  found a bijection of all 16,384 positions per direction per build
  and located all 1,024 bootstrap positions in the held tile.
* The [row replay](gfn_skip_scale_rows.cpp) compared the actual
  generated carry bodies against a dense lift and separate products,
  with randomized regular words and bounded held words. Across two
  radices, two multipliers and both variants it matched 184,549,376
  words and 16,777,216 parities. All 6,144 injected projection, parity
  and correction faults changed the result.
* The [joined replay](gfn_skip_both_join.py) runs the actual emitted
  column loads, arithmetic, tile stores, carry bodies and grid decisions
  together. The [simulator](gfn_skip_both_join.cpp) suspends the 512
  lanes at every column exchange and transpose, the carry lanes at
  their warp collectives and all 76 blocks at the 129 grid barriers.
  It alternates block order across epochs. The host exchange reads
  from an XOR-16 snapshot, with the 16 device and host register pairs
  checked by the generator. This exercises the three scratch slots,
  the in-place held inverse, bootstrap and both drain epochs.
* The joined test starts both paths at the same full-width middle
  output for the [exact square fixture](gfn_skip_scale_oracle.md).
  The reference uses the wide inverse, dense unpaired carry in
  index order and ordinary forward. GMP checks the reference before
  that forward against the integer coefficient formulas, including
  the cyclic correction. All eight runs had zero adjacent floors.
  After the forward, all 184,549,376 signed words and 16,777,216
  parity bits matched the joined path bit for bit. These observations
  concern eight deterministic replays of two fixtures. The simulator
  imposes synchronization and cannot measure device races or latency.

## Native costs

The [binary audit](gfn_skip_both_sass.py) checks the generated files,
both disassemblies, instruction bytes, exit kernels and compiler
resources. Combined source and binary SHA-256
`5119247a65179a284e1d3ffd929ae3e7ad8246b25e5a816034ceb93e1ae46698`.
Every cooperative pipeline uses 64 registers per thread and 32 KiB
of shared memory per block. Middle uses 80 registers. All four
builds and their exit kernels report zero spills. Independent review
also checked the alternate shuffle and synchronization arguments.

Count prologue, dispatch, bootstrap, active and idle epochs, loop
controls, middle and ordinary boundaries using the [full control
convention](gfn_skip_scale_edge_sass.md#native-checks). Grid sync,
polling, launch latency and conversion are outside these counts.
The peak sums the busiest processor's work over each epoch for a
fixed resident set of block pairs, scaled by 40 processors.

| Direct warp visits | Wings ×1 | Both ×1 or ×3 | Middle ×1 or ×3 |
| --- | ---: | ---: | ---: |
| Carry | 644 | 635 | 593 |
| Forward | 623 | 598 | 624 |
| Held / regular inverse | 640 / 656 | 642 / 605 | 642 / 605 |
| Forward / held / inverse dispatch | 15 / 13 / 10 | 18 / 16 / 12 | 18 / 16 / 12 |
| Internal aggregate | 169,134,720 | 167,001,184 | 166,275,264 |
| Internal peak minimum | 176,055,152 | 173,757,216 | 173,221,400 |
| Internal peak maximum | 178,702,192 | 176,104,256 | 177,262,640 |
| Boundary | 163,641,204 | 158,038,725 | 157,956,805 |

The Wings ×3 carry has 647 visits and the internal aggregate
is 169,331,424. Each interval contains one boundary, with the
final bit selecting the exit multiplier. The mixed intervals use
1,584 bits and the plain interval uses 1,537.

| Direct savings vs Wings | Aggregate | Matched peak range | Wins | Best old to worst new |
| --- | ---: | ---: | ---: | ---: |
| Both, mixed one | 1.319567% | .203382 to 2.534171% | 352/352 | −.022492% |
| Both, mixed four | 1.320436% | .203365 to 2.534129% | 352/352 | −.022508% |
| Both, plain | 1.262803% | .200081 to 2.532529% | 352/352 | −.025804% |
| Middle, mixed one | 1.748285% | −.452662 to 2.847702% | 346/352 | −.680021% |
| Middle, mixed four | 1.749150% | −.452679 to 2.847686% | 346/352 | −.680038% |
| Middle, plain | 1.691761% | −.455973 to 2.844477% | 346/352 | −.683342% |

Charging the regular alternate helper paths to both implementations
gives 352 matched wins for both and 264 for middle. Charging those
helpers only to both increases its aggregate by 3.37–3.44%. Actual
placement and route frequencies are unknown. Removing a hypothetical
single instruction per active carry warp at fixed other costs would
give a .0672–.0705% saving even at adverse direct reassignment.

On the regular ×1 path, Wings to both reduces wide multiply-add
visits from 13,955,072 to 10,744,160 and the sum of encoded issue
distances from 337,973,440 to 325,016,800. Logical global reads
drop 32.328125 MiB per internal step. Logical shared reads rise
from 624 to 1,008 MiB. These sums count requested bytes per lane
before coalescing or broadcast. Hardware decides how much each costs.

## Reproduction

Use the one-thread host environment in [the scaled replay](gfn_skip_scale_native.md).
Stage both variants and reproduce the earlier Wings and scaled builds
in a separate directory following that same replay.

~~~text
gfn_skip_both.py rows
gfn_skip_both_join.py
gfn_skip_both.py stage --dir /tmp/both
~~~

In the same disposable one-core Debian 13 ARM64 guest with g++-13
13.3.0 and NVCC 13.0.88 targeting sm_75, use gfn_direct_sass.py and
gfn_skip_scale_sass.py with the staged /tmp/both directory.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

names = [f"{arm}_{point}" for arm in ("both", "middle") for point in ("one", "four")]
compile_all(Path("/tmp/both"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Copy the compiled tree to /tmp/bothbuilt on the host. With the earlier
four builds in /tmp/kernels, use the same Python prefix.

~~~text
gfn_skip_both_sass.py /tmp/bothbuilt /tmp/kernels
gfn_skip_slope_price.py
~~~

| Selected run | CPU seconds | Elapsed seconds | Peak RSS |
| --- | ---: | ---: | ---: |
| M4 rows, eight runs | 13.79 | 15.56 | 261,603,328 B |
| M4 joined, eight runs with GMP and UBSan | 35.50 | 37.74 | 351,977,472 B |
| Guest four builds and exits | 9.36 | 9.42 | 255,676 KiB |
| M4 binary audit replay | 1.81 | 2.06 | 89,292,800 B |
| M4 price replay | 1.86 | 1.98 | 80,265,216 B |

Independent reviews, staging and pilots are additional. The post-refactor
shift-one row regression used 4.07 CPU seconds. The compiler guest was
removed. The Colab status check showed zero assignments and zero CU/hour.

## Discovery cost and next test

The [price replay](gfn_skip_slope_price.md) gives 112,704.968230 and
113,828.111210 T4-years at nominal and .99 relative density. These are
conditional budgets for 1,569,772 and 1,585,636 jobs at 50.008825% and
50.008846% modeled discovery with proof and independent replay. The
[rate sensitivity](gfn_skip_wings.md#search-estimate-sanity-check)
depends on deeper candidate supply and conditional prime density. The
campaign rates come from the [original timed ring](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
Wings is an intermediate compiled comparison. These percentages cannot
be applied directly to the campaign budget.

The next local test is to avoid loading both identity and inverse
weights at regular carries. Check all held bootstrap predecessors and
the row 0 and 256 transitions in the joined replay. The decisive time
test requires paired T4 intervals against the timed control, independent
replication on the second radix, and full conversion and checkpoint costs.
