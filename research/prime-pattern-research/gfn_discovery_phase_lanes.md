# Lane grouping of the nine-layer phase schedules

The [lane checker](gfn_discovery_phase_lanes.py) counts the root
products issued by a warp under four scheduling assumptions for
the [rescaled square](gfn_discovery_phase.md). Each slot can serve
32 lanes with different nonunit roots. Ignore signs, all memory
traffic, register moves, reductions and the two terminal octet
squares. Include all 18 forward splits and 18 inverse joins.

| Warp product slots in one square | Natural | Raw | Polished |
| --- | ---: | ---: | ---: |
| Fixed logical arms | 12,976,128 | 19,579,648 | 19,695,104 |
| Exchange arms at each pair | 12,976,128 | 16,715,776 | 17,042,432 |
| Pack a whole layer | 12,976,128 | 13,978,624 | 14,248,960 |
| Pack a whole register run | 12,976,128 | 12,840,960 | 13,026,816 |

For each pair mark the two logical arms A and B with 1 if
their factors differ from ±1, else 0. The inverse factors are
reciprocals and have the same marks. Fixed arms cost
`max(A) + max(B)` across the lanes at each site. Free exchange
costs `max(A+B)`. Packing takes each lane's total across the
eight sites of a layer, then the warp maximum. That still adds
7.73% or 9.81% against the unscaled schedule.

The last row lets each lane pool all its products between data
exchanges, even across four dependent layers. It drops every
ordering constraint. With the current lane assignment and
separately issued products, even this optimistic model can save
at most 1.04% of the raw root slots. The polished floor is
0.39% above baseline. These counts give no measured timing gain.

## Source and mapping

The checker pins the generated [parity kernel](gfn_discovery_parity_kernel.py)
transform header by SHA-256. The column kernel has 256 blocks
of 512 threads per field and the middle kernel has 512 blocks
of 256. All eleven fields share the layout. One column block
contains 16 independent length-512 transforms, one middle block
contains eight. The row multiplier in the middle is odd, hence
invertible modulo the power-of-two sign order.

Use the generated `column_lane` permutation at the first two
column pitches and `outer_lane` at the first middle pitch.
Each run uses the following pitches and depths.

| Kernel | Pitches | Layers per run |
| --- | --- | --- |
| Columns | 512, 256, 16 | 1, 4, 4 |
| Middle | 256, 16, 1 | 4, 4, 1 |

Divide the permuted lane by the pitch P into quotient B and
remainder T. Register r holds the flattened index
`(16 B + r) P + T` after accounting for the entry mask. Divide
this index by the copy count to recover its coefficient and
copy. At depth d of a run the register distance is
`D = 8 >> d`. Only the entry mask modulo D affects pair
identity. Higher bits have either been consumed by previous
splits or exchange the two arms. Inverse exit masks exchange
only arms. The model places the natural phase arithmetic on
these physical sites. The existing signed kernel uses its own
scales, oriented products and root tables.

Each layer checks every (pair, copy) exactly once. An independent
address replay also followed the XOR-16 shuffle, column scratch
swizzle and padded scalar/vector middle addresses in both
directions for columns and all four middle row residues. The
pair IDs agreed and every terminal wire had the expected index.

## Forward fold sensitivity with natural arms

For this check use one weighted right arm throughout, the generic
[signed-range recurrence](gfn_discovery_phase_folds.md) and the
physical pair sites above. Each fold request uses one slot.
The table gives slots per block for the forward pass. A complete
forward pass costs 2,816 times the column count plus 5,632
times the middle count.

| Fold rule | Column scalar | Middle scalar | Column slots | Middle slots | All slots |
| --- | ---: | ---: | ---: | ---: | ---: |
| Alternating | 1,024 | 1,280 | 512 | 320 | 3,244,032 |
| Staggered, fixed sites | 904 | 1,196 | 534 | 380 | 3,643,904 |
| Staggered, free layer packing | 904 | 1,196 | 459 | 328 | 3,139,840 |
| Uniform by warp and site | 992 | 1,280 | 496 | 320 | 3,198,976 |

The staggered witness has 12.33% more fixed-site fold slots.
The last witness saves 1.39% of forward fold slots. To obtain
it, constrain the two children of the natural range tree to be
identical when their offsets differ by 4, 16 or 64 in columns
and by 1, 2, 4 or 8 in the middle. These bits cover all the
within-warp offset changes. The checker gives the decisions
directly, then verifies that every active site uses all 32 lanes.

Both witnesses respect the signed range at every layer in all
64 eligible fields and meet each field's alternating final bound.
At q = 1,103,626,241 the uniform witness reaches 2,141,372,099
after columns and 1,408,607,258 after the middle. Applying these
choices to the production signed splits requires accounting for
the varying plain arm. Even under natural orientation, different
warps may need different instruction sequences. Both fold
sensitivities use the unscaled root schedule. Timing credit is zero.

## Reproduction

Use the two schedule files from the phase search. Pass a saved
generated `gfn_pair_transform.cuh` in place of `--generated` to
use the standard library alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_phase_lanes.py --generated schedule.txt polished.txt
~~~
