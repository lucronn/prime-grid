# Scheduling the heavier q forward on the 132-round grid

## Protocol · December 23, 2026

The first draft of the [new forward](gfn_discovery_lift_column.md)
moves the retained and sibling calculation out of the carry.
An exploratory review of the [132-round table](gfn_discovery_lift_ports.md)
found that five compact forward jobs had at most 50 instructions
of peak slack. Test four proposed exchanges. In epochs 18, 59,
100 swap blocks 1 and 9. Then exchange the positions in block 1
at epochs 43 and 44. Keep all direction, root availability and
carry dependencies, including the final two digits. Require
5,248 distinct jobs by direction and contact, 132 rounds, the
original aggregate and peak costs at zero surcharge, and check
what happens with the wrong blocks.

* Test added forward instructions per compact warp at 0, 192,
  256, 320, 384 and the measured virtual increments. Include
  all sibling weights and partial stores in that surcharge.
  Use one 16-term b partial per 16 words and two eight-term
  sibling partials per 16 quartets. Price inverse and carry costs
  independently and compare both summed and maximum block work
  with the pooled steady tariff. Estimate tolerance to adding
  carry instructions, traffic and recovery.
* Check the inclusive work cache footprint with a separate full
  q input used for fallback. Compare ready and reordered queues.
  Include a sensitivity where the entire q input stays live as
  a previous-step backup. Keep the extra memory traffic distinct
  from the arithmetic comparisons.
* Compare a narrower final pair split over two half-sized jobs
  only if both placements meet the same contact conditions.
  Use one low-priority CPU thread. This is a static schedule
  test without hardware expenditure or campaign credit.

### Joint dispatch check

The [real column bound](gfn_discovery_lift_column_bound.md)
offers four-warp real jobs in the upper halves of blocks 0–7.
Compare moving the first 8, 16, 32, 64 and all 128 tiles into
those slots with keeping all paired jobs separate. Price each
occupied block together with any simultaneous q work. Also
try moving just one direction. For identical tile sets, include
a reassignment of real jobs within each epoch to the least
loaded blocks, with one job per upper slot. Require disjoint
addresses, correct wrap and unchanged carry order. Credit only
the paired work actually displaced, at the old visit price.
Count extra root traffic. Include the four gap epochs.

## Result

The [replay](gfn_discovery_lift_priority.py) schedules 63 of
the 64 compact forward jobs where the preweighted surcharge fits
under the largest block of their epoch. Splitting the last job
can hide the remaining peak cost in the model. The optimistic
aggregate saving then leaves **2.572 µs** per eligible update.
Two additional memory charges reduce it to **0.869 µs** before
local reduction, synchronization, recovery and device effects.

### Priority and final pair

All four exchanges passed. The resulting 132 epochs use 62
block and field combinations. The replay covers all 5,632
physical half-tile contacts of the 5,248 jobs and the wrap of
the two last digits. Exchanging with block 11 at epoch 18
instead fails the bank check. Starting with the 34 added carry
visits, the original allocation had 58 compact forward jobs
with 493 visits of slack per warp, four with 50, one with 443
and one with zero. The four exchanges move those four low-slack
jobs to slots with 493 available.

The final compact forward is in block 0 at epoch 131. Exchange
the ordinary field 1 forward (tile 124, half 1) in block 1
of that epoch with the idle lower slot in block 21 of epoch 130.
Its carry is already complete. Split pair 63 between blocks 0
and 1 at epoch 131, both with the q bank. The two halves use
lanes $64\lfloor i/32\rfloor+32h+(i\bmod32)$ with h equal
to zero or one and $0\le i<256$. These form two disjoint
128-by-32 jobs with the original pair's 512 lanes. Expanding
the split checks all carry dependencies, including the last
tile. The schedule uses 5,249 occupied lower slots.

Price each half with eight active warps. At surcharge 337
each may take up to 254 additional visits per active warp
at the same peak, since $591+337+254=2(591)$. The replay
detects the increase at 255. This assumes a 32-column version
of the remaining layers, suitable synchronization and no new
full-block cost.

### Visit model

Start with the [pooled B price](gfn_discovery_lift_alarm_price.md).
Transfer the sibling MACs to the [measured virtual forward
increment](gfn_discovery_lift_column.md) and double the b
partial count from one per 32 words to one per 16. The
[folded charge](gfn_discovery_lift_folded.md) changes by
$1/32-1/2$ operations per word. Keep the grouped independent
check fee. This leaves 7.917807 operations before forward and
additional carry costs.

Sum each block's lower warps at 591 for forward or 641 for
inverse, plus q-specific increments. In active epochs the 32
carry blocks pay 16 warps at 409 plus 31 for the prediction,
two for real feedback and one b accumulation. In the aggregate
model sum all blocks. In the peak model sum 40 times the maximum
per epoch. Compare each with its own original schedule and
divide visits by 65,536. At zero forward surcharge the peak room
is $7.917807-57.75+62.59765625-34/4$ up to rounding. Each
extra forward visit costs $1/64$ in aggregate. Up to 443 the
unsplit priority peak costs $40/4096$ per extra forward visit.

| Forward surcharge | Aggregate room | Earlier peak | Priority peak | Split peak |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 7.917807 | 4.265464 | 4.265464 | 4.265464 |
| 192 | 4.917807 | −3.156411 | 2.390464 | 4.265464 |
| 256 | 3.917807 | −6.281411 | 1.765464 | 4.265464 |
| 320 | 2.917807 | −9.406411 | 1.140464 | 4.265464 |
| 337, preweighted | 2.652182 | −10.236489 | .974448 | 4.265464 |
| 384 | 1.917807 | −12.531411 | .515464 | 4.265464 |
| 583, ordinary | −1.191568 | −74.591958 | −57.287271 | −51.593911 |

Now price one additional carry instruction for the aligned
q weight vector, with addressing free. The unsplit peak
goes to −.275552. With the split, aggregate and peak are
1.652182 and 3.015464. One extra inverse visit leaves
1.636557 and 2.908042. With 32 extra inverse visits the
peak becomes −.422036. Three extra carry instructions in
total give negative aggregate room even with free inverse
changes. Clang PTX sites and the existing GPU visit price
are different measures. This comparison treats their
increments as interchangeable for sensitivity only.

At the inherited steady price of 3.455358563 ms, 1.652182
operations allow 2.571973 µs or at most .074434% full-price
step replays if spent exclusively on recovery. One b weight
fetch per carry word and one read per partial at rates 1/16
and 1/32 leave .558432 aggregate and 1.671714 peak, or
.869319 µs at the smaller margin. This still grants free
b partial stores and free reduction across lanes and warps.
Storing every b directly instead replaces the b MAC with a
store and requires a later load and MAC. Even granting free
weights and crediting back the 1/16 merge, this spends
$2-1/16$ more and leaves −.285318. Retire the direct spill.

### Competing real work

Use the [eight-column real schedule](gfn_discovery_lift_column_bound.md).
For mixtures with paired columns choose the two natural scalar
halves at every carry endpoint. Each group of eight adjacent
columns uses one aligned sector per component and row. The
middle always stores adjacent complex components. Use separate
8 MiB scalar and 8 MiB middle arrays, since the two layouts cover
different addresses during a single strip's work. An inverse
finishes a tile before its carry, which precedes the forward for
that tile. The replay
checks every scalar address, all carry owners and the aligned
two-column vector subdivisions. This avoids overlapping
addresses when only a prefix changes job type. It assumes the
same arithmetic permutation inside both implementations.

Put four real warps at 523 or 543 on the same block as the
lower q or ordinary task. Remove the proportional 955 or 995
paired work for exactly those columns. All prices here include
the split, forward increment 337 and one carry weight fetch.
The last strip of the last inverse is available for the wrap
at epoch zero, either in the external inverse before launch or
in the mixed table. The four carry gaps are included.

| Tiles moved both ways | Aggregate room | Peak room | Extra root requests, MiB | Guaranteed reuse with 3.5 MiB, stress |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1.652182 | 3.015464 | 0 | 153.40625 |
| 8 | 1.474448 | 3.594077 | .058594 | 146.140625 |
| 16 | 1.296714 | 5.498374 | .117188 | 136.453125 |
| 32 | .941245 | 9.306968 | .234375 | 117.109375 |
| 64 | .230307 | 15.598471 | .468750 | 80.796875 |
| 128 | −1.191568 | 28.230307 | .937500 | 7.078125 |

Reassigning heavier upper jobs to the lightest eligible blocks
within an epoch gave identical peaks here. Moving just one
direction for all 128 tiles leaves .230307 aggregate room
and peak room 14.106772 forward or 14.585288 inverse. All
15 nonempty variants reduce the smaller of the two margins.
The model grants proportional savings even for a small external
tail and ignores launch overhead. Keep the paired real columns
separate under this comparison.

### Traffic and storage

The signed carry writes the 8 MiB q input directly. The forward
reads it and writes a 2 MiB compact result into the space
previously occupied by the compact inverse, after its carry
has consumed that inverse. Allocate two 8 MiB q input planes
to retain one immutable predecessor, plus 2 MiB compact work.
An unused backup takes storage without requiring cache residency.

For the q input add 12 MiB of requests to the earlier quarter
field price of 17.3125 MiB. Real and partial requests are
68.375 and 3 MiB. Relative to the original 69.25 MiB field,
the difference is **+31.4375 MiB** per update. Add 0.5 MiB
of sibling lookups and, for the global weight vector option,
4 MiB of carry lookups for +35.9375 MiB. This excludes the
b weight table, alarm kernels, recovery and spills. Requested
sectors may hit in cache.

The inclusive [reuse calculation](gfn_discovery_lift_ports_layout.py)
charges 32 KiB for a full half-tile, 8 KiB for compact work,
the last odd inverse at bootstrap, the q forward's compact
write and the old draws and parity allowance. Total contact
weight is 170 MiB. Stress also charges both scalar feedback
contacts and all mixed real jobs' I/O, conservatively allowing
duplicate charges. Values below are MiB of reuse guaranteed
by this fully associative LRU model.

| Queue | 3 MiB | 3.5 MiB | 4 MiB | Stress 3 MiB | Stress 3.5 MiB | Stress 4 MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ready | 2.234375 | 2.921875 | 16.828125 | 1.328125 | 2.921875 | 8.859375 |
| Near carry | 122.125 | 153.40625 | 158.8125 | 5.8125 | 153.34375 | 153.484375 |
| Priority | 122.1875 | 153.46875 | 158.875 | 5.8125 | 153.40625 | 153.484375 |
| Split | 122.1875 | 153.46875 | 158.90625 | 5.8125 | 153.40625 | 153.484375 |

Scanning the entire previous 8 MiB q plane inside every
reuse interval eliminates these guarantees. Normal success
can leave it untouched. A native test would need to include
publication, the known missed-error protection, partial
reduction, coefficient loads, feedback dependencies, restarts,
the 64-register limit and the actual timing of all stages.
There is no verified reduction in the campaign budget.

### Reproduction

One low-priority M4 thread took 1.41 CPU and 1.45 elapsed
seconds with 148,045,824 peak resident bytes. Pilots and
repeats are extra.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_discovery_lift_priority.py
~~~
