# Reducing waits in the 100-million-digit generalized Fermat square

## Protocol · December 21, 2026

The [fixed-quota replay](gfn_inverse_price.py) charges 106,716.011
of 111,472.349 projected T4-years to primary and retry arithmetic.
The latest [inverse change](gfn_inverse_scale.md) increased measured
time by .130097% versus the rounded kernel, despite a lower virtual
instruction count. Test a reduction in cross-thread waits on the
[rounded transform](gfn_rounded.md) using the same arithmetic,
protected inputs, proof policy and supply assumptions.

* Test removing the first barrier in each shared exchange and
  restricting the two middle exchanges between strides 16 and 1
  to a warp barrier. Require all scratch writes to be private
  to the preceding reader before potentially reusing a location.
  Require every producer to synchronize with the consumer.
* Also try exchanging the high and low eight registers directly
  between warp halves at the outermost column permutation.
  A pilot on the indices found two-way bank conflicts after
  permuting the lanes. Fold shared word bit 12 into bit 4,
  verify alignment and all masks, check the wrong fold,
  mismatched halves and omitted barrier as negative controls.
  Compare every physical coordinate with the original permutation.
* Check all eleven full-length fields against the independent
  natural-order square and both live grid inputs with the original
  signed recovery and export tests under UBSan. Reproduce the
  original virtual kernel counts. Require fewer block barriers,
  zero virtual local memory or calls, no extra global data pass
  and no more than .5% additional total virtual work for the
  shuffle variant. If it misses, use the barrier-only version
  provided it passes the same checks. Inspect the total shared
  memory requests and lane exchanges independently.
* If the local checks pass, use the [three-way trial](gfn_inverse_trial.cuh)
  on a free T4 at shift four, with the new schedule replacing
  the scaled branch. Use the same 330-second supervised cutoff,
  all six permutations per block, 3,168 mixed and 1,537 plain
  steps per engine, the original and signed controls, direct
  six-field reference, GMP prefix, damage checks, source hashes,
  release and resource checks. Replicate on shift one with order
  reversed only on success. Require zero local bytes, frames
  and spills in the signed kernels, positive raw gains in both
  phases, both relative orders and the continuation against
  both controls, positive gains on actual and common charges,
  and at least 1% total with both charges over the rounded branch.
  Require reduced full costs at nominal and .99 density under
  the [previous peak and ratio policy](gfn_inverse_scale.md#t4-protocol-before-device-measurements)
  before claiming any savings. A skipped trial receives zero
  time credit. No full search or paid cloud use.

## Why the synchronization can be reduced

For the original [signed layout](gfn_pair_transform.cuh)
a thread with logical index l and local entry i uses the
unpermuted word address
\[
 f_s(l,i)=16s\lfloor l/s\rfloor+si+(l\bmod s).
\]
The physical address applies \(j\mapsto j\oplus(j\gg4)\).
For fixed stride s the first map is a bijection of lane
and register pairs to words. The second is invertible by
recovering bits from high to low. The root orientation masks
XOR i with a constant per lane and preserve that lane's set
of 16 words.

Every successive shared exchange begins at the stride
where the previous exchange ended. Each word's next writer
is therefore its unique preceding reader. Program order
within that thread protects the read before overwrite.
The very first store uses fresh scratch. This removes
the pre-store block barrier from each exchange.

Protect the store-to-read dependency separately. In the
middle kernel use strides \(256,16,1,16,256\). At strides
16 and 1, the 16 lanes starting at each multiple of 16
both own exactly the same contiguous 256 words before
permutation. A full warp barrier suffices in the two
central exchanges. Each has 3,840 words that change
threads, so simply deleting that barrier would leave
unordered accesses. In the other two exchanges 3,584
words each cross warp boundaries. Keep both block
barriers. All threads reach their synchronization points
unconditionally.

## The column permutation

The first forward column exchange moves the high bit of
the 16-register index to lane bit 8 and inserts the old
lane bit as the low register bit, up to orientation masks.
The last inverse exchange reverses this grouping. Put the two
participants in one warp by swapping physical lane bits
4 and 8 in the outer stages only. Preserve the later
column stage's original mapping. The low four bits of
the lane still select 16 consecutive columns. The sole
remaining shared transpose changes between the two lane
orders. In the in-place inverse, every block reads its
entire disjoint tile before its barrier and writes the
same tile after it.

For each \(0\le k<8\) use these input and output indices.

| Pass | Input A | Input B | Low output | High output |
| --- | --- | --- | --- | --- |
| Forward | k | \(8+(k\oplus2)\) | \(2k\) | \(2k+1\) |
| Inverse | \(2k\) | \(2k+1\) | k | \(8+(k\oplus4)\) |

In the lower half of each warp send B and keep A. In
the upper half send A and keep B. Each pair of threads
separated by XOR 16 exchanges one word per k. The low
output comes from the lower half and the high output
from the upper half. The offsets 2 and 4 implement the
forward and inverse orientation masks 4 and 8 after
splitting the register pair. Each shuffle uses the full
warp mask. Selecting an array index based on the half
created a 64-byte local array in the inverse PTX.
Select the already loaded words by byte permutation
instead. The selectors 0x3210 and 0x7654 preserve every
bit of A and B respectively.

The column scratch map adds
\(((j\gg8)\mathbin{\&}16)\) by XOR to the original
permutation, folding bit 12 into bit 4. At strides
256 and 16 that bit equals logical lane bit 8. The
extra XOR on the base address therefore suffices for
all 16 entries. The 4,096-word middle scratch has no
bit 12 and keeps the old map. All warp accesses now
use each bank once. Removing the bit fold caused 512
conflicting warp instructions in one column pair.

## Local checks and costs

The [generator and host replay](gfn_warp_exchange.py) verified
all 16,384 forward and inverse register destinations, with
8,192 mismatches on the exchanged entries under the wrong
send selection. A second coordinate calculation independently
checked the signed and unsigned cases. The first local checker
read the wrong member of the sending pair on exchanges.
Correcting the checker gave the same map as the
independent calculation. Across all 11 fields, all 23,068,672
output words matched a natural-order square, and a damaged
root changed 1,048,576 results. The connected shift-four
and shift-one checks passed all nine protected boundaries
and detected all nine intentional wrap errors.

| T4 virtual instructions per thread | Forward | Middle | Inverse | Total per square including carry |
| --- | ---: | ---: | ---: | ---: |
| Rounded | 1,227 | 2,944 | 1,215 | 9,393,111,552 |
| Fewer barriers | 1,225 | 2,940 | 1,213 | 9,381,577,216 |
| Plus register exchange | 1,130 | 2,940 | 1,114 | 9,101,869,568 |

Each transform kernel covers \(11\cdot2^{17}\) threads.
Retain [770 instructions](gfn_inverse_scale.md#host-and-virtual-device-checks)
for each of \(8257\cdot256\) carry threads.
The exchange reduces the total virtual count by 3.100591%.
The two column directions together remove four 88 MiB
shared-memory transfers per square. Each direction adds
eight register shuffles and eight byte permutations per
thread. The three kernels together go from 16 block
barriers to four plus two warp barriers. The [three-way
driver](gfn_warp_t4.py) keeps the same global input and
output traffic and shares a 71,513,728-byte root table
between the signed engines.

A single low-priority M4 thread took 19.63 CPU seconds,
21.03 elapsed, peak RSS 369,328,128 bytes for the full
local replay. Earlier development probes included a failed
coordinate check and two compiler checks that caught the
local array. The independent checks and preliminary probes
are additional to the full replay. The [receipt verifier](gfn_warp_replay.py)
pins both 41-file source manifests and independently
recomputes the 3,197-bit exponent schedule.

~~~text
four 74f4b3644bb0119246e3002f77bd702699bc1f55450ac680857e87ae2320a4f2
one  5e8108fbd1adf88f481fb23c0b052d9558b67ab82d842e745daaaa7621bf2bb4
~~~

## First T4 result and scalar follow-up protocol

The first device built both columns with a 128-byte stack
frame, zero spill loads and zero spill stores. The original
signed column control used zero stack bytes. Both versions
passed the same six-field endpoints and damage controls.
Against the rounded control the new code took **82.339759%
longer** including preparation and final export. It lost
all 72 slices to each control. Reject this implementation.

A [previous T4 probe](gfn_dither_columns_trial.md#native-result)
found that naming the registers individually removed
analogous frames. Try replacing the two 16-element column
arrays with named signed words throughout, retaining
the same ownership, shuffles, barriers, arithmetic and
order. Keep the middle kernel unchanged. Check all the
earlier gates, with independent full-width host and
connected results and the identical virtual work limit.
Require zero stack frames and both timing gates in the
new three-way shift-four trial before considering a
shift-one replication. The array failure remains in
the record. Use one free supervised T4 per comparison.

## Named words

The [scalar generator](gfn_warp_scalar.py) emits each of
the eight butterfly pairs as named members of a 16-word
record with compile-time depth and group. All directions,
including both sends and receives, use the same pairs as
above. At depth h the ordinary root index for group j is
\(a+(2^h-1+j)b\), for run start a and base b. The mirror
index is \((2^{h+1}+1-j)b-1-a\). This expands the same
signed choices as the original run. The middle pass uses
the previous implementation.

All 23,068,672 results, the corrupted-root test and nine
connected boundaries passed again. The virtual instruction
counts are 1,128 forward, 2,940 middle and 1,111 inverse
with the same shuffles and barriers. Including carry gives
9,094,660,608 instructions, 3.177338% below the rounded
control. The local run took 20.24 CPU seconds, 21.54
elapsed, peak RSS 369,377,280 bytes. The [new driver](gfn_warp_scalar_t4.py)
has these two 42-file source manifest digests.

~~~text
four 29555751a3628509dbe37a7f11a773f15a0a70f653c35e1eb87265d1997dc50e
one  5564c0162e1b289331b28e7b9f14ab1f6de9280fbef9c194cc7f0b2c000a8dd2
~~~

## Device receipts

### Array columns at shift four

Attempt `e63ced7101a248579152276480c2d44d`
had report SHA-256
`14cf5db48d68637acb149eba34a5fc038a49a377b5ad02e24a19909b781692ed`.
The build took 16.852 s, execution 244.726 s, receipt
276.404 s after the start. The runtime disappeared before
the account meter cleared. Two release-only passes on
the same receipt confirmed idle at 458.610 s. The 76
meter checks peaked at 1.32 CU/hour. Including reconciliation
gave .168157 CU elapsed equivalent and zero metered CU.
Initial M4 supervision took 32.70 CPU seconds and release
reconciliation 1.53 CPU seconds.

| Time for 4,705 steps, ms | Original | Rounded | Array |
| --- | ---: | ---: | ---: |
| Arithmetic | 26,458.667 | 26,174.082 | 47,762.353 |
| Actual charges | 26,510.667 | 26,223.853 | 47,816.511 |
| Common peaks | 26,526.368 | 26,241.783 | 47,830.054 |

Independent rational reconstruction of all 119 output
lines confirmed the order, bit counts and total costs.
The continuation averaged 6.216236, 6.172556 and
10.412442 ms/step. The second half of the continuation
slowed by 5.2274%, 5.5560% and 1.5984%. Leaving out
any one block gave 80.64–84.41% more arithmetic time
than rounded. The two controls and the new engine used
the same inputs in each adjacent comparison.

### Named words at shift four

Attempt `8b8cc7336a9d4823a8e99e4240d2bbb8`
had report SHA-256
`0ceae5a6ce16373edb3e1a837102ca14f5f74384e82b47794ed1c1d69a92a9b0`.
The build took 17.372 s, trial 223.793 s, receipt 254.580 s,
confirmed idle 255.243 s. The 67 meter checks peaked at
1.32 CU/hour, .093589 CU elapsed equivalent, zero metered.
Both columns now had zero local bytes, stack and spills.
Forward used 63 registers and inverse 62 with two blocks
per SM. Middle used 80 registers with three blocks.

| Time for 4,705 steps, ms | Original | Rounded | Named words |
| --- | ---: | ---: | ---: |
| Arithmetic | 25,890.337 | 25,572.181 | 25,111.634 |
| Actual charges | 25,949.306 | 25,626.924 | 25,168.721 |
| Common peaks | 25,962.910 | 25,644.755 | 25,184.207 |

The named variant saved 3.008115% against original and
1.787973% against rounded including actual charges. Common
peak savings were 2.999287% and 1.795873%. Wins were
72/72 and 64/72 by slice, 12/12 and 11/12 by block.
Against rounded, mixed, plain and continuation gains were
1.942462%, 1.482898% and 2.355064%. Running first in the
pair saved 2.183259%, running later saved 1.416416%.
Leaving out any block gave 1.72105–1.99686% arithmetic
savings. All six order groups were favorable. An independent
exact-rational replay agreed. Within the continuation the
last two blocks took 5.6314%, 5.8453% and 5.6712% longer
than the first two respectively. Treat throughput transfer
as conditional. This passes the gate for a fresh assignment
at shift one.

### Named words at shift one

The reversed trial `edea44c120954486aac5b38336d31b55`
had report SHA-256
`b13d32208fa9d3c7fa3c7310540143982f1eac9656ffc4f58df5420ce4c29f1a`.
The build took 18.111 s and execution took 222.623 s.
The signed kernels had the same register counts and
occupancy as on shift four and zero frame, spill and
local bytes. Both named-word trials passed all 16
damage controls, GMP seed checks and the independent
six-field comparisons at all twelve timed endpoints.

| Time for 4,705 steps, ms | Original | Rounded | Named words |
| --- | ---: | ---: | ---: |
| Arithmetic | 26,872.766 | 26,592.066 | 26,027.553 |
| Actual charges | 26,924.031 | 26,638.574 | 26,076.239 |
| Common peaks | 26,925.501 | 26,644.800 | 26,080.288 |

Actual savings were 3.148830% and 2.110978% respectively.
Common peak savings were 3.139080% and 2.118659%. All
12 block comparisons won against each control, with
72/72 and 69/72 individual slice wins. Against rounded,
mixed, plain and continuation gains were 2.179936%,
1.997909% and 2.168146%. Running earlier within a pair
saved 2.631319%, later saved 1.609884%. Leaving out one
block at a time gave 2.088909–2.220488% arithmetic
savings. Late slowdowns were 3.638051%, 3.524006% and
3.311193%. The same independent rational replay matched
the 119 output lines, schedule, costs and resource checks.

The receipt arrived at 251.286 s. One release-only pass
after the controller timeout confirmed idle at 336.497 s.
Across 78 meter checks the peak was 1.32 CU/hour, .123382 CU
elapsed equivalent and zero metered. All three experiments
together used .385128 CU elapsed equivalent including meter
lag and **zero metered CU**. A final status read showed
zero assignments and zero hourly rate.

## Projection at equal discovery odds

Use the [pooled screen and proof budget](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
and the [cost calculation](gfn_inverse_price.py). Keep the
3,271,642 measured 44-bit survivors, the intended list
of 1,653,856, the conditional 83-bit paid cap of 1,578,477
and 3,144,414 retry starts in the nominal scenario. Each
retry is charged for a checkpoint span with a 5% premium.
Screening and reserves for confirmation, proof, independent
verification, recovery and audit remain in the total.

For each control and phase start at the higher of its prior
price and largest observed block mean. For each of the six
measured intervals across both trials take the new-to-control
ratio of mean times and the ratio of interval block peaks,
separately. For each phase use the largest control price
times its corresponding ratio or the absolute measured peak,
whichever is higher. Include 23.203218 ms preparation and
7.853344 ms export ceilings. The largest measured new mixed
and plain block means were 6.121224733 and 5.713517061 ms.
The controlling ratios in both phases are from the rounded
shift-four interval means, .985502552 and .985171018.
The resulting step prices are **6.323952336 ms mixed and
5.984668026 ms plain**, rounded here to nine decimals.
The nominal charge is 107,146.401 primary, 1,162.898
retries, 119.126 fixed and 1,574.526 screening T4-years.

| Assumed density | Paid cap | Retry starts | Modeled success | Previous T4-years | New T4-years | Saved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,578,477 | 3,144,414 | .50008795832 | 111,472.349 | **110,002.951** | 1.318173% |
| .99 | 1,594,479 | 3,176,214 | .50008806475 | 112,582.321 | **111,097.320** | 1.319036% |

The independent replay agreed to six decimals in both
scenarios. The nominal difference is 1,469.398 T4-years,
a 1.013358× speedup at the same modeled odds. Relative to
the [older 117,183.784 estimate](gfn_grid_trial.md#updated-50-cost-projection)
the total reduction is 6.12784% or 1.06528×. This
comparison prices the whole selected list with the new
rates once.

The arithmetic timings come from two assignments on two
bases with 9,410 timed steps per engine. Slices within a
run share device conditions. The late slowdowns exceed
2% on both assignments. A uniform 1.39615% increase in
the new phase prices alone would absorb the nominal
advantage. A longer test needs matched controls after the
rates stabilize. Deep candidate supply, prime density,
dependence, hardware fault and throughput assumptions
still apply. These trials completed zero full prime tests.

## Reproduction

Run on one low-priority M4 thread. The first two commands
are local arithmetic tests. The last two verify archived
device results offline, including source, calibration, budget
and release. The final joint replay took 1.45 CPU seconds
and 1.56 elapsed with peak RSS 77,676,544 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_exchange.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_scalar.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_replay.py four e63ced7101a248579152276480c2d44d
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_replay.py --scalar four 8b8cc7336a9d4823a8e99e4240d2bbb8 --replication edea44c120954486aac5b38336d31b55
~~~
