# A 130-epoch schedule for the 11-field parity square

## Protocol before physical replay · December 22, 2026

The current K path uses 142 epochs and 141 grid barriers. Each
internal square transforms 128 tiles in place. Perform one inverse
tile, the preceding carry and the forward two tiles earlier in each
steady epoch. At startup invert all of tile 127 in the free forward
positions to supply the wrap. Use 512 lower lanes for 18 wide
inverses and 22 wide forwards. Keep the 32 carrying upper halves
in blocks 8–39. Use 256 upper lanes in blocks 0–7 for eight narrow
inverse tasks in fields nine and ten (zero based). Retain every
existing field, middle, carry, scale, root bank, redraw and exit.
An earlier [different kernel](gfn_ring_position.md) benefited from a
similar split. Its timing is ineligible here.

At the earlier compiled K role prices a preliminary estimate places
peak boundary work about 5% lower, aggregate work less than 1% lower
on two metrics. The first 312,013,152 eligible steps per primary
are about 84,700 modeled T4-years. A 1% reduction there is worth
roughly 847 years. No timing credit from operation counts.

* Freeze the narrow lane map at u XOR (53 × (u AND 8)). Validate
  both strides, partners, root addresses, shared-bank conflicts,
  sectors and alternatives. Independently decode the padded table,
  check the whole dependency graph, narrow addresses, bootstrap,
  carry and output coverage, and reject damaged assignments.
  Compare the peak and total work including inactive lanes. Check
  table size, barrier participation and storage. Account for extra
  root and idle work.
* Test an actual generated K kernel. Exercise both multipliers at
  d = 484 in a full shuffled host replay with UBSan. Compare every
  word with independent natural-order transforms, the integer oracle,
  two wrap cases, checkpoint corruption and restart. Use both d = 484
  and d = 538 for device compilation. Require both sizes to retain
  the standalone kernels and virtual synchronization counts. A native
  timing candidate must pass stack, spill, register, occupancy,
  addressing and arithmetic checks and preserve an advantage on the
  complete slice peak proxy. Report negative results and compiler
  limits explicitly.
* One low-priority local thread. Use existing offline compilers.
  No new cloud allocation, GPU usage, 43-bit screen or held-out
  labels. Retain the exact 42-bit policy, fees, proofs and odds.
  A time reduction will require matched device measurements.

## Refinement after the first native build

All four first split pipelines fit without spills. The new narrow
mapping nevertheless produced several signed divisions in the
shared prologue. The estimated wide inverse moved from 32 to 38
wait sites and the forward from 35 to 39. Before selecting a
schedule compare two variants. Make the nonnegative ranges in the
dedicated narrow branch explicit to the compiler. Then in a second
variant also share one inverse body across the two packet sizes,
keeping separate counted barriers and both storage regions.
Verify that the compiled mapping and trigger still refer to the
correct lanes. Reject any spill, invalid arithmetic or increased
peak visits, spacing or waits at either length against K. Compare
aggregate work as a separate diagnostic and report any regression.
Compile the d = 484 test first and extend any qualifying variant
to d = 538. Also try postponing narrow address preparation until
its branch in the dedicated version if live state still limits it.

## After comparing the four dispatches

All four d = 484 variants increased the 130-epoch peak wait count
by 4.83% or more. The carry now has an extra block test every
epoch. Instead allocate high bytes 128–254 to narrow inverse
tiles 0–126, with 255 idle everywhere. This moves the narrow
role decision onto the idle branch of the ordinary carry. Check
the unbounded, range-bounded and deferred versions with this
encoding. Also test a direct encoding where block and field are
recovered from the low bits of the wide inverse task on the
same block. Use the same arithmetic, resource and timing gates.
A positive result must include an independent replay.

## Result · December 22, 2026

Keep one placement for device timing. The [late version](gfn_discovery_split.py)
packs the narrow tile into the high byte and makes the compiler
recover the block and lane on the narrow branch. Only this version
passed all three complete-interval peak comparisons. It still has
more aggregate wait sites. The compiled results justify a matched
timing trial. Keep the current 95,750.485438 modeled T4-years for
.500088989126348 conditional delivery until independent measurements.

### Dependency bound and arithmetic

Each group advances at most one tile per epoch in increasing order.
An inverse must precede its first carry and a forward must follow
its last carry. This gives **130 epochs as a lower bound** under
these rules. The construction attains it. It uses 129 grid barriers
instead of 141, a reduction of 8.510638%. Breaking this bound requires
changing at least one dependency or permitting more work in an epoch.

The lower 512 lanes of blocks 0–17 invert 18 half-fields on tiles
0 through 126. In those epochs the first 256 upper lanes of blocks
0–7 invert eight packets of eight columns in fields 9 and 10. Blocks
18–39 invert all of tile 127 at epoch zero, wait one epoch and
then forward tiles 0–127. Their lower lanes handle those columns
while the upper halves of blocks 8–39 advance tiles 0–127 in epochs
1–128. The high byte is 0–127 for carries, 128–254 for narrow
inverse tiles 0–126 and 255 for idle. The narrow and wide columns
occupy disjoint shared arrays with barriers 3 and 1. Barrier 2
initializes the first carry. All active groups contain whole warps.

The padded table is 24,320 bytes with SHA-256
`069b28bc7c01f385f15425a91b496ac507201f25bbca60f38324b2d871a2649c`.
The address check found 2,308 wide inverses, 1,016 narrow inverses,
2,816 wide forwards, 76 idle lower assignments and 4,096 carry
advances. Every packet precedes every consumer, including the
rotated last two columns of the preceding row. Peak live half-fields
drop from 89 to 88. Their cumulative count rises from 11,033 to
11,242. The decoder rejected 65 altered original schedules and
97 encoded schedule changes.

The [independent lane check](gfn_discovery_split_lanes.py) checked
both strides, the XOR-16 exchange, both directions, all 512 shared
requests and four 32-byte data sectors per warp access. Of the 16
odd coefficients from 33 through 63, 53, 55, 61 and 63 eliminate
bank conflicts in both directions. The earlier lane map had 128
conflicts per 256 requests in each direction. A wide inverse uses
224 root sectors against 336 for a pair of narrow inverses. The
additional 56,896 requests represent 1,820,672 bytes per boundary
before cache reuse.

The d = 484 host replay under Clang UBSan ran both the first
placement and the late placement. **Each** matched 46,137,344
inverse and carried words for multiplier 1 and the same count for
multiplier 3. The final scheduled forward matched 23,068,672
separately transformed words. The two natural-order squares and
integer checks passed. Each run also checked two 25,165,824-word
restarts with three parity faults rejected per restart, both wrap
draws 1212 and 1220, five damaged transfers and 636,298 cases where
nearest-only recovery fails. This exercises the shuffled CPU
implementation. Physical device ordering remains to be tested.

### Compiled work

The [native audit](gfn_discovery_split_native.py) rebuilt the
staged sources from the archived parents. It checked twelve linked
sm_75 images, both disassemblies, their scheduling controls, the
embedded table and all six shared nonpipeline kernels. It normalized
the build-specific tag in twelve symbols for the binary hashes.
The original and late builds both use 64 registers per lane, 1,024
threads, 65,536 dynamic shared bytes, zero stack and zero spills.
Static capacity is one block per SM. The runtime must verify that
all 40 blocks are resident. Both multipliers and both d = 484 and
538 gave identical role counts for K, original split and late.

Per boundary, visits count warp instructions. Spacing sums encoded
issue distances. Waits count nonzero dependency masks. The sum
adds the work across all blocks. The peak charges 40 times the
heaviest block in each epoch. Both include idle paths and loop
overhead. The first comparison omits grid polling.

| Work | Warp visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| K sum | 85,994,176 | 188,872,480 | 4,302,208 |
| Late sum | 85,868,192 | 188,349,344 | 4,444,096 |
| K peak | 95,080,560 | 203,722,280 | 4,665,440 |
| Late peak | 89,990,600 | 192,571,480 | 4,565,120 |

The complete interval includes both exterior transforms, the last
carry and every middle. Positive percentages are lower modeled work.

| d = 484, 1,584 steps | Peak visits saved | Peak spacing saved | Peak waits saved |
| --- | ---: | ---: | ---: |
| First split | 3.273261% | 1.527132% | −3.133927% |
| Bounded | 3.176720% | 2.968841% | −4.154125% |
| Deferred | 3.176462% | 2.725191% | −3.040589% |
| Shared body | 0.364662% | −0.274098% | −9.203350% |
| High byte | 3.378372% | 1.722751% | −3.133927% |
| High byte with masks | 3.281521% | 3.239376% | −3.105888% |
| High byte with low-bit ID | 3.281728% | 3.239666% | −4.227458% |
| High byte with late IDs | **3.284696%** | **3.366829%** | **1.352355%** |

The [independent peak calculation](gfn_discovery_split_mixture.py)
prices each block before taking its epoch maximum. Give visits,
spacing and waits fixed nonnegative weights \(v,s,w\), with at
least one positive. K has one possible maximizer vector in 16 epochs
and two in each of the others. The two alternatives differ by
\(16(47,10,-3)\) in all 126 epochs. Hence K is linear on both sides
of \(47v+10s=3w\). Late is a sum of maxima of linear forms, so is
subadditive and positively homogeneous. Any bound of the form
late ≤ r K that holds on the generating rays of each cone also
holds for all nonnegative combinations in that cone.

The three axes and the two rays (3,0,47) and (0,3,10) suffice.
The last two give savings 2.482941% and 3.007574% at 1,584 steps.
The worst saving is the wait-only price, **1.352355%**. The
corresponding minima at 1,537, 33 and 32 steps are 1.352331%,
1.315292% and 1.314106%. This bound applies only to fixed prices
on the peak measure. The aggregate measure at 1,584 steps gives
0.086365% and 0.165368% savings on visits and spacing, with a
**2.011187% increase** in wait sites.

### Grid and memory sensitivity

Every successful cooperative barrier with no repeated spin costs
548 visits, 2,211 spacing units and 71 waits per block on both
builds. This changes 8,928,120 successful block arrivals to 8,168,280
over 1,583 boundaries. Each repeated spin costs another (12,50,1).
With one successful poll the peak savings become 3.386891%,
3.553474% and 1.718976%. Aggregate savings become 0.261153%,
0.481855% and −1.446044%. Relative to K, 31,689 more spins per
boundary, about 6.14 per new block arrival, would erase the
aggregate spacing advantage. With no repeated spins the extra
107,808 aggregate wait sites erase 1,584,416 units of spacing
at a marginal cost of 14.696646 units per wait. Excluding the
successful polls entirely lowers that break-even price to 3.686964.

The fully associative [LRU diagnostic](gfn_aligned_octet_lru.py)
uses adjacent narrow packets as one logical half-field. It includes
the seam and draws. For grouped reads at 3, 3.5 and 4 MiB, data
and draw traffic falls by 755,088, 663,200 and 387,072 sectors.
For striped reads the reductions are 600,064, 387,072 and 234,896.
The model omits roots, parity, hardware cache organization, instruction
cache pressure and actual warp ordering. Keep the root request
increase separate. Elapsed device time is unknown.

### Matched timing experiment

The [local preflight](gfn_discovery_split_t4.py) generated a
39-file trial on the previously identified composite d = 484.
The old warm-up and K share the same verified table to fit both
distinct schedules into constant memory. K and replacement R
share all transform and exit kernels, roots and buffer addresses.
The worker import, exponent, CUDA syntax, 27 virtual device entries,
table references, timing controls and 15 damaged receipt checks
passed. The integrated trial still requires a native device build.
Its source manifest is
`2bbfc8f759111e8106ada4fc29317813012db35dff93eaa8d8b7573c6faf8afc`.

Use the [matched trial protocol](gfn_discovery_resident.md#matched-t4-protocol-before-allocation--december-22-2026)
with 1,024 threads and at most 64 registers in **both** arms.
The four 1,584-step intervals after the 28-step prefix use two
draws each, restoring at 1,612, 3,196 and 4,780. Require word and
parity agreement on live and restored results, GMP normalization
against the twelve-field chain to 6,364, both wrap controls and all
seven damaged inputs. Warm in KR, RK order and score KR, RK, RK,
KR, KR, RK. Require at least five wins and 0.5% pooled improvement
on both clocks, positive improvement in each block, order, half
and single omission, ≤2% drift per arm and temperatures ≥74 °C.
Require the [42-bit price](gfn_discovery_resident_price.py) to beat
matched and historical K at rates 1, .99 and .95 with the worst
group ratio, slowest absolute step and adverse overheads. Require
a separate confirmation before assigning any planning credit.

The base case uses 1,591,069 primaries, 3,169,437 retry grants and
322,930,246,719 windows. The 312,013,152 eligible steps per primary
at 5.386190571241010 ms account for 84,730.4793 modeled T4-years.
If that time falls by 1% with common overheads, the full price falls
by 847.304793 years to 94,903.180645 (0.884909%, 1.008928×). A 3%
reduction would save 2,541.914379 years (2.654727%, 1.027271×).
These are synthetic sensitivities. The calculation uses the original
controller and includes its discovery, proof and verification charges.
Candidate yield, survival, incident rates and sustained throughput
remain assumptions.

### Reproduction

Use the [offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources).
Stage into an empty directory. Build in the single-core Debian 13
ARM64 guest with g++-13 13.3.0, NVCC 13.0.88 and CUDA 13.0.2,
then copy the built directory back for the two native audits.

~~~text
gfn_discovery_split_lanes.py
gfn_discovery_split.py
gfn_discovery_split_native.py stage TRIALS
gfn_discovery_split_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
gfn_discovery_split_native.py audit TRIALS
gfn_discovery_split_mixture.py TRIALS
gfn_discovery_split_t4.py
~~~

The final two-placement arithmetic replay used 35.61 CPU seconds,
the native audit 2.98, the mixed-price check 1.03 and the paired
preflight 4.04. Timed development and final host checks totaled
100.64 CPU seconds on a low-priority M4 thread, peak 351,879,168
bytes. Twelve linked builds used 40.12 guest CPU seconds, peak
352,772 KiB, excluding guest setup. The one-core 1 GiB guest was
removed. Zero GPU or Colab use. The 43-bit outcomes and reserved
five-set labels 7–15 stayed sealed. No new qualifying prime.

## Matched T4 result · December 22, 2026

Retire this replacement. On the known composite d = 484
(100,094,048 decimal digits), R won two of the six scored
comparisons. The [offline receipt check](gfn_discovery_split_receipt.py)
verified the preregistered 39 files, the archived report, the
compiler command and the zero-balance release. The report SHA256 is
`a7cca5771f6e41188a8d5632576ec132ddcc203a63d9d7c1d4305614ed67b950`.

The Tesla T4 had 40 SMs. For multipliers 1 and 3, both schedules
used 64 registers, 65,536 shared bytes and one cooperative block
per SM, with zero stack and spills. All eight live and cold comparisons
matched 23,068,672 words and 2,097,152 parity entries apiece. The
independent reference through step 6,364, the three restarts,
warm-up controls and wrap checks passed. Each arm contributed 9,504
scored steps. Positive time changes below mean slower execution.

| Clock | K ms | R ms | R time change |
| --- | ---: | ---: | ---: |
| GPU | 37,567.573730 | 37,625.024416 | +0.152926% |
| Host | 37,566.871626 | 37,624.330555 | +0.152951% |
| Host with redraw, export and restore | 37,802.152333 | 37,864.216709 | +0.164182% |

GPU changes by consecutive block were −0.053550%, +0.203870% and
+0.311265%. The K-first and R-first changes were +0.291172% and
+0.014985%. Re-adding the recorded durations as integer nanoseconds
with any one whole block removed still gives +0.074301% to +0.257563%.
Individual differences range from −0.434% to +0.600%. The three blocks
came from one device run. They give limited information about the
long-run magnitude or sign. Scored readings covered 630–1,140 MHz
and 76–77 °C, with half-to-half drift below 0.91% on both clocks.
The trial missed the 0.5% pooled improvement and five-win gates.
The peak work bound omitted aggregate contention and actual waits.
No specific cause of the timing result has been established.

One free allocation used 17.517592 seconds to build and 439.338704
seconds to run. The report arrived 470.023303 seconds after request.
The assignment disappeared before the account meter cleared.
Reconciliation under the original lock confirmed idle at 617.470742
seconds including 147.447439 seconds after report receipt. The 122
supervisor checks passed. The ceiling estimate was 0.226406 CU,
and the measured paid charge was **0 CU**. The supervisor used
55.31 host CPU seconds, peak 249,069,568 bytes. The final offline
check used 1.13 CPU seconds. Replay with the same offline prefix
and `gfn_discovery_split_receipt.py`. No additional screening or
planning credit. Keep K at 95,750.485438 conditional T4-years.
