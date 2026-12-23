# Testing two resident banks for each cooperative column block

## Protocol · December 22, 2026

The [two-slot assignment](gfn_family_column_slots.md) permits at most
two sets of roots per block at every epoch. Compare three kernels
on the public d = 484 arithmetic fixture. K uses the original job
order and reads global tables. D uses the new job order and reads
global tables. S uses D's order and stages both spans of each of its
banks once per launch. Each call pays its own preload and block
barrier. All three use the same work and root addresses. Rotate
input and parity allocations by dispatch position. Include the same
middle, endpoint, draw and parity work in every clock.

The [generator](gfn_family_column.py) uses the original integer
operations with a deduced bank type. S reads a compact bank with
twin offset 560 instead of 279,712. The two new banks start at
45,504 and 49,872, leaving 11,296 bytes free. The two dispatch
tables total 48,640 constant bytes. The emitted direct table
shares the remapped bytes with the staged kernel. D ignores both
the selector bit and tag. K and D have 2,549 static PTX sites and
S has 2,591 with the Clang grid-sync stub for both multipliers.
The 29 global 16-byte load sites move to shared reads, as do six
8-byte and two 4-byte sites. Clang split each preload vector into
two 8-byte transfers. Native code determines actual transfer widths.

The archived K machine listing has 19 forward and 21 inverse root
load sites per warp for a total of 1,802,240 sector requests
before cache. There are only 1,507 distinct global sectors for all
eleven prefixes. A meaningful speedup depends on load latency and
scheduling. If a gain transferred to every eligible primary step,
30 microseconds would save 469.33 T4-years at fixed quota. A one
percent campaign decrease would require about 61 microseconds per
step. These are sensitivities at current odds.

The [host check](gfn_family_column_host.py) ran with undefined
behavior checks. It matched 24,960 intermediate bank images,
5,632 routed jobs and 92,274,688 signed outputs including both
multipliers. All 44 damaged roots changed a result. It resets
each synthetic row segment. The connected pilot must also check
full carry, wrap, parity, re-entry and repeated launches.

### Decision before timing

Use one zero-balance supervised T4 with a 115-second window and
the existing lease watchdog. [The pilot](gfn_family_column_t4.py)
checks native stack, spills, register capacity, shared allocation
and one-block residency before timing. Compare K machine
instructions against the archived d = 484 build. Require four
oracle checks, both witness wrap directions, all seven damage
probes, and exact comparison of all 23,068,672 words and
2,097,152 parity bytes at every commit. Keep all three methods
for each slice. After the 28-step initialization, use one warm
cycle followed by two scored cycles. Each cycle includes all
six orders on mixed 33-step and plain 32-step slices with
alternating phase order. Use separate CUDA and host clocks.
The byte checks and restoration are outside the clocks.

To justify replication, require a saving of at least 30 µs per
step against K on both clocks in each phase, at least nine wins
in twelve, and positive mean differences in both chronological
halves and both relative orders. For S, also require a positive
mean, the same subgroup signs and win counts against D. Retire
a failing change. Require separate independent sustained trials
and full retry and recovery accounting before crediting a gain.

Source manifest
`3ad8a41f70398fbf7d4932cb8d0c463e44d656219e5fef8d889a92435c614f9f`.

## Initial T4 result · December 22, 2026

S passed the timing thresholds. Two unresolved machine-code
checks prevent promotion. D failed the timing thresholds. Keep
the [conditional campaign price](gfn_discovery_fingerprint.md#where-a-full-percentage-point-could-come-from)
at **95,411.991247 T4-years** for 1,582,313 primaries and modeled
delivery probability .500089126765061. This fixture measures
arithmetic on a known composite.

### Measured time

The three methods completed 36 matched slices. Each executed 594
mixed and 576 plain steps after initialization. The scored cycles
cover 396 mixed and 384 plain steps per method. Each comparison
below gives paired savings in microseconds per step. Positive values
favor the second method. Wins agree across the two clocks.

| Phase | Pair | GPU | Host | Wins out of 12 |
| --- | --- | ---: | ---: | ---: |
| Mixed | K − D | −13.895 | −26.157 | 4 |
| Mixed | K − S | 138.219 | 138.159 | 11 |
| Mixed | D − S | 152.115 | 164.316 | 12 |
| Plain | K − D | −16.106 | −16.078 | 6 |
| Plain | K − S | 156.150 | 156.187 | 12 |
| Plain | D − S | 172.255 | 172.265 | 12 |

Mean GPU time fell from 3,166.143 to 3,027.924 µs mixed
(4.366%) and from 3,167.921 to 3,011.771 µs plain (4.929%).
An independent integer sum of the nine-decimal millisecond
records reproduced the paired means and wins. K − S on GPU
averaged 119.842 µs mixed and 97.055 µs plain with K first,
156.597 and 215.245 µs with S first. All four scheduled subgroups
favored S against each control on both clocks. Omitting any
one scored pair left at least 129.316 µs mixed and 147.680 µs
plain against K across the two clocks. In mixed cycle 1 at
offset 330, D's host time exceeded its GPU time by 4.883 ms.
The table includes this observation. Scored sensor readings
spanned 795–900 MHz and 51–54 °C.

### Verification failures

The four oracle checks, two witness directions, seven deliberate
faults and complete signed word and parity comparisons passed.
All six cooperative kernels passed the one-block residency check
with 65,536 dynamic shared bytes and zero spills or stack.
The compiler used 48,640 bytes of user constant memory.

| Native profile, both multipliers | K | D | S |
| --- | ---: | ---: | ---: |
| Registers per thread | 64 | 64 | 60 |
| Compiler constant bytes in cmem[2] | 16 | 8 | 16 |
| Static instruction sites | 2,664 | 2,664 | 2,688 |
| Global 128-bit load sites | 43 | 43 | 1 |
| Shared 128-bit load sites | 1 | 1 | 45 |
| Global byte-load sites | 4 | 4 | 20 |
| Global byte-store sites | 1 | 1 | 1 |

The original verifier stopped at the expectation of four
`LDG.E.U8.SYS` sites in every kernel. The archived S1 and S3
profiles have twenty each. The extra sixteen could reflect the
preload copy. The saved counts lack instruction addresses and
execution paths, so their origin and dynamic cost remain open.

The second failure concerns the K control. D's two instruction
digests match the archived K kernels. K's own digests differ.
The following prefixes identify the complete SHA-256 values
printed by the [replay](gfn_family_column_t4.py).

| Multiplier | Archived K and observed D | Observed K |
| --- | --- | --- |
| 1 | `d932b8fda8594a3d` | `9922870e6d6966ed` |
| 3 | `296d402c369d0543` | `b450feec2ea90720` |

The archived kernels each have a single dispatch load at byte
offset 0x500 in the instruction stream. Adjusting that instruction
by the second table's 24,320-byte displacement alone failed to
reproduce either K digest. The archived K build used eight bytes
of cmem[2]. The pilot kept aggregate instruction counts and
digests, leaving the extra compiler constants and the exact
instruction changes unresolved.

### Replay and next test

The [report](<../experiments/short-transform-332268407/race/cuda-gfn-family-column-slots/1b316803898241b7b4479669c6079ff4/report.json>)
has SHA-256 `22b7e572d4fb2cea026baa325eac84a79a8c017e9174693e896a325b7e104b1a`.
The archived driver has SHA-256
`d05832bc884ecdc4abe3047fe11f2f19c80887dd503835571a327c2c6ffb65c8`.
For this attempt the verifier pins both digests and the original
manifest, checks the archived files and regenerates all twenty
other sources. It reports both failures and returns false for
both promotions. Future attempts require the current driver.
In-memory checks rejected 117 damaged samples covering the
receipt, sources, isolation of the original attempt, native
counts and registers, each missing slice and seven altered log
fields.

Use the [single-threaded environment](gfn_discovery_prefix42.md#reproduction)
with `--with google-colab-cli==0.8.1` for the local receipt imports.

~~~sh
python -B gfn_family_column_t4.py --verify 1b316803898241b7b4479669c6079ff4
~~~

Build 14.035 s, disassembly 1.090 s and trial 17.674 s.
The lease record (local file `budget.json`)
shows verified release at 42.719 s, fourteen meter checks,
.015663 estimated CU, zero billed and an idle release meter.
The local replay took 1.13 M4 CPU seconds and 1.46 elapsed,
peak 83,509,248 resident bytes on one low-priority thread.
The separate damage checks took 1.05 CPU seconds.

Retain the full native listings and compiler constants for the
next comparison. Diff K and D against the baseline instruction
by instruction, including scheduling words, dispatch addresses
and cmem[2] contents. Locate S's byte loads relative to the
preload barrier and epoch loop, then count reached sites on each
path. Repeat the balanced test on fresh inputs and draws with
the same timing thresholds. Campaign credit requires independent
sustained replication with restart, redraw and recovery costs.

## Fixed dispatch and typed preload · protocol before repeat

The [repeat](gfn_family_column_repeat.py) compiles the pilot again
for instruction comparison only, then builds a new executable.
Place the two tables in a single 48,640-byte object, K first.
K must now match both archived instruction strings exactly.
Check every byte of the linked constant3 images against the two
padded schedules in their expected orders. Bind the linked
instruction bytes and compiler constants to each listing with
the [native reader](gfn_family_column_audit.py). Recover all six
pilot digests before attributing its discrepancy to a compiler
choice. Distinguish physical byte sites, possible control-flow
paths and active lanes. The old S should have sixteen extra
sites before the first block barrier. Replacing its 16-byte
memcpy with two typed Root assignments should eliminate them.
Require four remaining global byte-load sites in every new kernel.

The signed host replay with the typed assignments matched 92,274,688
words, 24,960 lane images and 5,632 addresses and detected all 44
mutations. Clang emits two scalar 64-bit and one paired 64-bit
preload operations per staged kernel, 2,590 static PTX sites.
The native build must retain the original spill, stack, register
and occupancy limits. The isolated two-image packaging test
recovered the archived control bytes and rejected reversed tables.

Use one supervised zero-balance T4, maximum 115 seconds. Initialize
with 52 steps, preserving the first 29 exponent bits as the log
identifier. Begin the mixed samples at bit index 53, reverse the
six-order list and seed the draws with 20261222641 reduced to
32 bits. Keep the same two wrap controls and exact d = 484
fixture. This changes representations and slices while reusing
the public exponent. Keep all pass conditions and timing gates
from the pilot, including warmup exclusion. Check the paired
differences independently at the printed resolution and in
reciprocal orders with the third method in the same position.
The decision is whether to proceed to sustained validation.

Source manifest
`e4a4ba1e7fb77d7966abd157b5ba5e61b920fb45db1c58b20a9d621d43da9c24`.

## Fixed dispatch result · December 22, 2026

All six rebuilt pilot instruction strings matched the original
receipt. The two dispatch images in the linked constant3 section
had appeared in reverse source order. D occupied byte zero. K
loaded the extra 0x5f00 from constant2 and its dispatch moved
from PC 0x500 to 0x510 with changed registers. Of 2,664 sites,
2,544 differed at a fixed PC, including 1,386 stall and 304 wait
fields. This count includes code shifted by one instruction.
With a single array K exactly matches the archived code and D
differs solely by 24,320 shifted left 38 bits at PC 0x500 in
both multipliers. Both have the original eight constant2 bytes.

The original S has sixteen byte-load instructions at 0x270–0x360
before the first block barrier at 0x450. Four paths skip them.
The fifth, covering lanes 0 through 34 in each populated slot,
executes all sixteen. Typed copies use two 64-bit loads at
0x270 and 0x280. Both versions have four further byte sites
in the carry path. Each of 78 occupied slots makes 16 + 2
sector requests per first-span instruction and 119 for twins.
Totals per pipeline are **31,746** and **12,090** 32-byte
requests before caches. These exceed the ideal single-vector
count of 10,686. An independent reader replayed the active
predicates over 40,960 threads, checked both dispatch images
and all twelve text sections. Scheduling also changed after
the barrier. The experiment measures the full staged design.

| Clock and phase | K µs/step | D µs/step | S µs/step | K − S | D − S |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPU mixed | 3171.445 | 3166.213 | 3011.986 | 159.459 | 154.227 |
| Host mixed | 3172.332 | 3170.211 | 3012.999 | 159.334 | 157.213 |
| GPU plain | 3157.727 | 3139.283 | 3013.909 | 143.818 | 125.374 |
| Host plain | 3158.526 | 3140.023 | 3014.556 | 143.970 | 125.466 |

S won every scored comparison on both clocks against both
controls. The [independent recount](gfn_family_column_recount.py)
gave **5.027967%** and **4.554479%** less GPU time than K.
Every reciprocal-order pair favored S, including the weakest
mixed and plain pairs at 108.721 and 73.627 µs/step against K
across clocks. D won 7/12 in both phases and fails the gate.
All four oracle checks, both wrap controls, seven damage tests
and 36 bitwise slice checks passed. Temperatures during scoring
were 52–55 °C. A 159.459 µs advantage on every eligible mixed
step would save 2,495 modeled T4-years before changed fees.
Keep the 95,411.991247 estimate until sustained independent tests.

[Report](<../experiments/short-transform-332268407/race/cuda-gfn-family-column-repeat/251b8337c31e4aea92d58e5782a895b8/report.json>) SHA-256
`93bcb417689f390a7d0bb4c135440ad764c251dead16c6b22ea4785a63b8f2b1`.
Reference and repeat cubins
`13bcf951a0434a4b0f3b96f375bedd53f5ccf32a8739b000d7e83ad6cb11f2f8`
and `7c6b3ee1c1fb50c4ba69b120f049a77be77fc6f51258ef3dc082f10f07a7e762`.
Builds 13.108 and 11.976 s, trial 18.900 s, verified release
67.177 s, 18 meter checks, .024631 estimated and zero billed CU.
Fresh idle meter. The low-priority M4 controller including preflight
used 11.83 CPU s, peak 207,568,896 resident bytes. The typed host
replay used 4.01 CPU s and 193,052,672 bytes.

~~~sh
python -B gfn_family_column_host.py --typed
python -B gfn_family_column_repeat.py --verify 251b8337c31e4aea92d58e5782a895b8
python -B gfn_family_column_recount.py "$REPORT"
~~~

## Sustained mixed comparison protocol · December 22, 2026

**Before allocation.** Use the [connected driver](gfn_family_column_connected.py)
on the same known composite with d = 484. The two-arm log calls
staged S “R”. Pass only if the linked code for K and S at both
multipliers matches all four archived instruction hashes, the
constant2 bytes and both 24,320-byte schedules from the repeat.
Check zero spills and stack, 64 K and 60 S registers per thread,
1,024 threads per block, 65,536 dynamic shared bytes and one
active block on each of 40 SMs. A separate [CUDA translation
unit](gfn_family_column_link.cu) isolates the tables. Host
functions return the four launch handles. Global constant
pointers created duplicate device entry declarations in Clang.

Use the [connected arithmetic and timing protocol](gfn_discovery_resident.md#matched-t4-protocol-before-allocation--december-22-2026).
Start the independent twelve-field reference at 3. Require the
seven damaged inputs, two warm draws at step 28 and exact live
and recovered results for both draws at steps 1,612, 3,196,
4,780 and 6,364. Restart from the second draw at each internal
boundary. Each block runs 1,584 mixed steps with 800, 812, 801
and 800 triplings respectively. Each comparison covers 23,068,672
words and 2,097,152 parity bytes. After GMP verification, store
two [canonical half digests](gfn_family_column_digest.cuh) per
endpoint outside the timing interval. Require ten distinct values
and the independently calculated GMP pair at step 28.

Warm up KR, RK. Score KR, RK, RK, KR, KR, RK, totaling 9,504
steps per arm. Require all 18 scored readings at least 74 °C.
On both clocks require at most 2% drift per arm, at least five
of six wins, at least 0.5% pooled time saved and positive savings
in both halves, each order, each reversed pair and all single
omissions. Report inclusive elapsed time as well.

The [price check](gfn_family_column_price.py) uses the worst
grouped S/K ratio across clocks times 5.386190571241010 ms,
floored by the slowest absolute S rate. Take the larger setup,
publication, restoration and redraw costs across both arms and
historical reserves. Apply the change only to 312,013,152 mixed
steps per primary. Use the 82.6875-bit screen. Require savings
against both the historical and matched controls at relative
prime rates 1, .99 and .95. Require a second sustained run and
independent accounting before revising the 95,411.991247
conditional T4-year projection. Keep the reserved outcomes sealed.

The offline preflight found 23 main and four linked entries,
with 2,549 K and 2,590 S PTX instructions per multiplier.
The inherited parser rejected 25 damaged receipts. A synthetic
reader exercise reindexed the repeat's section names to the linked
names, recovered all four code hashes and rejected nine section
mutations. A synthetic 0.5% receipt passed and 13 damaged variants
failed. These are offline tests. Live compilation must supply
the actual four-kernel image.

One supervised zero-balance T4, 660-second limit including the
build, independent watchdog and verified release. The 43-file
source manifest is
`19b34edeb528b91220aae65f527dc7dad55d821abd2092c45c92e7c4785029b7`.

~~~sh
python -B gfn_family_column_connected.py
python -B gfn_family_column_price.py
~~~

## Reversed-order confirmation protocol · December 22, 2026

The [confirmation](gfn_family_column_confirm.py) requires the first
released receipt to pass the complete native, arithmetic, timing and
price checks. Use the same public input. Both runs require the same
four instruction strings, two tables and compiler constant images.
Also compare the linked module hashes. Use another zero-balance T4
under the same watchdog with a 510-second limit. Keep all timing
thresholds, and reverse every comparison. Warm RK, KR then score
RK, KR, KR, RK, RK, KR. Initialize the two warm representations with
20261222741 reduced to 32 bits, with both prescribed final draws.
Generate fresh independent tables at all eight visits.

Run the independent ordinary calculation from 3 through step
3,196 and check the two warm and eight live and restored images
in that prefix by direct comparison. The first run's verified
reference extends through 6,364. Use its canonical digests to
check *all* 18 images with a [second implementation](gfn_family_column_lift.cuh)
of the compact conversion. This uses a centered six-plane
reconstruction, checks all eleven residues and parity, and
normalizes by signed addition and subtraction. Require equality
for both halves at each of five endpoints in the exact visit
order. The last four pairs are marked PAIRED until the controller
checks their digests. This saves recomputing 3,168 identical
ordinary steps. The digests are specific to this input.

The new lift matched the old normalizer and direct GMP on 269
inputs. Seven exceptional residues and 25 damaged inputs were
rejected. A 2,097,152-digit synthetic record matched both
independently computed halves. A synthetic reversed experiment
matched the original at the 0.5% threshold. It rejected 34 damaged
receipts, including each of the 18 digest records in turn.

[Independent integer timing](gfn_family_column_connected_recount.py)
must reproduce both clocks and the slowest ratio and rate on
each run. Use the componentwise worst costs across the two
assignments. Require the same three yield checks individually
and together. Check the nominal total by [rational addition](gfn_family_column_bill_audit.py).
Report the weakest observed group and single visit differences
in milliseconds alongside proportional and zero transfer.
These sensitivities apply to the same 312,013,152 eligible mixed
steps. Keep the full 82.6875-bit screen and other charges.

Source manifest `510111b09bf36929e103da12b11610820e5fda14f6f4f79e04172d7557be3f14`.

## First sustained result · December 22, 2026

**All six pairs favored S.** On the known composite, the 9,504
scored steps per arm took 36,202.937988 ms for K and
35,497.980958 ms for S on the GPU. That is **1.947237%**
less time, or 74.175 µs per step. The host measured
36,202.322185 and 35,497.429935 ms. Including redraw, refresh,
publication and restore gives 36,401.566835 and 35,704.367246 ms,
a 1.915301% saving. Readings ranged over 645–1,125 MHz and
76–77 °C. The largest half-to-half drift was .604603%.

Exact comparison passed at both warm states and all eight live
and eight cold images. The independent ordinary path starting
at three took 269.773 seconds. Three cold restarts reached step
6,364. All four native hashes and both schedules matched.
The independent timing recount found the weakest group was the
host clock in rounds 2–3, ratio 11,894,915,517 / 12,102,613,775.
The peak measured rate was 3.760187323 ms per step. The measured
setup and boundary peaks all fit within the prior charges.
The historical rate times the weakest ratio gives
5.293755794779 ms per eligible step. In isolation this would
save 1,446.094669 T4-years, or 1.515632% at nominal yield.
The .99 and .95 comparisons also pass. Await confirmation before
adoption.

The first allocation request `5fd52a82ced240ed863ff5f159a94cde`
timed out across a Mac sleep before the worker started. The
release and fresh usage meter were idle. Its conservative .397525 CU
elapsed allowance includes 1,046 seconds asleep, with zero billed.
A new attempt after the Mac returned to AC used an idle-sleep
assertion only for the life of its supervisor.

[Connected report](<../experiments/short-transform-332268407/race/cuda-gfn-family-column-connected/9a92e567d4394ca3adaa5c6e79f47597/report.json>) SHA-256
`ce09f2d6eb1cab254d01dc3eef394052c0cd4d1ac605495a80c77613f201aee6`.
Module `6ed8ed9d4ec739208335713632d0945083623638a25879fb85350ad8eff60d8a`.
Build 22.270 s, execution 456.993 s, report at 494.141 s,
91 meter checks, one timed-out poll on the same worker. The
endpoint disappeared before account usage updated. Locked
reconciliation verified release at 726.832 s, .266505 elapsed
CU equivalent, zero billed, fresh idle meter. Controller including
preflight and release retry used 133.23 CPU seconds, maximum
211,550,208 resident bytes.

~~~sh
python -B gfn_family_column_connected.py --verify 9a92e567d4394ca3adaa5c6e79f47597
python -B gfn_family_column_connected_recount.py "$FIRST_REPORT"
python -B gfn_family_column_bill_audit.py "$FIRST_REPORT"
~~~

## Can faster squares change the screening depth?

The [grid check](gfn_family_column_depth.py) bounds all 14
nominal upper bills using three previously verified pairs of
42-bit sums. The endpoints are 82.232432 and 83 bits. The
interior anchor at 82.6875 is the current cutoff. Each of the
15 full blocks has the same limit in every comparison. For the
last block, rank 3,418,894 exceeds the prior limit of 3,229,167
by 189,727, more than the maximum last block of 91,069 jobs.

The repeated bound adds the key at rank 3,418,894 per job.
For the distinct bound, each extra job extends the sorted suffix
toward cheaper keys. Its increments decrease, so linear interpolation
between successive anchors gives a lower bound. Use that lower
bound **before** taking the maximum over the two fee branches.
The exact quota, retry and setup charges apply at each cutoff.
The arithmetic saving subtracts the same amount per primary.
Shallower cutoffs with more tests can benefit more. Deeper cutoffs
with fewer tests lose ground.

With the historical boundary charges the current cutoff remains
cheapest among the 14 for any nonnegative saving below
**182.503618716 µs** per eligible mixed step. The first lower
bound to meet it is 82.625 bits with 1,583,510 tests. The first
timing ratio implies 92.434776 µs of credit and a gap of at
least 1.06595 T4-years. The check passed just below the limit
and declined certification just above it. Higher fees require
recomputing the threshold. Different final ranks, candidate-specific
discounts and intermediate depths need separate analysis.
An independent review reproduced the disjointness argument and
checked the closest rival against its earlier full inventory replay.

~~~sh
python -B gfn_family_column_depth.py 5.293755794779
~~~

## Confirmation and revised projection · December 22, 2026

The [second run](gfn_family_column_confirm.py) reversed each timing
pair on a fresh T4 and changed the random draws for the same known
composite d = 484. Each arm again scored 9,504 steps. Shared memory
won all six pairs on both clocks at 76–77 °C. The maximum drift
was .259665%.

| Clock | Control ms | Shared memory ms | Reduction |
| --- | ---: | ---: | ---: |
| GPU | 30,246.402832 | 29,581.380372 | 2.198683% |
| Host | 30,245.833220 | 29,580.840432 | 2.198626% |
| Host with redraw, checkpoint and restore | 30,471.855760 | 29,812.415269 | 2.164097% |

Three cold restarts again reached step 6,364. The ordinary reference
ran from 3 through step 3,196 on the second allocation. For the
remaining 3,168 steps it reused the first run's verified reference.
The [independent six-plane reconstruction](gfn_family_column_lift.cuh)
checks the signed value against eleven residues and parity. Both
warm images, eight live images and eight cold images matched the
first reference by canonical half digests. Offline controls included
269 valid vectors, 25 corruptions, a full-width synthetic digest
and 34 damaged confirmation reports. Across the two trials all
12 pairs favored staging, saving 2.061690% of GPU time and 2.028669%
of host time including boundaries.

Confirmation report SHA-256
`e3d3c71f4796d4a1e4c16bfa3e722c3a733221657185678c8918b1683d202a90`.
Source manifests for the first and second trials were
`19b34edeb528b91220aae65f527dc7dad55d821abd2092c45c92e7c4785029b7`
and `510111b09bf36929e103da12b11610820e5fda14f6f4f79e04172d7557be3f14`.
Build 22.017 s, execution 296.520 s, receipt 333.210 s and
verified release 583.202499 s. The 85 meter checks recorded
.213841 elapsed CU equivalent, zero billed and a fresh idle account.
The controller used 42.76 CPU seconds and 211,517,440 peak resident bytes.

### Native image comparison

The frozen confirmation driver's raw module equality assertion
failed. The second SHA-256 was
`c061acbe486a4318f05434c3afad100bedf960933ed75875453fc00778944882`.
The [final offline replay](gfn_family_column_review.py) verifies
both original report digests, releases, source manifests, kernel
listings and whole module hashes before comparing code. Rebuilding
in each original directory reproduced the corresponding raw image.
A third build in /tmp/compact supplied a control.

NVCC 13.0.88 with g++-13 on ARM64 used one core and 1 GiB in an
offline guest. The three builds took 5.35 s in a 76 s guest lifetime.
Run from each working directory containing the archived sources.

~~~sh
nice -n 19 /var/tmp/gfn-cuda/bin/nvcc -ccbin g++-13 -std=c++17 -O3 -arch=sm_75 -Xcompiler=-pthread -I. -Xptxas=-v --cubin gfn_family_column_link.cu -o "/tmp/$LABEL.cubin"
~~~

Only bytes [3169, 3177) of each 238,560-byte module varied. They
encode the source path CRC32 in a single internal symbol in .strtab.
The tags were `8b44f69b`, `cc6a5aa7` and `fe7d110a`. The replay
checks the exact tags, section type and bounds, absence from every
allocated section and program segment, then compares every other
byte. With those eight characters set to ASCII zeros the three
images have SHA-256
`82a856cd876d7a4cc55b3ab94354735fe7430428ba303a455548abbe3bc4f1ba`.
The archived reports and drivers retain their original digests.

### Cost at comparable odds

The [integer timing recount](gfn_family_column_connected_recount.py)
and [rational bill](gfn_family_column_bill_audit.py) agree with the
two-run calculation. The worst grouped ratio, 11,894,915,517 /
12,102,613,775, times 5.386190571241010 ms gives 5.293755794779 ms,
above the slowest observed absolute rate of 3.760187323 ms.
Use 201.054171, 8.930090, 11.726976 and 34.324597 ms for setup,
publication, restore and redraw respectively. The nominal reserve
increases by 67.107925 T4-years. The early screen uses 5350/5300.
Rounding this at import explains the common 2.767688679245e−45
T4-year difference between the decimal and rational checks. The
residual is below 1e−46 T4-years.

| Relative prime rate | Primary tests | Previous T4-years | Matched control | Shared memory | Saved vs previous |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,313 | 95,411.991247 | 95,479.099172 | 94,033.004503 | 1,378.986745 |
| .99 | 1,598,296 | 96,358.155142 | 96,425.940915 | 94,965.239192 | 1,392.915950 |
| .95 | 1,665,597 | 100,342.822184 | 100,413.462234 | 98,891.253327 | 1,451.568858 |

Adopt **94,033.004503 conditional T4-years** at .500089126765061
modeled delivery. This saves 1.445297% versus the previous projection
(1.014664923×) and 1,446.094669 T4-years versus the matched control
(1.514567%). Credit only 312,013,152 mixed steps per primary.
With the revised fees, 82.6875 bits still beats the 13 other
tested cutoffs for savings below 186.793111072 µs per eligible step.
At 92.434776 µs the closest lower bound, at 82.625 bits, is
1.116717575 T4-years higher.

If the weakest group's absolute improvement of 65.561319 µs transfers,
the model gives 94,453.425964 years. The weakest individual timing
of 63.690814 µs gives 94,482.689057 years. Breaking even requires
4.289557 µs and saving 1% requires 65.277170 µs. With zero transfer
the cost rises to 95,479.099172 years. Both trials used one known
composite. The estimate depends on transfer to full tests and other
multipliers, adequate survivor counts and the assumed prime rate.

~~~sh
python -B gfn_family_column_review.py
python -B gfn_family_column_bill_audit.py "$FIRST_REPORT" "$SECOND_REPORT"
python -B gfn_family_column_depth.py 5.293755794779 --charges 201.054171 8.930090 11.726976 34.324597
~~~
