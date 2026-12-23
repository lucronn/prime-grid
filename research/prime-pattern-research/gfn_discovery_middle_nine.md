# Four resident blocks for the middle transform

## Protocol · December 22, 2026

The K middle uses 80 registers per lane and 17,408 bytes of
shared memory. Each bound limits it to three blocks of 256
threads on sm_75. The [previous unpadded version](gfn_discovery_middle_seven.md)
reduced shared memory, but the registers still limited it to
three blocks. With four resident blocks the scheduled group
could hold 32 warps instead of 24. Even under proportional
throughput this can only cut one quarter of the middle time.
The middle accounts for about 41% of aggregate visits in a
1,584-step interval. A 5% improvement in that part alone
could matter more than all prior controller adjustments.

The [address study](gfn_discovery_middle_nine_map.py) found an
unpadded layout using seven strips with pitch nine and one
exceptional column. Before building, require an independent
match to the generated C++ address helpers. Test K and the
two [shared-offset choices](gfn_discovery_middle_reuse.md)
with the K exterior, 1,024 shared vectors and a minimum of
four blocks. Use one M4 thread and an isolated one-core Linux
guest. Start at d = 484, extend any candidate to 538.

Reject a build with spills, stack, more than 64 registers,
more than 16,384 shared bytes, an extra barrier, altered
nonmiddle instructions or a changed mathematical transpose.
Compare visits, encoded spacing, wait sites and memory
operations. Price the minimum throughput increase required
to offset extra work. Only consider a timing candidate if
the three work increases are each less than 1/3 at both
sizes. Require exact live and restored arithmetic, measured
occupancy and fair device timing before credit. No additional
Colab request or screening outcomes for this study.

### Extension after the first builds

The compact K build passed at 64 registers and zero stack on
both inputs. The shared versions spilled. Before timing, isolate
the contribution of the placement by forcing the previous
unpadded XOR placement to the same four-block target on K.
Also test derive −q with the compact K and the shared offset
without changing −q. Keep the two original spilled builds as
controls. Price every nonspilling result. Compare at fixed
arithmetic first, then across arithmetic choices. Reject any
strictly dominated choice for a device comparison. Reuse the
existing single-core guest.

## Offline result · December 22, 2026

Two compact versions fit the four-block sm_75 resource budget
without spills at d = 484 and 538. The compiler uses 64 registers
per thread and 16,384 shared bytes per 256-thread block. Thus
four blocks consume all 65,536 registers and 65,536 shared bytes
in the static model. A device occupancy check and a clock comparison
are still required.

### Exact transpose

For logical word \(256g+16r+c\) let \(h=4(g\bmod2)+\lfloor r/4\rfloor\)
and \(j=c\bmod8\). Its cell is \(r\bmod4\) in shared vector

\[
128\lfloor g/2\rfloor+64\lfloor c/8\rfloor+L(h,j),\qquad
L(h,j)=\begin{cases}
9j+h & j<7,\\
(9h-1)\bmod64 & j=7 .
\end{cases}
\]

The first seven strips leave precisely 8, 17, 26, 35, 44, 53, 62
and 63 free. The last column takes these slots once each, preserving
\(L\bmod8=(h+j)\bmod8\). The [independent map](gfn_discovery_middle_nine_map.py)
checked 16,384 transfers, 1,024 bank groups, ownership between
barriers, masks and warp scope. A wrapped ninth pitch loses seven
vectors and removing the lane swap creates conflicts in all 128
requests tested. The [generator](gfn_discovery_middle_nine.py)
compiled the emitted helpers with Clang and UBSan. All 32,768 addresses
per field plan decoded to the required logical word.

### Native comparison

The [audit](gfn_discovery_middle_nine_audit.py) regenerated the staged
sources, checked eight normalized sm_75 binary digests, matched both
disassemblers, and checked the compiler stack and spill counters.
All seven other kernels in each finalist match K in instructions
and control words. Counts below are per middle warp. Memory includes
loads and stores in all spaces. Sectors count only the root requests
before cache reuse. Both field plans gave the same results.

| Version | Registers | Shared bytes | Visits | Spacing | Wait sites | Memory | Root sectors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| K | 80 | 17,408 | 1,327 | 2,825 | 61 | 152 | 49 |
| Compact K | 64 | 16,384 | 1,378 | 2,914 | 54 | 153 | 49 |
| K deriving −q | 80 | 17,408 | 1,324 | 2,812 | 60 | 149 | 46 |
| Compact K deriving −q | 64 | 16,384 | 1,377 | 2,954 | 57 | 150 | 46 |

All four versions execute two block barriers. Each compact version
adds one uniform constant read for the root pointer. At fixed
arithmetic the compact maps preserve the root traffic. Deriving
−q changes 392 root sectors per block to 368 and 133,120 logical
consumer bytes to 129,024. It saves one visit against compact K
but adds 40 spacing units and three wait sites. At fixed arithmetic
the two compact choices cost 3.843255% and 4.003021% more visits,
3.150442% and 5.049787% more spacing, and 11.475410% and 5% fewer
wait sites respectively.

Four d = 484 controls failed before timing. Stack, spill stores
and spill loads in bytes were (72,72,108) for XOR, (8,4,4) for
shared offset, (8,8,8) for shared offset deriving −q and
(104,104,132) for shared offset with both changes. Reject all four.

### Whole intervals

Changes against **standard K** include the existing outer kernels
and 142-epoch schedule. Positive numbers mean more work.

| Compact arithmetic | Steps | Sum visits % | Sum spacing % | Sum waits % | Peak visits % | Peak spacing % | Peak waits % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| K | 1,537 | +1.576235 | +1.268396 | −4.473342 | +1.483811 | +1.211526 | −4.254308 |
| K | 1,584 | +1.576234 | +1.268395 | −4.473339 | +1.483809 | +1.211524 | −4.254301 |
| Derive −q | 1,537 | +1.545328 | +1.838461 | −2.556195 | +1.454717 | +1.756032 | −2.431033 |
| Derive −q | 1,584 | +1.545328 | +1.838460 | −2.556194 | +1.454714 | +1.756029 | −2.431029 |

For sensitivity only, let the middle's share of elapsed time equal
its 41.0130% share of aggregate K visits at 1,584 steps. With
throughput ratio \(t\) measured in middle instruction visits per
second and visit count ratio \(r\), modeled interval saving is
\(0.410130(1-r/t)\). Against K the two compact builds need 3.8433%
and 3.7679% more middle throughput to break even. To save 0.5% over
the interval they need 5.1249% and 5.0486%. A hypothetical 10%
throughput gain yields 2.2955% and 2.3236% interval savings, about
1,945 and 1,969 T4-years on the 84,730.4793 eligible portion at
common fees. Occupancy alone gives no measured value of \(t\).
The [split result](gfn_discovery_split.md#matched-t4-result--december-22-2026)
illustrates the limitation of these static measures.

### Arithmetic, cost and reproduction

Both d = 484 compact layouts passed Clang UBSan replay with exactly
1,024 shared vectors. Each matched 92,274,688 inverse and carried
words across the two dense steps with multipliers 1 and 3. Both
parity restarts, sparse wrap draws 1,212 and 1,220, the three parity
faults per restart and five congruent-transfer controls passed.
The 538 result covers native compilation and addresses only.

Use the [offline prefix](gfn_discovery_survival.md#reproduction-and-resources)
and [CUDA environment](gfn_discovery_signed_branch.md#resources-and-reproduction).
For each case 484 and 538 run `gfn_discovery_middle_nine.py stage ROOT/built --case CASE`
and repeat with `ROOT/tested` and `--additional`. For each staged
folder run the same command with `build` in place of `stage` inside
the one-core guest. Return the outputs to the host. Supply the
[original K](gfn_discovery_split.md#reproduction) and
[three-block −q](gfn_discovery_middle_reuse.md) archives as the
last two arguments.

~~~text
gfn_discovery_middle_nine_map.py
gfn_discovery_middle_nine_audit.py ROOT K_ARCHIVE REUSE_ARCHIVE
~~~

Run the host arithmetic in the same Python environment.

~~~python
from gfn_discovery_middle_nine import replay
for mode in ("skipped", "skipped_negate"):
    replay(mode)
~~~

The final paired host replay used 25.54 M4 CPU seconds with peak
351,862,784 bytes. The native audit used 1.91 seconds. Eight NVCC
13.0.88 builds used 25.216264 guest CPU seconds with peak 353,004
KiB in a one-core, 1 GiB Debian 13 ARM64 guest, excluding setup.
The guest was removed. No GPU allocation for these layouts.

Both compact variants merit an integrated comparison on the same
inputs. Require a four-block occupancy query, checked live and
restored endpoints and balanced timing against the original K.
Keep zero campaign credit pending measured and independently
confirmed savings.

## Integrated T4 protocol before measurement · December 22, 2026

Use the [combined executable](gfn_discovery_middle_nine_t4.py)
with 42 files and source manifest
`f5c1c4cde85d32df0ffc95638f234d8df28382c311079d3803ad0584aa2719c2`.
Compare K, B (compact K) and N (compact K deriving −q) on the
known d = 484 composite. The signed K column kernels, 142-epoch
cooperative dispatch, root bank and work addresses are common.
The runtime checks three blocks for K and four for B and N using
CUDA's active-block query. The [machine-code audit](gfn_discovery_middle_nine_sass.py)
requires the archived instruction and scheduling bytes on all
three middles. All 27 virtual entries compiled. The [receipt checks](gfn_discovery_middle_nine_receipt.py)
rejected 38 damaged reports, and six archived native middles passed
the byte checks with twelve negative controls.

Warm KBN and NBK, then score KNB, BNK, NBK, KBN, BKN and NKB.
Each pair reverses order at fixed depth with a second draw.
Price 9,504 steps per arm. Require every live and restored word and
parity byte to match across arms, independent twelve-field normalized
checks through 6,364, both wrap cases, and restarts at 1,612, 3,196
and 4,780. Score under the [same trial rules](gfn_discovery_middle_reuse.md#matched-t4-protocol-before-launch--december-22-2026).
Require 5 of 6 wins, at least 0.5% pooled time saving, all positive
halves, orders, depth pairs and single omissions on both clocks,
at most 2% drift and at least 74 °C. The worst group ratio and
slowest absolute step must beat historical and matched K pricing
with adverse fees at yield fractions 1, .99 and .95. If both qualify
prioritize the lower worst ratio. Independent confirmation on a
second input is required for any time credit.

Allow one supervised zero-balance T4 request, 660 s work limit,
independent watchdog and idle release check. Reserve the 43-bit
outcomes and all five-set tags 7–15.

## Matched T4 result · December 22, 2026

Keep K. Both compact middles passed the arithmetic and device
checks. The timing gate required five wins in six scored rounds
and a pooled saving of at least 0.5%. B won one round and N won
three on each clock. Each arm ran 9,504 scored steps on one
T4. Positive changes here mean **more** time.

| Arm | GPU ms | GPU ms/step | Host ms | Host ms including redraw, export and restore | GPU change |
| --- | ---: | ---: | ---: | ---: | ---: |
| K | 36,474.406250 | 3.837795270 | 36,473.584182 | 36,689.942640 | — |
| B | 36,551.320312 | 3.845888080 | 36,550.510747 | 36,767.534735 | +0.210871% |
| N | 36,480.373047 | 3.838423090 | 36,479.580748 | 36,696.902855 | +0.016359% |

The host increases were 0.210910% for B and 0.016441% for N.
Including redraw and transfer costs yields 0.211481% and
0.018970%. Scored readings spanned 645–1,155 MHz at 77 °C.
All early-to-late drifts were below 0.153%. The active-block
query confirmed three blocks per SM for K and four for B and N.
All three middle kernels matched the archived instructions and
schedule bytes. This checks how many blocks fit. Actual warp
utilization and time waiting for memory were unmeasured.

On the known 100,094,048-digit composite, all eight live and
restored comparisons matched 23,068,672 words and 2,097,152
parity bytes each. Both wrap witnesses, three restarts and
the twelve-field normalization through step 6,364 passed.
The two draws per offset use a common trajectory.

### Sensitivity

Re-adding the raw times as integer nanoseconds reproduced the
three totals on each clock. Dropping each whole depth in turn
gave B GPU changes of +0.214837%, +0.217872% and +0.199911%.
For N the changes were −0.016735%, +0.035805% and +0.029997%.
The [balanced log contrasts](gfn_discovery_signed_middle_drift.py)
that cancel linear drift by block and common quadratic drift in
elapsed time gave +0.210793% and +0.016420%. The [order study](gfn_discovery_order.md)
also checks predecessor sensitivity. N's small difference from K
changes sign under reasonable choices. Both fall short of the
registered threshold across these diagnostics.

In a secondary comparison, N beat B in all six rounds on both
clocks. GPU time fell by 0.194103%, or 7.465 µs per step. The
three depth savings were 0.120197%, 0.218960% and 0.243198%.
The B-first and N-first savings were 0.139245% and 0.248868%.
The host saving including redraw, export and restore was 0.192104%.
The observed sign persists in both predecessor models. The two
implementations differ in generated instructions as well as
root traffic, so this comparison cannot assign the saving to
any one hardware mechanism.

A scale check for the [three-block reuse proposal](gfn_discovery_middle_reuse.md)
uses 45,056 warps and 32 bytes per root sector. N requests three
fewer sectors per warp than B, a 4.125 MiB reduction per square
before caching. At 320 GB/s, moving that volume would take
13.5168 µs. Extrapolating the observed 7.465 µs difference
linearly to seven saved sectors gives 17.418 µs. A 0.5% time
reduction from this K observation requires 19.189 µs. The
three-block proposal also cuts total visits and spacing, while
the compact ones increase both. Its separate timing question
remains open. Retire these two four-block layouts.

### Budget comparison

| Arm | Setup ms | Worst grouped time ratio | Highest scored ms/step | Nominal T4-years | .99 yield | .95 yield |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Historical K | 160.119797 allowance | 1 | 5.386191 allowance | 95,750.485438 | 96,701.898831 | 100,753.859369 |
| B | 148.156167 | 1.004209790 | 3.852615 | 96,107.182940 | 97,062.199471 | 101,129.502045 |
| N | 166.217902 | 1.001808001 | 3.848935 | 95,903.679157 | 96,856.640018 | 100,915.189623 |

K setup took 159.567146 ms. The [pricing rule](gfn_discovery_resident_price.py)
charges the larger of the historical allowance times the worst
ratio and the observed peak. It applies only to 312,013,152
eligible steps per primary. All observed boundary charges fell
within the existing allowances. Matching the higher N setup
raises the nominal K comparison by 0.000951 T4-years. B and N
fail against historical and matched K on every yield assumption.
Continue to use the conservative historical rate across the
campaign. The short-run K average measures a single device.

### Receipt and resources

The [offline check](gfn_discovery_middle_nine_t4.py) matched all
42 files, manifest, compilation command, machine code, test
results and release record. Report SHA256
`8268cd73504d89d58f8a8995b2a52733df092c4726b4ccb8f3751a0c22033f13`.
Run this with the [offline environment](gfn_discovery_prefix42.md#reproduction)
to check the original assignment.

~~~sh
python -B gfn_discovery_middle_nine_t4.py --verify 3b54c810ab954a5b9807eb309297b583
~~~

The single free T4 used 18.335632 s for the build, 1.483048 s for
disassembly and 490.298897 s for the trial. Receipt took
521.507298 s from request. Colab's meter took another 196.073708
s to reconcile, including a retry of the release check. Total
through confirmed release was 717.581006 s. The supervisor checked
160 meter readings. The time-based allowance was 0.263113 CU and
billed use was zero. A fresh meter query returned zero assignments
and zero rate.

One low-priority M4 thread used 4.77 CPU seconds for standalone
preflight, 71.34 seconds for the supervised run including repeated
preflight and release, and 1.27 seconds for final offline verification.
Peak resident size during supervision was 239,583,232 bytes. The
independent clock sum and paired diagnostics took 0.94 and 0.91
CPU seconds. The 43-bit outcomes and reserved five-set tags 7–15
stayed sealed.
