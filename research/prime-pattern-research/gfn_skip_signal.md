# T4 tile handoffs inside the four-slot square

## Protocol · December 21, 2026

The [four-slot order proof](gfn_skip_held_flags.md#four-slot-order-check)
allows the cooperative inverse, carry and forward blocks to progress
on local generation counts. Test this on the [flat layout](gfn_skip_rotor.md).
With 128 fewer grid synchronizations the two empty-grid probes
give a sensitivity of 181–263 microseconds per square before costs.
At 6.48 ms per step, gaining 1% requires the new handoffs to
cost less than 116–198 microseconds under that assumption. The
effective synchronization cost under load is unknown.

* Keep one initialization barrier after clearing 96 words of
  private flag storage. Use a 76-block cooperative launch and
  device-scope release and acquire operations. Reuse the two
  transpose barriers for forward release and inverse acquisition.
  Take every inverse piece's wide input early. It must acquire
  the old forward read before publishing to the reused slot.
* Compare ordinary carry waits against combining the next wait
  with the current block's publication barrier. Check the delay
  of the current publication for dependency cycles. Reject any
  unordered live memory pair, misplaced store, spill or loss of
  the 64-register, 32 KiB, two-block-per-SM pipeline budget.
* Audit generated sm_75 binaries on both bases and multipliers.
  Reconstruct release counts and test signed arithmetic against
  GMP with different block orders. Include stale initial generations,
  delayed polls and a missing-release control. Retain the flat
  worker as the reference. Require fresh paired device timing
  with full cold-start, verification and replay costs before
  assigning elapsed credit.

## Execution order

The [generated pipeline](gfn_skip_signal.cuh) retains the same
11-field signed arithmetic, pitches, parity, roots and scaling.
Each allocation grows from 720,896 to 720,992 32-bit words.
Three arrays of 32 counters follow slot 3. Block zero clears them
before all 76 blocks execute a single cooperative grid barrier.
Every subsequent handoff uses device-scope release and acquire
operations, with one writer per active counter. The last index
is 720,991. Each timed phase has its own allocation.

The [generator](gfn_skip_signal.py) moves each regular inverse's
reuse wait to the transpose. All 512 threads may read their wide
input immediately. The leader acquires the forward release of
tile t−3 before the barrier that precedes narrow stores. The
held inverse receives tile −1 and bypasses this wait. Forward
blocks publish their read of tiles 0–123 immediately after the
transpose barrier. Subsequent writes to wide storage can overlap
the next reuse of the narrow slot. A separate input barrier
protects each forward block's shared data.

In a carry block, warp zero acquires the 11 high halves of
the held inverse and warp one acquires all 22 inverse pieces of
tile zero. The barrier in initialization fans out both orders.
Each later carry through tile 126 needs all 22 inverse pieces.
Each carry block releases its output after gathering the stores
of all its warps. All 32 carry blocks must release before a
forward piece can read a tile. The [final carry](gfn_skip_held_flags.md#four-slot-order-check)
uses its own slot.

* **Separate** waits for the current tile immediately before its
  carry. This permits the preceding carry to publish independently.
* **Combined** waits for the next tile before the current carry's
  final block barrier for t = 0…125. That barrier serves both
  roles, removing 4,032 block barriers per launch. The change
  also adds 88,704 dependencies and 59,424 direct instruction
  visits. Separate is the first hardware candidate.

## Correctness and counterexamples

The [event proof](gfn_skip_signal_order.md) constructed two acyclic
graphs of 23,562 events each. It checked 186,770 access orders
and eight mutations per variant. A [separate delayed-block
simulation](gfn_skip_rotor_orders.md) stranded all 76 blocks in
three equality-wait cases. Each state resumed after changing
only the test to accept a generation at least as large as the
one requested. Early publications, stale counters and omitted
consumer barriers produced data conflicts. The event proofs
assume converged block barriers and progress of all resident
blocks.

The [host replay](gfn_skip_signal_join.py) evaluated the generated
loop and arithmetic with one CPU thread, suspending block
coroutines at the waits, warp exchanges and barriers. It used
the [same full-pitch reference and GMP oracle](gfn_skip_both_join.py)
at both bases and both multipliers. The [host scheduler](gfn_skip_signal_join.cpp)
starts with 0x80000000 in scratch. It checks that all 96 words
are clear after grid initialization. For multiplier 1 it withholds
the very first high-half bootstrap publication until eight quiet
rounds confirm a stall at 87 releases with all 76 blocks still
active. Supplying that publication resumes the same state.
Multiplier 3 varies the scheduling quantum from 1 to 5.

All eight grids matched, covering 184,549,376 signed words and
16,777,216 parities. There were no adjacent floors. Each grid
produced 9,640 releases and acquired 182,600 words. The counts
below are CPU scheduling outcomes. A failed group test suspends
the block on the host.

| Layout and shift | Later generations ×1 / ×3 | Unready polls ×1 / ×3 |
| --- | ---: | ---: |
| Separate one | 16,408 / 106,805 | 6,815 / 39,959 |
| Separate four | 15,664 / 107,783 | 6,821 / 39,960 |
| Combined one | 15,632 / 70,804 | 17,028 / 64,327 |
| Combined four | 15,454 / 70,044 | 17,022 / 63,245 |

## Timing sensitivity

Both sm_75 disassemblies and the binary instruction words agree
on the four standalone builds. Each pipeline uses 64 registers
per thread, 32 KiB shared per 512-thread block and zero spill
bytes. The [emitted ordering audit](gfn_skip_signal_counts.md)
checks all five wait sites and four publication sites.
Acquires issue a strong GPU load, comparison and cache
invalidation. Each publication follows a block barrier and
uses the leader's GPU memory fence and strong store.

With immediate successful polls, separate takes 157,761,960
modeled direct warp instruction visits per internal step.
Combined takes 157,821,384 and flat 161,537,696. Include the
middle transform, setup and dispatch. Omit the body of each
grid synchronization, launches and host costs. Uniformly adding
one failed poll and one immediate yield return per wait adds
145,896 visits. At 26 such retries the advantage over flat
disappears on this metric. Realized delays can dominate before
that point.

For n steps and r uniform retries use
`(n−1)·(157761960+145896·r)+158038725` for the separate arm.
The final term includes the three ordinary transforms and
33,753,797 visits to the ordinary carry. The [original V counts](gfn_skip_rotor.md#comparison-with-the-timed-control)
include all earlier changes in the comparison.

| Interval | V | Separate, r=0 | Saved vs V | Saved vs flat |
| --- | ---: | ---: | ---: | ---: |
| Mixed one, 1,584 | 375,056,038,618 | 249,895,221,405 | 33.371231% | 2.335928% |
| Mixed four, 1,584 | 375,055,906,512 | 249,895,221,405 | 33.371208% | 2.335928% |
| Plain, 1,537 | 363,927,242,000 | 242,480,409,285 | 33.371185% | 2.335884% |

At fixed flat role costs, the [critical-path test](gfn_skip_rotor_critical.md)
found only 0.00724% shorter paths for separate waits. Synthetic
four-tile bursts with alternating 50% extra inverse or forward
cost gave 8.193% with both transpose adjustments. This sensitivity
isolates overlap. The measured benefit of removing grid barriers
under load and the time cost of the new polls remain open.

## Integrated trial

The [paired worker](gfn_skip_signal_t4.py) tests the separate
version against V using the [same time and price requirements](gfn_skip_held.md#t4-timing-and-release).
It requires a 40-SM T4 with cooperative launch and two resident
blocks per SM. The [receipt reader](gfn_skip_signal_replay.py)
pins the two 73-file source maps, in order one and four.

~~~text
3795c4e6bf8ff96204f05b362c75cb29a7fbb4949e271e9b23e69b87715dd148
3b169cf4cd575a86dd8203c8da325ac89a3896b7efe71372418b457a6944e749
~~~

The native five-kernel groups matched 11,568 and 9,264 sites
for V and separate. All seven revised kernel bodies matched
standalone code. Each build had 23 audited spill-free kernels
out of 54 with three other middle kernels spilling. Per shift
the trial passed 48 restart checks, 24 parity restores, seven
restart faults, conversion and refresh of 2,097,152 digits, 18
launch traces and seven launch faults. The two readers rejected
247 changed transcripts per shift, including both previous
worker markers. These synthetic inputs exercise receipt checks.

The free shift-one request 7d506f044bf64f3fb425596426d37c38
matched all 73 archived sources. On December 21 it opened at
20:15:34 UTC and closed at 20:16:38 UTC after 64.43 seconds.
Colab returned HTTP 503 before assigning a GPU. The initial,
release and independent status readings each showed zero
assignments, balance and hourly rate. The supervisor recorded
zero metered CU and an elapsed ceiling estimate of 0.02362559
CU for the request and reconciliation. There is no timing report.

## Discovery budget sanity check

The [fixed-list reconstruction](gfn_skip_rotor.md#reproduction-and-costs)
reproduced 1,562,424 nominal wider jobs, 8,166,905 moved blocks,
3,112,512 retry starts and 1,005,760 slow slots. The [signed
screen](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
costs 112,623.480312 T4-years at those quotas. The modeled
discovery and proof score is 50.008836246%. Decreasing only
the assumed prime rate by 0.025424855% relative takes the score
through 50%. At 1% less it is 49.660105451% on the same list.

The [midpoint recovery replay](gfn_wave_bisect_price.md#matched-costs)
checked 312 history prefixes and all 52 checkpoint margins at
both alarm ceilings. For the same list, charging its new checks
and crediting shorter retries gives **112,521.576692 T4-years**.
Against the [matched control](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 this is a projected 183.391538 T4-years saved,
0.162718% or 1.001630×. Extra costs of 2.230923 seconds per
additional 64-window batch across 805,306,368 batches erase
the wider screen's advantage over the revised original depth.
The .99 scenario requires 1,578,221 jobs for 50.008867697%
and costs 113,638.870348 T4-years.

The [scaled midpoint calculation](gfn_skip_signal_scale.md)
adds 1.842394 T4-years to the wider nominal recovery plan at
the original step prices. The resulting 112,523.419086
T4-years includes proof and independent replay. It saves
181.549144 T4-years, 0.161084% or 1.001613× against the matched
control. Adding [two-copy storage and control traffic](gfn_skip_signal_scale.md#combined-sensitivity-with-protected-recovery-records)
at 100 MB/s with 40 ms extra latency per attempt gives
112,524.879600 T4-years and a 0.159788% projected saving.
The [host overlap sensitivity](gfn_wave_bisect_overlap.md)
requires concurrent preparation rates that still need measurement.
These estimates give zero elapsed credit to local handoffs.

The starting 3.6 million distinct products have 3,129,803
measured 46-bit survivors. At least 1,673,666.78 wider survivors
are expected under the survival model. Later supply, the 79-bit
conditional prime rate, subsequent independent draws, thinning,
incident law and delivery remain assumptions. No new prime
label or paired T4 measurement entered the calculation.

## Reproduction and costs

Use the [offline environment](gfn_skip_held_seed.md) with the
[flat build](gfn_skip_rotor.md#reproduction-and-costs) in
/tmp/rotor. Use fresh paths for /tmp/signal and /tmp/workers.
Run the following commands after the Python prefix.

~~~text
gfn_skip_rotor_orders.py
gfn_skip_rotor_critical.py /tmp/rotor
gfn_skip_signal_order.py
gfn_skip_signal_join.py
gfn_skip_signal.py /tmp/signal
gfn_skip_signal_replay.py --stage /tmp/workers
~~~

Use the [standalone guest](gfn_skip_both.md#reproduction)
with the verified NVIDIA 13.0.2 toolkit and the staged sources.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

names = [f"{arm}_{p}" for arm in ("separate", "combined") for p in ("one", "four")]
compile_all(Path("/tmp/signal"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Use the [integrated build](gfn_skip_interval.md#reproduction-and-resources)
on /tmp/workers. Return both compiled trees to the host for
the checks below. The standalone source and binary digest is
62404e2c5cf173bf87150533a8c76be0f817e56daf991362b1098459f7119438.

~~~text
gfn_skip_signal.py --check /tmp/signal
gfn_skip_signal_counts.py /tmp/signal
gfn_skip_signal_replay.py --audit /tmp/workers /tmp/signal
gfn_skip_signal_replay.py --replay /tmp/workers
gfn_skip_signal_replay.py --controls /tmp/workers
gfn_wave_bisect_price.py
gfn_skip_signal_scale.py
~~~

The [fixed-list code](gfn_skip_rotor.md#reproduction-and-costs)
uses the unsplit prices. To check the link to the frozen
midpoint inputs, append these lines to that calculation.

~~~python
from gfn_wave_bisect_price import PLANS, YEAR

target = PLANS[2]
assert (plan.jobs, plan.high, slow, plan.retries) == (target.jobs, target.blocks, target.slow, target.retries)
assert abs(plan.score - D(target.score)) < D("1e-18")
assert abs(total - D(target.years)) < D("1e-9")
print(batches, YEAR*(D("112578.506777751")-D("112521.576692088"))/batches)
~~~

| Selected replay | CPU seconds | Elapsed seconds | Peak RSS |
| --- | ---: | ---: | ---: |
| M4 joined host arithmetic | 39.53 | 44.72 | 385,024,000 B |
| M4 flat shift-one regression | 9.31 | 9.77 | 353,894,400 B |
| ARM64 guest standalone builds | 10.32 | 10.38 | 256,112 KiB |
| ARM64 guest integrated builds | 20.95 | 21.16 | 374,552 KiB |
| M4 native checks | .93 | .96 | 82,526,208 B |
| M4 staging | 1.36 | 1.41 | 84,508,672 B |
| M4 integrated audit | 1.90 | 2.35 | 177,930,240 B |
| M4 restart and refresh | 5.66 | 7.67 | 308,822,016 B |
| M4 launch and receipt controls | 4.34 | 5.34 | 122,372,096 B |
| M4 recovery prices | .12 | .15 | 46,366,720 B |
| M4 fixed-list reconstruction | 3.57 | 3.86 | 92,700,672 B |
| M4 scaled midpoint replay | 1.84 | 2.19 | 75,857,920 B |

The one-CPU disposable guest ran nvcc 13.0.88 and g++ 13.3.0
and was removed after verification. The table omits development
runs, independent checks and cloud supervision. The next
hardware comparison needs an idle account and an available
free T4. Check gfn_skip_signal_t4.py --point one --status
before --point one --run. Verify a successful receipt with
gfn_skip_signal_replay.py --one ID. After a timing and price
pass, test shift four on an independent allocation and use
--one ID --replication ID2. Separately time protected saves,
restarts and transfer before using the midpoint projection.
