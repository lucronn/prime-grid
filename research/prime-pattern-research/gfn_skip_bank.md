# Column scratch layouts on the direct carry

## Protocol · December 21, 2026

Use the [direct products](gfn_skip_direct.md) on the two benchmark
shifts. Both current column loops form up to thirty per-digit
XOR displacements around a shared transpose. Removing 25 visits per
warp in each direction could save 2,252,800 visits or 1.57% of the
whole internal step, and about 4% on the busiest column block.
The [earlier additive layout](gfn_ring_address.md) used a different
loop, mask, scheduling rule and carry. Its hardware result gives
reason to check global traffic and latency as well as instruction
counts.

* Adapt the scalar orientation map to the extra forward branch bit.
  Test it against a four-word outer transfer with 8-column sectors
  and a scalar inner side. The latter swaps lane bits 3 and 5 in
  the inner pass so each warp covers four logical rows. Require
  exact register transfers, a permutation of 8,192 words, one access
  to each bank per 128-byte request, aligned groups, no additional
  global data sectors, and the same exchange, reuse and barriers.
  Count changes in the 128-byte lines and root sectors separately.
* Check shift one natively before replicating. Inspect register
  occupancy, both decoded listings, spills, exit, setup, phase and
  complete-step costs on both multipliers. Test compatible root
  prepacking and bit-identical butterfly simplifications separately
  if available. Require a reduction from 143,396,040 visits, a
  shorter independent-block path and lower matched paired peaks
  on every placement at equal issue cost. Prefer a scalar solution
  without extra root or line traffic when it wins these metrics.
* Check the selected combination on shift four and against the
  signed full-pitch and GMP oracles. Preserve interrupted-block
  and wrap controls. Prices require supervised paired hardware
  timing with an independent allocation. Use low-priority
  single-thread offline tests in advance of any further timing.

## Schedule sensitivity before inspecting delays

The scalar combination with packed roots minimizes the native
visit count. It also meets the independent-block and placement
criteria on both shifts. For each direct, scalar combined and
packed build include control instructions at their actual warp
multiplicities. Compare separately the encoded issue distances,
sites with at least one wait mask, and logical global read bytes.
Perform the same matched-placement calculation for distance sums.
Charge a wait at each nonempty mask as an additional fixed cost
in a separate stress test. A reversal would flag a scheduling
risk to test in hardware. Measure both shifts for the direct
and selected builds. Keep this diagnostic separate from the
device gate and preserve the initial selection.

## Native result

The [generator](gfn_skip_bank.py) selects **packed**, the
scalar transpose with the two exact butterfly changes and packed
roots. It uses **5.237590% fewer warp instruction visits** per
internal square than [direct](gfn_skip_direct.md). The 1584-step
and 1537-step intervals each save about 5.236% including exit.
Elapsed time remains unmeasured.

| Shift one build | Internal visits | Wide multiply-add visits | Ordinary exit |
| --- | ---: | ---: | ---: |
| Direct control | 143396040 | 11338496 | 155040453 |
| add, scalar transpose | 140392200 | 11338496 | 155040453 |
| quad, four-word transpose | 140853320 | 11338496 | 155040453 |
| roots alone | 142588904 | 11113568 | 155040453 |
| forward butterfly alone | 140759336 | 11338496 | 152292037 |
| inverse butterfly alone | 142178472 | 11338496 | 153598661 |
| joined, add with both butterflies | 136607496 | 11338496 | 150850245 |
| packed, joined with packed roots | 135885544 | 11113568 | 150850245 |
| wide, quad with both butterflies and packed roots | 136124200 | 11158272 | 150850245 |

The [native checker](gfn_skip_bank_counts.py) matches the two
sm_75 disassemblies, expands the loops and branch paths at their
warp multiplicities and reconciles the totals by role on both
multipliers. Repeating packed on shift four gives the same visits
and costs. Carry, forward with held inverse, regular inverse and
middle contribute 27,945,664, 22,974,688, 22,873,928 and
62,091,264 visits. Register counts for both pipelines, both
ordinary columns and middle are 64, 64, 64, 64 and 80. The
pipeline uses 32 KiB per block with two resident blocks per SM.
The middle uses 17 KiB with three. The standalone kernels have
zero spills. The packed ordering check includes generation
predicates, 9,640 successful acquires, 19,424 block barriers,
release guards and fences. Removing one predicate or fence
at a time failed all nine controls on each of four pipelines.

### Why scalar won

The [address proof and replay](gfn_skip_bank_map.md) include
the forward orientation bit in the outer address. Inner
register d then uses base + 32d words. Both designs preserve
all 8,192 register transfers per direction, including bank
coverage across each shared transaction. The native tracing
checked 983,040 scalar word addresses. The vector version
issues fewer shared instructions but uses the same number of
shared transactions. It raises image line requests by 50%.
With packing it requests 2,883,584 root sectors, 72.97% above
the scalar direct control.

The [scalar root layout](gfn_skip_stripe.md) reduces summed
32-byte sector requests from 1,667,072 to 1,441,792. The
distinct footprint grows from 143 to 512 sectors per field.
It fills 16 KiB of previously unused space per field, 180,224
bytes over eleven fields, within the existing allocation.
Fewer requests and a larger footprint can affect cache misses
in opposite directions. The [butterfly identities](gfn_skip_butterfly_scout.md)
recover a difference from the exact sum by doubling a plain
operand and subtracting. Using unsigned low words preserves
the signed output bits. The original high product and its
rounding direction matter at half ties.

## Scheduling and interval checks

The [independent path replay](gfn_skip_bank_critical.md)
reduces the path from 1,192,181 to 1,062,541 visits, **10.874188%**.
The largest assigned load including middle falls 7.088033–8.215434%
over all 352 matched placement types. These types have no
probability weights. First-poll success is assumed throughout.
One failed poll at every wait adds 145,896 visits. If only
packed pays extra uniform failures the aggregate advantage
disappears at 52 per wait, the path at 77, the first 218
placements at 91 and all placements by 104. A 10% premium
on packed forward and inverse tiles alone leaves 2.024% path
and 1.772–2.995% placement savings. The path breaks even at
12.287%.

The [issue replay](gfn_skip_bank_issue.py) verifies equality
of both multipliers by role at each shift. For each warp
visit, count the encoded issue distance, whether the wait
mask is nonempty, and the width of any global load. The byte
column uses one lane per warp instruction, before masking,
broadcast or cache effects.

| Internal total | Direct | Packed | Reduction |
| --- | ---: | ---: | ---: |
| Encoded distances | 320616392 | 308505736 | 3.777304% |
| Nonempty wait masks | 7605520 | 6543688 | 13.961333% |
| Global load visits | 6584904 | 6359624 | 3.421158% |
| Summed load widths in bytes | 57999776 | 58360224 | −.621464% |

| Extra units per nonempty mask | Distance savings | Matched placement savings |
| ---: | ---: | ---: |
| 0 | 3.777304% | 5.020698–7.288377% |
| 4 | 4.659884% | 6.536107–9.124381% |
| 16 | 6.579168% | 9.210426–12.382142% |
| 64 | 9.917131% | 13.699938–17.530740% |

On shift one the unpacked joined build saves 2.712176% in
distance and 10.376148% in nonempty masks at identical summed
load widths. Keep it as a comparison if the packed footprint
causes a measured regression. Actual stalls depend on the
device, active warps and readiness of the operands.

### Two different comparisons

Compare packed with direct for the incremental change and
with the original timed cooperative ring V for the entire
series of changes. Each interval pays n−1 internal steps
and one ordinary exit. V includes 2,246,976 startup and
control visits restored by the [full walk](gfn_skip_held_interval.py)
for 236,780,096 per internal step. The last mixed multiplier
is three on shift one and one on shift four. The [earlier
stress](gfn_skip_held.md#direct-comparison-with-the-timed-implementation)
discounts 388 disabled or untaken sites per original middle
warp per step. The last column applies only that discount,
keeping all packed visits. Both schedules exclude grid barrier
bodies, failed polls, latency, launches, setup and recovery.

| Interval | V | Direct | Packed | Saved vs direct | Saved vs V | Saved vs discounted V |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed one | 375056038618 | 227150971773 | 215257666397 | 5.235859% | 42.606532% | 38.031270% |
| Mixed four | 375055906512 | 227150971773 | 215257666397 | 5.235859% | 42.606512% | 38.031247% |
| Plain | 363927242000 | 220411357893 | 208871045829 | 5.235806% | 42.606372% | 38.031094% |

## Correctness and device evidence

The four packed host grids at both shifts and multipliers
matched the paired full-pitch reference and GMP oracle for
92,274,688 signed words and 8,388,608 parities with zero
adjacent floors. Each grid checked 9,640 releases and 182,600
waited words, including delayed-issuer recovery. An additional
wide replay on shift one matched 46,137,344 signed words and
4,194,304 parities. Separate UBSan replays covered 12,314,368
butterfly words, 22 tie controls and 1,441,792 root-layout
words.

The [paired worker](gfn_skip_bank_t4.py) and [reader](gfn_skip_bank_replay.py)
pin 76 files per shift. Both integrated builds matched the
11,568 control and 8,280 revised internal sites and all seven
standalone revised bodies. All 23 audited kernels were
spill-free. Three other kernels in each 54-kernel build had
spills. Per shift, host replay passed 48 restores, 24 parity
restores, seven damaged restarts, conversion and refresh of
2,097,152 digits, 18 launch traces and seven negative launch
checks. The readers rejected 250 altered synthetic receipts
per shift. The direct regression passed its native checks
and 249 altered receipts per shift.

Source map SHA-256 in shift order one, four, then the combined
standalone source and binary digest

~~~text
6301e238ae799821815c95c6995b60c28e80cdd477cacb3c54f4ffe11fa871f4
e5a7212927cae1b581addffa063f4cc823a1e3e8b0960abfb87abe59f86894b0
bd7ee8683ee5ab58d22abed4b0281994f5128866462b4597716f2d0f6f753f29
~~~

On December 21, 2026, free shift-one attempt
eb90e0365a094d14b7533b8a41f1158e opened at 20:54:01.445547 UTC
and closed at 20:55:05.771176 UTC. Colab returned Service
Unavailable before assignment. The archived sources matched
the shift-one pin. The request closed with no report. Metered
use was zero CU. The elapsed ceiling estimate was .023586064
CU. Initial, release and subsequent readings showed zero
balance, hourly rate and assignments.

Replaying [eight older receipts](gfn_skip_wings_history.md)
recovered the 1.720784% gain for continuous split placement
on shift one. That separate variant still lacks independent
replication. On the [earlier additive address pilot](gfn_ring_address.md#device-result),
5.707223% fewer virtual visits accompanied a .753921% slowdown
against the faster control per slice, .112421% against the mean
control, and drift above 2%. Those trials illustrate the risk
of converting a work estimate directly into an elapsed gain.

The next [timing test](gfn_skip_held.md#t4-timing-and-release)
compares V with packed on the same input. It measures the
cumulative change. Isolating just the 5.24% increment would
require a separate direct-versus-packed trial. Score 24,968
steps per arm after four warmups, requiring at least 1% overall
savings, positive gains on the required phase, order, half and
slot checks, drift at most 2%, and both historical price gates
at both densities. The independent allocation and pooled
checks must also pass. Reprice the current wider and bounded
policies using measured phases and fees. Include setup, upload
and checkpoint costs outside the interval timers.

## Discovery cost

The new transform receives **zero elapsed credit**. The
[bounded retry calculation](gfn_wave_grant_limit.md#result)
reproduced 112,535.807783 / 113,653.136004 T4-years against
112,704.968230 / 113,828.111210 for the original matched
schedules. This is a conditional budget reduction of .150091%
/ .153719%, or 1.001503× / 1.001540×, from the earlier
scheduling and screening changes. Actual average time to a
discovery remains unknown.

The [wider lists](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
contain 1,562,424 / 1,578,221 jobs at nominal and .99 density
with modeled discovery and proof probabilities 50.008836246%
/ 50.008867697%. At .99 density the nominal list alone scores
49.660105%. Of 3.6 million products, 3,129,803 passed the
46-bit cut. The expected count at wider depth is at least
1,673,666.78 under the survival assumptions. The 79-bit
prime hazard, later survival, thinning, delivery, losses and
incident limits remain assumptions. Include generation, all
screening, dispatch, serial setup, scale, conversion, protected
records and I/O, retries, terminal recovery, 41 recovery pairs,
164 independent powers, 100 audit years, deterministic proof
and independent replay.

For a sensitivity, use the [always-split prices at full grants](gfn_skip_weave.md#campaign-sensitivity).
Let B be 112524.879600041 / 113642.206627785 years and W be
107220.353782 / 108304.997070 years of primary and retry step
time after credit for shorter attempts. Charge an illustrative
extra second of setup occupying the device per primary start
and 1.05 seconds per retry. With C jobs and J = 3112512 /
3143905 retries, this adds .153071260 / .154616360 years.
For a common fractional saving s on both step types, evaluate
\(B-sW+(C+1.05J)/31557600\). The setup surcharge is hypothetical.

| Step time change | Nominal T4-years | .99 T4-years |
| --- | ---: | ---: |
| 1% slower | 113597.236209 | 114725.411215 |
| Same | 112525.032671 | 113642.361244 |
| 1% faster | 111452.829133 | 112559.311273 |
| 5% faster | 107164.014982 | 108227.111391 |

A measured 1% reduction would save 1,072.05 / 1,082.90
T4-years net of that extra second compared with B. This
sensitivity uses all retry grants. The bounded controller
requires recomputing its switching costs, stopping bound
and delivery margins as prices change.

## Reproduction

Use the [single-thread offline Python environment](gfn_direct_sass.md#reproduction)
with the [direct controls](gfn_skip_direct.md#reproduction-and-resources)
in /tmp/direct. Create a fresh empty /tmp/workers. Start with
a new /tmp/bank tree. Run the following after the Python prefix.

~~~text
gfn_skip_bank.py --stage /tmp/bank add quad roots forward inverse joined packed wide
gfn_skip_bank.py --stage /tmp/bank --point four packed
gfn_skip_bank.py --join --point one packed
gfn_skip_bank.py --join --point four packed
gfn_skip_bank.py --join --point one wide
gfn_skip_bank_replay.py --stage /tmp/workers
~~~

In a single-core Debian 13 ARM64 guest use g++-13 13.3.0 and
nvcc 13.0.88 from the seven verified CUDA 13.0.2 archives. The
selection used two batches, shift one then four. For a combined
replay compile all nine standalone cases in the new tree.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

arms = "add quad roots forward inverse joined packed wide".split()
names = [arm+"_one" for arm in arms]+["packed_four"]
compile_all(Path("/tmp/bank"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Compile the [integrated workers](gfn_skip_interval.md#reproduction-and-resources),
return both trees to the host and run

~~~text
gfn_skip_bank_counts.py /tmp/bank
gfn_skip_bank_critical.py --native /tmp/direct /tmp/bank
gfn_skip_bank_issue.py /tmp/direct /tmp/bank
gfn_skip_bank_map.py /tmp/bank/packed_one /tmp/bank/wide_one /tmp/bank/joined_one /tmp/bank/add_one /tmp/bank/quad_one /tmp/bank/packed_four
gfn_skip_bank_replay.py --audit /tmp/workers /tmp/bank
gfn_skip_bank_replay.py --replay /tmp/workers
gfn_skip_bank_replay.py --controls /tmp/workers
gfn_wave_grant_limit.py
gfn_ring_address_replay.py 1e0ccc8cd9aa4024aad94e1997cac6d7
~~~

Use the following with the same host prefix for the original
ring, incremental and discounted comparisons and eight earlier
hardware receipts.

~~~python
from pathlib import Path
import gfn_skip_held_interval as ring
from gfn_skip_bank_counts import audit

workers = Path("/tmp/workers")
native = Path("/tmp/bank")
for point in ("one", "four"):
    step, boundary = audit(native/("packed_"+point))
    text = (workers/point/"assembly.txt").read_text()
    old = ring.original
    short, exits = old.arithmetic(text, old.ORIGINAL)
    original = {}
    for name, code in old.group(text, old.ORIGINAL[:2]).items():
        if "pipeline" in name:
            mult = int(name.split("ILi")[1][0])
            total = ring.original_ring(code)[0] + ring.MIDDLE*2582
            assert total == short[mult].total()+2_246_976 == 236_780_096
            original[mult] = total
    assert original.keys() == exits.keys() == {1, 3}
    mixed = bin(ring.held.front.top_bits(point))[2:][29:1613]
    for bits in (mixed, "0"*1537):
        k = len(bits)-1
        full = k*original[1]+exits[1+2*int(bits[-1])]
        direct = k*143_396_040+155_040_453
        packed = k*sum(step.visits)+boundary
        reduced = full-388*ring.MIDDLE*len(bits)
        print(point, k+1, full, direct, packed, reduced,
              *(round(100*(1-packed/x), 8) for x in (direct, full, reduced)))

from gfn_skip_wings_history import RUNS, archive, series

for module, point, identifier in RUNS:
    replay, _, _ = archive(module, point, identifier)
    print(module.__name__, point, end=" ")
    series(module, replay)
~~~

When free capacity is available, check gfn_skip_bank_t4.py
--point one --status and use --point one --run under supervision
on an idle free account. Audit the released receipt with
gfn_skip_bank_replay.py --one ID. Only after it passes, repeat
on a fresh allocation with --point four and audit --one ID
--replication ID2.

### Resources

| M4 single-thread work | CPU s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Stage eight arms | 1.20 | 1.73 | 75890688 |
| Stage shift four | 1.34 | 1.43 | 75792384 |
| Nine standalone audits, repeat | 1.56 | 1.62 | 84148224 |
| Joined packed one | 13.82 | 14.77 | 345489408 |
| Joined packed four | 13.03 | 15.04 | 362266624 |
| Joined wide one | 10.03 | 10.67 | 362315776 |
| Worker staging | 1.63 | 1.73 | 85458944 |
| Integrated audit, repeat | 1.87 | 1.97 | 202358784 |
| Restarts | 5.98 | 7.09 | 308822016 |
| Launch and receipt controls | 4.44 | 5.21 | 122060800 |
| Issue replay with multiplier checks | 1.15 | 1.17 | 86441984 |
| Interval cross-check | 1.57 | 1.89 | 161169408 |
| Eight archived comparisons | 1.35 | 1.61 | 79380480 |
| Earlier additive pilot receipt | .74 | .76 | 72859648 |
| Bounded policy replay | 3.79 | 4.04 | 93716480 |
| Free T4 request supervisor | 2.05 | 67.22 | 130564096 |

Guest CPU / elapsed seconds and peak RSS in KiB were
26.78 / 26.94 / 260608 for the eight arms, 4.24 / 4.27 /
258492 for shift four and 24.09 / 24.26 / 375236 for the
integrated builds. The guest was stopped and removed.
The prior direct regressions added 6.10 M4 CPU seconds.
Initial audits, pilots, source and status checks and the
separately documented arithmetic, address and placement
replays are additional.
