# Full-width signed generalized Fermat square

## Protocol · December 21, 2026

Connect the [signed arithmetic](gfn_oriented.md) and
[parity-free carry](gfn_pair_envelope.md) across a whole
\(2^{21}\)-position physical square. The current carry
instruction reduction alone would be worth about 2.6–2.8%
of the transform and carry instruction count if transform
costs were equal. Variable orientation within the device
layouts could consume all of that. Test absorbing the first
two forward choices and the last inverse choice into the
layout. Use the two packed points \(D=3256033660,3536515844\),
with \(C=(256D)^2\) and signed digit radix \(C^2\).

* Require all eleven fields at full length to agree with a
  separate ordinary CPU square including negative inputs,
  zero, near-extreme words, folded scaling and wrap. Include
  intentional orientation and boundary damage. Check shared
  addresses, alignment, overlap and root order. A separate
  index review before implementation checked all 1,048,575
  original forward and mirror slots and the maps of six rows.
* Verify the actual refresh and export functions with no
  parity pointers. Start with \(1+C^2/2\) in every digit.
  Check the seed, the first refresh, a tripled square and
  a subsequent plain square, against independent closed
  formulas at every position. Reuse the table at high D,
  draw again and check the intermediate refresh at low D.
  Require agreement across the wide and signed fields,
  allowing equivalent balanced limbs. Reject wrong wraps,
  damaged field words and wrong export witnesses. Include
  a small exact integer check of the closed formulas.
* Compile the combined CUDA arithmetic locally to sm_75
  virtual instructions. Compare the full transform and
  carry total with the original paired engine on both
  inputs and multipliers. Require fewer total instructions,
  no virtual spills or calls in those kernels, no extra
  barriers and all arithmetic checks before considering
  native timing. Report table storage, transfers, uncertainty
  and any failed criteria. No discovery-time savings from
  compiler results. Keep the local trial single-threaded
  with low priority. No deep prime search.

### First compiler check and revision

The first implementation used natural root order within
the column layers and recomputed the whole shared address
for each masked index. The Clang probe gave 1,440, 3,328
and 1,425 instructions per 16-word lane. The total failed
the work gate even with the 770-instruction carry. Try
the same transposed root order at every run width, fixed
per-run address offsets, word-pair alignment, and folding
the mask into a common lane address. Retain the original
comparison including all three passes. Test the new
addresses under the full arithmetic protocol. Check whether
any advantage depends on the load alignment declaration.

## T4 protocol before timing

The transposed and padded schedule passed the local gate.
The [supervised comparison](gfn_pair_t4.py) uses an idle T4
with 210 s work cutoff, 1.32 CU/hour rate ceiling and the
usual watchdog and release reserve. Start at high D. Only
replicate a successful result on low D in reverse order.
Stop after failure and keep the current budget. Verify all
37 source hashes, command, actual device, receipt, meter
history, idle release and benchmark identities on replay.

The [trial](gfn_pair_trial.cu) advances the signed and
original paired engines beside the six-field reference.
Require the GMP prefix at steps 27 and 28, all eleven
damage alarms, fresh tables after verifying all branches,
and checked wide exports at every timed block. Draw one
common table per phase. Charge each branch its actual
refresh, the common table and its own last publication.
Use the higher combined table and refresh time including
initial preparation in a second comparison. Measure 1,584
mixed steps from the true packed prefix and 1,537 plain
steps from the same verified state. Use the earlier four
[balanced block orders](gfn_scalar_transition.cu).

Require both charged comparisons to save more than 1%
overall and a positive amount on each phase. Require
positive arithmetic gains on each half and for each
first-running implementation. Reject nonzero local bytes
or reported spills in any of the five transform and
carry kernels. Report missing compiler diagnostics. Keep
an audit of costs including every header and the packed
schedule via the [receipt checker](gfn_pair_replay.py).
For passing replicated results, take the larger observed
peak in each phase, floored by the previous protected
price times each matched ratio of means or peaks. Charge
at least the previous boundary rates and all existing
recovery, proof and candidate-generation costs. Include
the adverse price sensitivity and the conditional nature
of any extrapolation. Give no discovery discount before
both timing trials pass.

* High b9819758ea7092654fe40f7cacdb4c71e06282c6938d44ce8caa45aac10a96ea
* Low 9e533aa8d9ff0a6c91c7ece4b327e2f15a21e6fee2ff06fb3151a8335396bd7e

## Connected arithmetic

### Orientation in the physical layout

For a local run starting with A groups, put \(t=\mathrm{start}-A\).
At local depth d and subgroup g the natural zero-based
group is \(j=2^d t+g\) out of \(G=2^d A\) groups. The
[device layout](gfn_pair_transform.cuh) stores root j at
\(G+Ag+t\). The mirror root at \(G-1-j\) is \(-1/w\)
in the field. The one-level top run uses its own mirror.
For other runs the first two depths use positive reciprocals
in a separate direction-specific layout. The initial
inverse section has six entries, then ten padding entries
so every later section begins at a multiple of 128 bytes.

At forward nodes with bit one of j set, the signed split
requires \((b+a/w,a/w-b)\). Exchange the inputs, multiply
by the prepared \(1/w\), and use the ordinary split. This
negates the second child uniformly. All subsequent splits
are linear over the field and the terminal squares erase
that sign. At depths zero and one the required exchanges
are common across the lane. XOR the register index with
\(4(t\bmod4)\) on entry. At inverse nodes with bit zero
of j set, weight \(a-b\) by w and exchange the two outputs.
Other nodes weight the difference by \(1/w\). Leave the
last exchange for the store using XOR \(8(t\bmod2)\).
The changes use the same shared-memory barriers as the
original schedule. At depth two and deeper both choices
are determined by g during unrolling. The final four-word
groups share the two reciprocal entries across their last
forward split, two folded squares and first inverse.

All eight reorder directions had unique writers, full
coverage and one word per bank on each warp instruction.
The [block replay](gfn_pair_transform_test.cpp) verified
all 23,068,672 signed output words against an independent
natural-order square and the expected scale
\((2^{20})/2^{32\cdot5}\) for inputs scaled by \(2^{-64}\).
Replacing a prepared reciprocal changed all 2,097,152
outputs in the damaged field. A separate reviewer checked
the masks, signs, wrap and warp banks. The device layout
uses one launch per pass, down from two per pass. Root
storage rises from 92,274,688 to 129,185,408 bytes.
The expanded table is reusable across the entire grid.
Increased cache pressure could consume the arithmetic
gain even though the data arrays keep their prior sizes.

### Refresh, export and oracle

For the [new boundary](gfn_pair_boundary.py) the six
smallest primes recover each signed digit. The centered
weight mass is at most 3,332,374,528. Replacing the CRT
reciprocals by \(2^{-30}\) in the quotient estimate has
error below .161 including the digit term. The 52-bit
fractional projection error plus the omitted predecessor
is below \(3.701\cdot10^{-7}\). The estimate for the
wide split has error below .776 before rounding, so one
correction suffices. Check the signed range, all eleven
fields, all six wide fields and the two adjacent carries
with null parity pointers. The separate small controls
accepted 5,120 refresh digits and checked 122,880 wide
words. All twenty adjustments occurred at each base.
Tests rejected 118 bad input images, 240 staged mutations
and 40 changed witnesses.

In the [connected oracle](gfn_pair_connected_test.cpp)
write \(X=C^2,\ S=1+X+\ldots+X^{n-1}\). The successive
mathematical inputs are \(aS^e(1+X/2)^e\) for
\((a,e)=(1,1),(3,2),(9,4)\). In the negacyclic ring
multiplication by S gives twice the inclusive prefix sum
minus the full sum. Apply this recurrence to form \(S^e\)
with signed 128-bit coefficients of size at most \(n^3\).
The nonconstant terms of \((1+X/2)^e\) have a factor
\(X/16\), leaving a small integer polynomial. Split each
numerator into a multiple of 16 and a remainder in
\((-8,8]\). Carry the multiple to the next low limb with
negative wrap, keeping the remainder times \(C/16\) as
the high limb. Here \(16\mid C\) on the two packed
inputs. At shift one multiply the remainder by C before
dividing, since 16 need not divide C there.

For each of the \(2n\) wide limbs, the decoded difference
from the oracle proposes a carry \(t_i\in\{-1,0,1\}\)
by rounding to the nearest multiple of C. Verify the exact
difference \(Ct_i-t_{i-1}\) with \(t_{-1}=-t_{2n-1}\)
and check all six stored words directly against the predicted
integer. The differences telescope modulo \(C^{2n}+1\).
The reference deliberately chooses the opposite half tie
at the seed. Direct GMP evaluation agreed at five smaller
lengths per input and all three powers.

Both complete tripled and plain square sequences passed.
Nine boundaries, including the intermediate redraw at low D,
matched across 18,874,368 signed positions and 226,492,416
wide words. All nine detected the wrong wrap and rejected
a changed final signed word, a changed final wide word and
an incorrect final witness at both ends. The host replays
ran under undefined-behavior checks.

### Compiler comparison

On the revised table and address schedule Clang 22 compiled
the signed forward, middle and inverse passes to 1,260,
3,079 and 1,248 virtual instructions per 16-word lane,
with four, eight and four barriers. The signed carry used
770 with two barriers. The [compiler replay](gfn_pair_connected.py)
checked 243, 491 and 837 instructions in refresh, conversion
and validation. These boundary kernels do not execute on
every square. The source declarations in the local compiler
stub omit native occupancy constraints.

| Static work per square | Original | Signed |
| --- | ---: | ---: |
| Transform, prior scalar declarations | 8,413,511,680 | 8,055,291,904 |
| Transform, aligned root pairs | 8,460,959,744 | 8,055,291,904 |
| Transform and carry, prior, low plain | 10,332,834,816 | 9,682,911,744 |
| Transform and carry, prior, low tripled | 10,313,810,688 | 9,682,911,744 |
| Transform and carry, prior, high plain | 10,328,607,232 | 9,682,911,744 |
| Transform and carry, prior, high tripled | 10,320,152,064 | 9,682,911,744 |

The aggregate reduction was 6.12–6.29% versus the previous
declarations and 6.55–6.72% with both root types aligned
to eight bytes. No local accesses or calls appeared in
the compared PTX kernels. The complete generated benchmark
also passed the separate Clang host and device syntax check
with temporary runtime declarations.

## T4 results at high D · December 21, 2026

Attempt `fe729bbcf2744d508521d847a15ef7c8` ran on a Tesla T4
with CUDA 13.0.88 and host compiler g++-13. All 37 source
files matched the pinned high manifest. Both GMP checkpoints,
eleven damage controls and all eight timed block comparisons
passed. The mixed phase included 771 triples in 1,584 steps.
The plain phase added 1,537 steps. Each row below compares
the same input states and step counts.

| Timing scope | Original ms | Signed ms | Extra time |
| --- | ---: | ---: | ---: |
| Arithmetic, original first, 1,560 steps | 7,463.069 | 7,906.081 | 5.9361% |
| Arithmetic, signed first, 1,561 steps | 7,477.952 | 7,826.639 | 4.6629% |
| Arithmetic, all steps | 14,941.021 | 15,732.720 | 5.2988% |
| Actual draw, refresh and last export included | 14,971.772 | 15,762.858 | 5.2838% |
| Common peak draw and refresh, last export included | 14,986.177 | 15,777.331 | 5.2792% |

The signed implementation lost every block. Its arithmetic
took 4.9432% longer in the first half and 5.6466% longer in
the second. With actual overhead it took 5.2356% longer in
the mixed phase and 5.3336% longer in the plain phase.
An independent calculation from the raw report reproduced
the order splits and both charged totals. These are paired
observations on one device. The high trial failed the
predeclared performance criteria, ending the comparison
before the low trial.

Forward, inverse, middle and the two carry kernels used
64, 64, 80, 59 and 59 registers per thread with 2, 2, 3,
4 and 4 active blocks per SM. Each reported zero local
bytes and zero spill loads and stores. Timing alone cannot
identify how much of the loss came from the 40% larger
root table. A future layout test would need to isolate
table traffic while holding signed arithmetic fixed.

Report SHA-256
`e1447fa479f21f29db0f691a136bf68389d9404a5d4fb506fc89dab6c14f9761`.
Build 15.903 s, trial 125.287 s, receipt at 153.306 s.
All 43 live checks were within the zero-balance allowance
at a peak rate of 1.32 CU/hour. The first release check
timed out. Both the assignment list and the dedicated
notebook lookup confirmed this runtime had ended while
another assignment was active.

The original receipt closed at 402.831 s with zero
assignments, zero CU/hour and zero metered CU. The
0.147705 CU ceiling estimate includes the wait for
account-wide idle status. The final offline replay
verified the receipt and rejected the proposed speedup.
It took 0.59 CPU / 0.76 wall seconds on the M4.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_pair_replay.py fe729bbcf2744d508521d847a15ef7c8
~~~
