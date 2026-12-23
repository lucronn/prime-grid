# Matched protected intervals for the parity-assisted GFN square

## Protocol before integration · December 21, 2026

The [signed alternating transform](gfn_skip_layers.md)
reduced sm_75 body visits by about 26% versus the original
ring and 6.23–6.30% versus the folded trial. Carry pressure
can erase the latter margin. Compare elapsed time on the
original ring and the new complete parity path using the
[existing sustained protocol](gfn_ring_interval.md).
This comparison measures the combined change. Preserve
the separate folded comparison and all existing source pins.

* Use the original six-field engine and signed paired
  control. Seed the revised engine directly at three,
  run the 27+1 prefix under the new fields, require the
  independent GMP check, the signed range and wrap checks,
  and the extra parity controls. Freeze each phase before
  drawing its own fresh table. Run and measure the new
  refresh, export and validation as well as the controls.
* To remove differences in the representation at the start
  of the timed workload, re-encode the refreshed original
  ring's exact signed digits in the revised fields with
  parity. Validate both against one wide image and witness
  before snapshotting. Include both the native refresh
  and the full cost of preparing and checking this matched
  start in the conservative comparison. Inspect error
  handling at wrong sign, scale, field and parity.
* Alternate disjoint parity buffers on every revised step,
  including strict exits. Restore a clean field and parity
  image for every replay. Require independent value checks
  at each reference block and first continuous exit, then
  exact matches against each arm's own checked endpoints.
  Test odd and even lengths and stale output buffers.
  Use the same field input, work, scratch and draw addresses
  for both arms. Keep the original orders and warmups.
* Require independent source and resource checks, original
  price floors, order and phase tests, and independent
  allocations for shifts one and four. Use only a free
  supervised T4. Preserve complete costs including proof
  and replay at the same two densities. Compiler and host
  checks alone earn zero elapsed credit. Before requesting
  an allocation verify the generated headers on the host,
  inspect integrated CUDA builds, and replay synthetic
  receipts including malformed controls.

## Same input in two sets of fields

The [worker](gfn_skip_interval_t4.py) starts each engine
with the witness 3 scaled by \(R^{-2}\) for \(R=2^{32}\).
The revised engine sets just the first parity byte to one.
Run its own refresh and the first 28 steps under its own
eleven fields. At checkpoints decode each arm independently,
validate the full wide digit image and wrap witness against
its signed words, and compare the value with the six-field
engine. The revised export also checks every parity bit.
The first 27 steps and next one retain the original GMP
relation test. The plain phase inherits all words, parity
and the six-field image before independent fresh phase draws.
The revised engine is included in all three refresh timings.

### Exact conversion for timing

Equivalent integers can have different signed digits.
The [conversion](gfn_skip_bridge.py) is a separate operation
on a freshly validated original image after redraw and
before saving either starting interval. Let x denote one
digit, let \(q_j\) be the last six of the original fields,
\(P=\prod q_j,\ M_j=P/q_j\). Use the existing signed
refresh weights \(t_j\) centered modulo \(q_j\) and
congruent to \(x/M_j\). Then
\[
 t_6=-\left\lfloor(\sum_{j<6}t_j+2^{29})/2^{30}\right\rfloor,
 \qquad x=\sum_{j<6}t_jM_j+t_6P.
\]
Indeed the exact CRT quotient is integral, and replacing
the six denominators by \(2^{30}\) and omitting \(x/P\)
costs at most
\(\sum |q_j-2^{30}|/2^{31}+|x|/P<.160157\)
on the signed digit interval. Its magnitude is at most
three. Since every cofactor is odd, the sum of all seven
weights gives the parity of x.

For each destination field p take the seven centered
residues of \((M_0,\dots,M_5,P)/R\bmod p\). The
[device code](gfn_skip_bridge.cuh) forms the signed dot
with the weights, then applies a single Montgomery
reduction to obtain \(x/R^2\bmod p\). The sum of weight
bounds is 3,332,374,531, below R. Thus the numerator
has magnitude below \(Rp/2\), sufficient for a strict
signed output in \((-p,p)\). The maximum per-row
absolute bound is 1,257,877,908,216,646,612.

The six source planes suffice only after checking all
eleven. The revised export validator checks the new
words and parity against the **same frozen wide output
and carry witness**. An invalid checkpoint fails before
publishing the staged buffers. The extra timing charge
includes the source export and validation plus conversion
and destination validation. The separate host comparison
against the six-field engine remains outside all three
arms' boundary timings.

### Restarts and continuous exits

The [interval loop](gfn_skip_cross.cuh) includes parity
in both snapshots for both phases. The extra live copy
comparison sets mask bit 8 on a parity mismatch. Its
deliberate error and the parity export mutation bring
the checkpoint controls to 20. Before each replay, copy
the signed input and, on the revised arm, all parity into
the live buffers. Check both against the snapshot before
the timer. Poison the other bank on the first replay.
The two arms use identical field input, work, draw and
scratch addresses, with separate root banks and two
2 MiB parity buffers on the revised side.

Pass addresses of the live parity pointers in the
cooperative launch arguments. Swap their values after
each enqueue and again after the ordinary final carry.
The continuous trial uses a local pointer copy. In
particular the 1,537-step plain trial finishes on the
other bank, while the 1,584-step mixed trial ends on
the starting bank. The first continuous exits are
independently checked against the six-field endpoint.
Every replay checks the exact bytes of its own validated
24-slice endpoint, including parity. All 12 paired
rounds retain the original order and sensor schedule.
Four warmups leave 24,968 scored steps per arm.

## Offline evidence

The [conversion oracle](gfn_skip_bridge_test.cpp) passed
4,096 digits for each of two timing inputs using exact
integer arithmetic. Across 90,112 signed field words and
8,192 parity bytes, wrong scale changed 90,090 residues.
The test included guard extrema, signed representatives,
centered endpoints and six input and parity bit controls
per input. A second direct-integer calculation checked
4,103 digits in each direction.

With Clang undefined behavior checks, the [packaged
boundaries](gfn_skip_interval_check.cpp) passed at both
full physical lengths of 2,097,152 digits. Each replay
uses 4,096 signed test values with a position-dependent
permutation, both signs of the field representative and
a nonzero wrap. The draws keep the exact floor over
\(2^{-16}\) away from a discontinuity so the integer
oracle can test refresh independent of the projection.
Check all eleven source and destination planes against
one wide checkpoint, then the new export of the refreshed
state. Compare every output directly with exact modular
arithmetic and its predecessor. This checked 46,137,344
converted words and another 46,137,344 refreshed words.
Changing each source or destination plane, parity,
the last wide word, or the sign of the wrap witness
was detected. Keeping pre-refresh parity instead of
the new bits changed 1,053,988 / 1,052,738 positions
at shift one / four.

The [tagged replay](gfn_skip_launch_check.py) ran the
actual host timer with launch stubs. It checked both
initial banks, counts 1, 2, 64, 65 and 66, the two
full intervals and their segmented equivalents.
The 36 top-level traces covered 220 timer calls,
25,540 cooperative launches and 220 ordinary exits.
Both missing swaps, both poisoned paths, wrong final
multiplier, zero count and unsupported multiplier were
detected on each input. Device execution is still needed
to test synchronization on the hardware.

### Native builds

Both [67-file packages](gfn_skip_interval_check.py) passed
the isolated driver, compile arguments and independent
3,197-bit schedule comparison. There are 784 / 796
triples in the mixed interval. The packages compress to
99,004 / 98,920 bytes as transmitted. Source map digests

~~~text
one  3e3a053ebd307dc626df04a5f83fddcef706c946f7494248f4620e04e12c2f82
four e46e75331c1baa9d714097428c2b28436d461528f1755dc1e75a823f3047d245
~~~

The complete CUDA 13.0.88 sm_75 builds have the same
normalized instructions and operands at all 23,136
original sites as the earlier [fold worker](gfn_fold_reuse.md)
and all 19,664 revised sites as the earlier [stand-alone
builds](gfn_skip_layers.md#nvidia-sm_75-assembly).
A separate parse agreed. The original control here is
the 233,367,712-body-visit implementation. The
172,542,816–172,673,888 revised counts include carry
and parity. The arithmetic count drops 26.007807–26.063972%.

Both compiler and resource reports have zero stack,
local and spill bytes in all 19 measured kernels per
worker and the four new conversion and validation kernels.
Three separate auxiliary instantiations in each executable
spill, outside the compared timing paths. The new pipeline
and columns use 64 registers and 32 KiB each, middle 78
and 17 KiB, exit carries 62 and 16 KiB. The conversion,
refresh, wide export and validator use 64, 30, 60 and 36
registers respectively. Runtime residency is an independent
gate on the device.

Both synthetic 194-line transcripts with the real compiler
records passed. The [regression driver](gfn_skip_interval_fixtures.py)
rejected 353 cases per input, including a malformed
replacement for every line, ordering and budget errors,
lost occupancy and compiler mismatches. The synthetic
durations serve only to exercise the receipt and price
rules. The [reader](gfn_skip_interval_replay.py) charges
the largest measured conversion on the revised side in
addition to the common draw and refresh ceiling, keeps
the export floor and deducts both measured conversions
from available trial wall time.

### Sensitivity to conversion time

Use the [frozen 32-way comparator](gfn_ring_interval_cost.py)
at 112,729.032848 / 113,852.375993 T4-years for the timing
test. With J full jobs, A retry cap and Y seconds per year,
each extra millisecond charged at every preparation costs
\[
 (318J+1.05A)\,683/(1000Y)
\]
T4-years, or 10.874961 / 10.984861. Direct repricing
agrees within \(10^{-40}\) T4-years. With all other
fees fixed a hypothetical uniform 1% reduction in time
per step saves 1,080.465505 / 1,091.391244 T4-years before
conversion. It breaks even at 99.353506 / 99.354126 ms of
extra preparation. At a hypothetical 10 ms conversion
the corresponding reductions are 971.715895 / 981.542636
years or .861993% / .862119% (1.008695× / 1.008696×).
These are thresholds for judging a measurement. The
[refined accounting](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
uses a separate verification price and gets no new
time credit from this analysis.

### Replay of the actual restart controller

The [restart test](gfn_skip_restart.cpp) compiles the
packaged snapshot, phase order, block and uninterrupted
controller code with 256 tagged positions. It uses local
copies for device memory operations and replaces the
arithmetic with deterministic updates under two distinct
representations. It runs the actual image comparison
at every offset, replacing just the grid launch with
nested loops. Both original and revised paths must use
the same field input, work and scratch addresses during
all timed intervals.

Across both schedules the test exercised 96 field restores,
48 parity restores, eight first-exit audits and 99,872
scored step dispatches. Both schedules detected a corrupted
word on restore, corrupted parity on restore, an incorrect
control exit, a different reference value, a changed
revised word, a changed output parity bit and publishing
the wrong bank after an odd interval. These 14 controls
are separate from the 14 timer launch faults.

## Reproduction and resources

Use the project directory and the [pinned low-priority
single-thread command](gfn_direct_sass.md#reproduction).
Create an empty temporary folder for the two workers.
With that Python prefix run

~~~text
gfn_skip_bridge.py
gfn_skip_launch_check.py
gfn_skip_interval_check.py stage /tmp/skip-workers
gfn_skip_interval_check.py replay /tmp/skip-workers
~~~

In a disposable single-core Debian 13 ARM64 guest install
g++-13 and libgmp-dev. Unpack the seven pinned CUDA 13.0.2
archives as in the compiler setup above. All SHA256 values
were rechecked against the pinned NVIDIA manifest. Copy
only the one and four staging directories and toolkit to
the guest. Add the toolkit bin to PATH and lib to
LIBRARY_PATH. Run each compile.json argument list from
its own directory at nice 19 and save standard error as
full_compiler.txt. Run cuobjdump --dump-sass check and
cuobjdump --dump-resource-usage check into assembly.txt
and resources.txt in the same directory. Return these
three files per input to the staging directory. With
the same host prefix run

~~~text
gfn_skip_interval_check.py audit /tmp/skip-workers
gfn_skip_interval_fixtures.py /tmp/skip-workers
~~~

| Selected M4 checks | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Integer conversion oracle | 1.21 | 1.51 | 74,186,752 |
| Tagged launch replay | 2.41 | 2.93 | 122,355,712 |
| Shift-one Clang syntax and three validators | 2.91 | 3.46 | 123,125,760 |
| Two pinned packages and isolated imports | 1.23 | 1.33 | 81,330,176 |
| Full conversion and refresh first run | 5.18 | 5.77 | 308,822,016 |
| Full replay including restarts | 6.37 | 7.59 | 308,822,016 |
| Integrated assembly and resource audit | 1.17 | 1.26 | 157,548,544 |
| Synthetic receipts with real compiler logs | 3.44 | 4.00 | 83,460,096 |
| Preparation sensitivity | 2.13 | 2.15 | 78,151,680 |

The two guest builds and disassemblies used a total of
24.47 CPU / 24.92 wall seconds, peak 374,188 KiB. The
1 GiB guest was shut down and deleted. Independent
arithmetic, instruction and placement checks took .18,
.19 and .27 CPU seconds respectively. Setup, earlier
fixtures, provisioning and transfer are additional.

## First T4 request

The shift-one request on December 21, 2026,
4b7793b8e9e6424baf564cf6cd8e841d, returned HTTP 503
before assignment. The supervisor closed the budget
after 64.34 seconds including its delayed assignment
check. The archived 67-file source matches the manifest.
The archive has no endpoint and no report. Both meters
and a subsequent independent account read showed zero
balance, idle, zero CU per hour and zero metered units.
The M4 controller used 1.87 CPU / 66.80 wall seconds
with 126,681,088 bytes peak. The earlier 59-file
folded experiment retains its separate source pins.

The next hardware test is gfn_skip_interval_t4.py
--point one --run with the supervised free T4 gate.
Replay the released identifier with
gfn_skip_interval_replay.py. If it passes, use a fresh
assignment for --point four --run, adding --replication
and the second identifier to the first replay. Require
the original per-phase, order, drift and pooled price
tests, then an independent timing and price audit.
There is no new timing credit and no qualifying prime.
