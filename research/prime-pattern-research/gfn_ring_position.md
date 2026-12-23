# Does the split-column gain persist at equal launch positions?

## Design before timing · December 21, 2026

The [first pilot](gfn_ring_split.md#pilot-result) failed its
drift gate and the position gains differed by 2.44 percentage
points. The six permutations in each phase used different inputs.
Test the split at identical inputs in every position with twice
as many warmup rounds. Preserve the first result. A pass here
would justify a reference-checked sustained two-shape comparison.

* Keep the same two control kernels C and D, split R and
  original shift-four constants. Use seed 0x6B93F2A7 for the
  new trajectory's 16-bit draws. Keep the original dense tests,
  corruption controls, 28-step prefix, ordinary replays,
  occupancy and stack checks. Check the complete device source
  against the previous kernel digests. Use one idle zero-balance
  free T4 under the supervisor with a 340-second work limit.
* In each round, use a single 33-step mixed input and a single
  32-step plain input. Repeat each with all six orders of CRD,
  reading the same initial image and draws on each repetition.
  Use CRD, CDR, RCD, RDC, DCR, DRC on even rounds and the exact
  reverse on odd rounds. Alternate the starting phase. Check
  both extra arms on each slice plus the C image against its
  first result across all orders. Replay the ordinary arithmetic
  once per round and phase. Advance the phase by one slice only
  after the sixth order. Refresh both draw tables before rounds
  8, 16 and 24.
* Run 32 rounds. Preheat 0–23 and score 24–27 and 28–31
  without discarding any samples. The 96 scored slices repeat
  16 different inputs, 3,120 timed steps per arm. Report the
  per-slice faster control F, C and D, and the lower of the
  two control totals at each fixed round, phase and launch
  position. Require at least 1% pooled savings against each
  comparator, .5% per phase against F and positive gains against
  F in each phase half. Require positive position-matched gains
  at all three positions in each phase. Require positive savings
  before and after each individual control in each phase and no
  1% pooled control-vs-control win. Limit absolute half drift for
  all arms in each phase and duplicate discrepancies within each
  half and phase to 2% relative to the smaller time. Check the
  slower half, exact checks, meter and release. No price credit
  from this experiment in isolation.

## Frozen controls

The [driver](gfn_ring_position_t4.py) changes the probe success
string and timing harness. All original arithmetic and kernel
headers have the exact previous digests. The 19-file SHA-256
of the sorted source hash map is
`aa1d5470da4e6de5c7f0f60a03d26b52b21ce72d5f86d52d7884ed4ae1b8a867`.
Host and sm_75 syntax passed. The prefix replay recovered all
3,168 bits including 143 triples in the 264 distinct scored
mixed steps and four at slice ends. The preflight took 1.42
M4 CPU seconds, peak RSS 98,811,904 bytes. The availability
check showed idle with zero balance and zero CU/hour.

All four pilot losses came in the last half with R running
first. Additionally report the final half at each matched
position in each phase. Require positive R-first savings in
the second half of both phases to claim a gain that persists
when R runs first. Treat all order diagnostics as descriptive.

## Arithmetic and comparison checks

Independent source inspection confirmed the three refreshes,
64 ordinary replays, 320 repeated C comparisons, and mixed
triple counts 17, 17, 17, 19, 21, 15, 17 and 20 for the
eight scored inputs. The full mixed trajectory uses 542
triples. Each phase restores its own fork. The comparison
requires the first C output saved to a separate 23,068,672-word
array to match every later C output from the same input.
The timer covers the complete arithmetic on each slice.
Restores, fresh draws, comparisons and extra ordinary
replays are outside the two CUDA events.

For each phase, round and position j, sum the two times of
arm A at j into \(T_{A,j}\). Charge the control for j at
\(\min(T_{C,j},T_{D,j})\). Sum those minima across groups
before dividing total R time by the result. This tests the
same input and position while favoring the faster duplicate.
F instead takes a minimum separately for each of the six
permutations, comparing different positions in a given order.
R occupies each place twice at symmetric repetition indices.
For example, R runs first in repetitions three and four.
This balances a linear trend against the control average.
Nonlinear changes in temperature or effects of earlier launches
can still influence the comparisons.

The [verifier](gfn_ring_position_replay.py) accepted a synthetic
462-line valid transcript and rejected ten malformed records.
Eight scoring fixtures covered drift at and above 2%, duplicate
bias, a tie, weak phase, loss at one position, loss limited to
the hot first position and a uniform gain. They took 1.39 M4
CPU seconds together. Independent source review used .61 CPU
seconds. No pilot samples enter the scored estimates.

## Measured result on the shift-four T4

The split schedule took 13,853.819 ms over 3,120 scored steps.
The faster control on each slice took 14,370.195 ms in total.
The difference was **3.593381%**. All 96 slices favored the
split schedule. These were 16 inputs run in six orders each.
Independent replay also found wins in 48 of 48 comparisons
matched by input and launch position, saving **3.783148%**.

| Phase | Split ms/step | Faster control ms/step | Time saved | Largest half drift across arms |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 4.438174 | 4.602656 | 3.573639% | 0.745875% |
| Plain | 4.442546 | 4.609106 | 3.613712% | 0.900486% |

The last half with the split running first saved 3.627646%
mixed and 3.888880% plain against matched controls. All timing
and arithmetic checks passed. The next test is a sustained
comparison on both workload shapes with the reference arithmetic
and verification costs included.

Attempt `3945a1011b3c4d859109a4508bf27866`, report SHA-256
`cef06cc129930b361e80f1f35b13ea8e21debb9e5407e8e6633633b543605d37`.
Build 12.744 s, trial 177.378 s, report received at 199.547 s.
The runtime list cleared before the consumption meter. Release
was confirmed at 376.815 s. All 55 checks passed, peak rate
1.32 CU/hour, conservative elapsed equivalent 0.138165 CU,
zero billed. A fresh read confirmed zero runtimes and zero CU/hour.

Replay offline with the archived report and receipt.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_position_replay.py 3945a1011b3c4d859109a4508bf27866
~~~
