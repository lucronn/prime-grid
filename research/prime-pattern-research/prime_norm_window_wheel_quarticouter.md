# A second quartic T4 row, outer transforms and trace interpolation

## Protocol · December 20, 2026

The [first device test](prime_norm_window_wheel_quarticdevice.md)
favored the shifted cyclic path. Its register-heavy center fusion
lost. Change to \(X=2^{83048220}\), \(N=X^4+X^3-7X^2+1\), a second
100,000,022-digit TF17 survivor with the opposite cubic sign,
new signed multiplier and four new field primes. Keep the same
52/53-bit widths and eight channels to control the geometry.
Use seed 20261220490, one fixed six-bit threshold per digit and
force the last input to the negative limit and its threshold to
zero. Run eight connected squares at scales 1,3,1,1,1,1,1,1.
Use GMP on the original integer to freeze the full output digests
at steps one, two and eight before the GPU test.

Compare five paths.

* Negative packing and shifted cyclic packing repeat the control
  comparison on new fields.
* Outer fusion on the same cyclic fields combines each outer
  512-point transform and adjoining phase and transpose. This
  removes 384 MiB of global array accesses per square while
  keeping eight live Gaussian pairs per thread.
* The trace variant shares the four projections of each input,
  uses a sum of the four roots' evaluations to reconstruct one
  output, and folds the Lagrange denominators into the existing
  inverse weights. It also switches the odd placement to the
  adjacent word, with the required cyclic correction. Including
  weights, the endpoints use 26 field products per input digit
  and field, down from 36. Reading each source block once
  per field in place of four times eliminates up to 288 MiB
  of logical input reads.
* Joint enables both changes together on the same fields.

For each arm require three full GMP digest matches in the checked
pass and direct digit and trit agreement at the end of every
timed visit. Use 10 visits per arm with a five-row Latin schedule
starting at 0,1,4,2,3 and shifting the arm labels modulo five.
Reverse each order for the second half. This balances positions
and pair leads. Include all stages from recoding through final
carry inside CUDA events. Record separate component times for
diagnosis. Compare pooled time, median paired fractional saving,
each half and each lead group. Require agreement in direction
on all six measures to retain a change. The primary comparison
is joint against the cyclic control. Check each change alone and
the prior sign comparison as secondary results. Report clocks
and register pressure. Use the same 11 releases, proof and
probability assumptions as the previous study for sensitivity
to the measured times. Charge setup and compilation. This is
a short supervised benchmark, with no full primality search.

## Confirmation plan after the eight-step trial

The joint mean was 13.236806 ms against 22.679805 ms on the
cyclic control. That saves 41.6362% per square. Recheck the
combined gain on the earlier polynomial, returning to all four
original fields and a positive initial carry. These fields were
previously timed with the original methods. They have not been
timed with the new methods. Use a fresh input and threshold stream
from seed 20261220491 and 16 connected squares at scales
1, 3, 6, 1, 1, 1, 3, 1, 6, 1, 1, 1, 1, 3, 1, 1.
Keep the same five arms, balanced order, timing and checks, now
at steps 1, 2 and 16. Require the joint gain to survive the
same six comparisons on the second polynomial. This measures
the combination of memory layout and arithmetic changes.

Freeze a revised schedule based on the eight-step observations
before collecting the second timing. The old schedule uses 59
bits through bin 14 and 60 thereafter. Extend the 59-bit stream
through bin 102 and end the 60-bit stream at bin 120. The
search of 2,350 alternatives selected 2,220,841 slots, whose
independent rational score of .499950832 missed .50. Charge
512 extra primary tests in the last release, within its quota,
for 2,221,353 total. The decimal and two rational checks then
give .500081474, .500032374 and .500034287. Fix this schedule
for confirmation and compare it to the prior 11 releases with
the matched positive control at .8 and 1 ns per phase. Retain
both fixed-schedule comparisons and include proof and setup.

## Eight-step measurements

The [archived T4 report](<../experiments/short-transform-332268407/race/cuda-quartic-96/dceea17b61974a57baa7693ec412bba1/report.json>)
has SHA-256 365cf890eb4c411bfc06a6945f7ed9d00411c30fe04ea5bf79c5478b8ae70942.
The [controller](prime_norm_window_wheel_quartict4.py) checked
the assignment receipt, build command, archived code, clock and
visit order and all 15 endpoints. An independent decimal replay
from the receipt and event log reproduced the means, margins
and calendar. Each timed visit comprised eight dependent squares
after resetting the input, trit and error flag. All 50 final
arrays and trits matched the checked negative trajectory.
Only eight distinct steps were exercised on this input.

| Path | Mean ms/square | Average sampled SM MHz | Saving vs cyclic |
| --- | ---: | ---: | ---: |
| Negative | 23.562445 | 1247.25 | −3.8917% |
| Cyclic | 22.679805 | 1284.00 | 0 |
| Outer fusion | 22.094337 | 1250.25 | 2.5814% |
| Trace and layout | 13.815788 | 1239.00 | 39.0833% |
| Combined | **13.236806** | 1222.50 | **41.6362%** |

Cyclic beat negative 10/10 times by 3.7460% pooled on the
new field pairs, repeating the earlier sign result. Each new
variant won 10/10 against cyclic on identical fields.
The combined saving was 41.6171% by paired median, 41.6530%
and 41.6193% by half, and 41.5810% and 41.6913% by lead
group. Dropping the first round gives 41.6243%. The combined
method beat trace and layout alone by 4.1907%. All comparisons
used 5,000 MHz memory. Clock readings bracket visits and do
not integrate frequency within each visit.

| Diagnostic stage, ms/square | Cyclic | Combined |
| --- | ---: | ---: |
| Recode | .428588 | .428512 |
| Projection | 7.059424 | 1.415240 |
| Forward outer and transpose | 2.721440 | 2.421480 |
| Inner transforms and square | 3.875368 | 3.908448 |
| Inverse outer and transpose | 2.712648 | 2.493656 |
| Interpolation | 4.673732 | 1.424736 |
| Carry | 1.237188 | 1.238360 |

Each diagnostic replays a full chain after primary timing.
The two endpoint stages fell from 11.733156 to 2.839976 ms.
This comparison bundles the trace identities, paired loads,
shared projection and rearrangement. A tiled four-root control
would isolate the arithmetic contribution. The outer kernels
used 86 and 80 registers and 16 KiB shared per block. Trace
projection and interpolation each used 78 registers and 12 KiB,
versus 52 and 72 registers for the old pair. The queried kernels
reported zero local bytes. Removed array accesses are counts
from the source. Device DRAM transactions were not measured.

### Arithmetic

Write \(f(Z)=Z^4+tZ^3+vZ^2+1\), \(t^2=1\). Newton sums
of the four roots to degrees zero through three are
\(4,-t,1-2v,t(3v-1)\). Subtract three evaluations from their
weighted digit sum to obtain the last. Divide each exit
weight by \(f'(x)\) at its own root. The four coefficients of
\(f(Z)/(Z-x)\) in ascending order are
\((x^3+tx^2+vx,x^2+tx+v,x+t,1)\).
Their sums over all four roots are \((0,2v,3t,4)\).
Taking differences from the last weighted value leaves three
dot products of length three plus the explicit sums.
[The trace kernels](prime_norm_window_wheel_quartictrace.cuh)
implement 13 products per scalar and field at each endpoint
including weights.

For adjacent packing let \(F=E+iO\), with \(E,O\) the
transforms of even and odd words. Then
\(D_k=(F_k-\overline{F_{-k}})/2=iO_k\).
Subtracting \((1+z)D_k^2\) from \(F_k^2\) replaces the
odd-odd term by \(z O_k^2\) and keeps the cross term.
Multiplication by \(z\) advances one cubic class and multiplies
the binary frequency by \(\omega^k\). The companion correction
is the conjugate, with a single write at zero and Nyquist.
The [center](prime_norm_window_wheel_quarticdevice.cu) uses
the same factor three on both squares. The
[outer transform](prime_norm_window_wheel_quarticouter.cuh)
joins two rows and uses the same symmetric middle phase
as the standalone transpose.

The [GMP oracle](prime_norm_window_wheel_quarticdeviceref.cpp)
works on the full integer. Its scaled square uses
\(Y=(z-(z\bmod X^2)N)/X^2\), followed by reduction and
independent balanced unpacking. Direct substitution found no
divisor among 12,251 primes through \(2^{17}\). Local radix-two
replays of all three arithmetic paths matched step one.
The independent outer-row simulation checked 3,145,728 pairs
each way. A scalar replay of both trace polynomials made 98,304
comparisons. The two-polynomial carry simulation checked
41,943,040 digits.

The signed trace is safe on these two rows, with magnitude
at most \(42\cdot 2^{53}\). Direct use on \(t=-1,v=239\)
can reach \(1198\cdot127\cdot2^{46}>2^{63}-1\) by choosing
signs and recoding at a 53-bit position. The specialization
rejects other coefficients at compile time. Generalization
needs a wider or modular sum, verified carry and parity rules
for the new row and fresh timing. A possible stress case is
\(a=83,050,879,t=-1,v=239\), which also survives TF17.

## Conditional cost at matched odds

The [schedule calculation](prime_norm_window_wheel_quarticdevicecost.py)
includes the full 2.171291 s startup per candidate, 318 copies
of the 19.399 s build, earlier handoff, input and reserve costs,
and 108.119 projected days for the independent wider base-six
proof. One primary on this row would take 50.893 days at the
short-run combined mean, versus 87.200 for the control.

| Schedule and arithmetic | .8 ns/phase, years | 1 ns/phase, years |
| --- | ---: | ---: |
| Previous 11 releases, cyclic | 525,276.75 | 525,283.44 |
| Previous 11 releases, combined | 428,657.89 | 513,181.03 |
| Revised 11 releases, combined | **310,534.91** | **310,541.60** |

On the previous schedule the final CPU release binds, reducing
the net gain to 18.394% or 2.304%. The revised caps through bins
2, 6, 13, 22, 33, 48, 67, 87, 102, 115 and 120 use depths
52, 56, seven at 59 and two at 60. Charging 28,105 extra slots
brings the workload to 740,175,335,542,939 squares. The new
queue occupies the T4 for 310,465.86 years and the M4 for
250,276.61 or 299,885.58 concurrent years. It leaves the GPU
waiting 68.32 or 75.01 years at the start plus .7341 years
of overhead. The matched reduction is 40.88% or 1.692×.
Repricing halves and excluding the first round gives savings
from 40.86% to 40.90%.

The 159-row census has 109,970,845 raw positions, of which
9,363,968 survived TF17 in the new prefixes. A second scan
counted 8,846,924 through TF18. The independent checks used
[the original conditional prime rate and shortage assumptions](prime_norm_window_wheel_quarticramp.md).
Reducing the prime rate by 1% gives .496598. Changing the
survival multiplier from .9 to .88 gives .499888 and doubling
variance gives .499517. The physical repeats each checked 264
phase observations. Both met the .8 ns plus setup price, with
maximum fractions .8340 and .9954. These projections assume
the same throughput across the panel and sustained runs.
A timed short trajectory does not establish that transfer.

### Replay and resource use

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quarticdevice.py --host --outer --reference
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --outer --verify dceea17b61974a57baa7693ec412bba1
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdevicecost.py --outer dceea17b61974a57baa7693ec412bba1 --physical
~~~

CUDA 13.0.88 compiled in 19.399 s. The process took 15.028 s
including 2.584 s of checks. Through release the allocation
lasted 48.447 s, estimated .017764 CU at 1.32 CU/h. There
were 13 supervised meter readings and zero observed change
in paid balance, which started at zero. Release and a fresh
account query both reported zero assignments and zero CU/h.
The first local reference and the repeated GMP and host replay
took 7.62 and 11.84 CPU seconds, with peak RSS 769,196,032
bytes. Local syntax and full PTX generation used 2.37 CPU
seconds, supervision 5.62, and the final pricing and physical
replay 3.39. The rejected unpadded replay and first padded
check used another 7.04 CPU seconds. Auxiliary checks and
simulations were only partially timed. All timed Mac work
used low priority on battery.

## Confirmation preparation

The 16-step GMP oracle completed at the frozen seed, including
the two scale-six steps. The first-step host replays for negative,
cyclic and trace matched its full digest. The confirmation build
passed the local CUDA syntax check. Both earlier receipts still
verify in their own modes. The validator rejected eight damaged
logs and the eight-step log in confirmation mode.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quarticdevice.py --host --confirm --reference
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --confirm
~~~

The first confirmation preflight (10214d0a621047ce939c641beea6edeb)
stopped at the account check before allocating a runtime.
A different Colab assignment was active. The new reference used
14.22 local CPU seconds and 1,041,121,280 bytes peak RSS. Its
host replay used 4.09 CPU seconds. Rechecking both earlier host
paths on the final sources used 7.11 CPU seconds together.

## Sixteen-step confirmation

The [confirmation report](<../experiments/short-transform-332268407/race/cuda-quartic-96/e5c21a695d7f449fa830acf2c8810b99/report.json>)
has SHA-256 6bfa9d2ba2a6f21ddc7ec5c31c98a8e03e65fd624db1794d40eae08577e1a04c.
Both the controller and an independent decimal replay checked
the archived sources, full checkpoint hashes, order and timings.
All 15 endpoints at steps 1, 2 and 16 matched GMP, including
the two scale-six steps in the chain. All 50 timed outputs
and five diagnostic outputs matched the final reference array
and zero trit. These 800 timed squares cover 16 distinct steps.

| Path | Mean ms/square | Average sampled SM MHz | Saving vs cyclic |
| --- | ---: | ---: | ---: |
| Negative | 23.700455 | 1134.75 | −3.8873% |
| Cyclic | 22.813614 | 1128.75 | 0 |
| Outer fusion | 22.388356 | 1131.00 | 1.8641% |
| Trace and layout | 14.051441 | 1104.75 | 38.4077% |
| Combined | **13.627308** | 1116.00 | **40.2668%** |

The combined method won all ten pairs. Its median saving was
40.2538%, the halves 40.3205% and 40.2131%, the lead orders
40.2843% and 40.2492%, and dropping the first round 40.2470%.
All six preregistered statistics agree with the pilot direction.
The cyclic packing again beat negative 10/10 by 3.7419% pooled.
The trace and layout variant alone beat cyclic 10/10, and outer
fusion saved a further 3.0184% against trace and layout. The
endpoint diagnostics fell from 11.687548 to 2.842562 ms.

Using the same schedules as the eight-step report yields
528,375.44 → 319,694.03 years at .8 ns and 528,382.14 →
319,700.72 at 1 ns, saving 39.49% at the same conditional
50% target. The GPU would run 319,624.98 years. The estimated
primary falls from 87.71 to 52.39 days. These figures include
2.160520 s per setup and a projected 108.75-day wider proof.
On the previous schedule alone, the joint method projects to
428,999.44 and 513,522.59 years. The revised schedule was frozen
before this run. Removing round one and pricing each half gives
a saving in the range 39.44% to 39.55%.

A poll timed out on assignment a7bbd6fe7ccc48a19d48c3bf14f849d2.
The controller released it after 66.472 s, estimated .024373 CU.
Its receipt and a new meter reading showed zero assignments.
The revised controller repeats timed-out observations of the
same worker within the existing deadline. Six simulated timeout
sequences verified one launch each. The fresh run compiled with
CUDA 13.0.88 in 19.573 s and ran in 27.460 s, including 6.524 s
of checks. Through release it took 60.470 s with ten meter checks,
estimated .022172 CU. The balance read zero throughout and fresh
metering showed zero assignments and zero CU/h. The supervisors
used 2.29 and 4.22 local CPU seconds. Rechecking host arithmetic
after the carry edits used 4.20 CPU seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --confirm --verify e5c21a695d7f449fa830acf2c8810b99
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdevicecost.py --confirm e5c21a695d7f449fa830acf2c8810b99
~~~
