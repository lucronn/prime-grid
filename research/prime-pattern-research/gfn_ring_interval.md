# Continuous cooperative intervals on the T4

## Protocol before allocation · December 21, 2026

The [short interleaved benchmark](gfn_ring_campaign.md)
measured a pooled 3.715831% saving but failed when split
ran first on shift one. Test whether the saving persists
on full [protected intervals](gfn_ring_materialization.md)
with the two cooperative kernels alone. At the current
[32-way prices](gfn_wave_quantile.md) a uniform 1% faster
arithmetic rate at fixed fees would save about 1,080 nominal
T4-years. The modeled probabilities of discovery and proof
are .5000882500666299 and .5000884633236025 at nominal
and .99 density. The unchanged plans include retries, proof,
independent verification, recovery, screening and audit.

Start on shift one. The [driver](gfn_ring_interval_t4.py)
uses the existing free, zero-balance T4 supervisor with a
780-second work cutoff. At 6.52 ms per step the two arms'
74,904 total steps would take 488.4 seconds, before reference,
build and setup. The two previous runs took 428 and 528 seconds
for arithmetic. Use a separate allocation for shift four only
after all first-run gates pass and release is confirmed. A setup
failure before timing may be recovered after release. Retain
every measurement. No search jobs or new prime labels.

### Correctness

Use the previous 14 native resource checks, GMP witness-3
prefix, 18 damage tests, fresh phase draws and three signed
paths checked against a six-field reference at each block.
Use four blocks of 396 mixed steps, or 384, 384, 384 and 385
plain. Save signed inputs before block zero and final images
after block three. Restore and compare against both cooperative
images before and after each timed interval. The paired engine
can use a different representative. Each engine runs on the
same octet input, work and scratch addresses with identical
draws and multipliers. Include the initial transform and final
ordinary carry. Check the uninterrupted endpoint bit for bit
after 1,584 mixed or 1,537 plain steps. These benchmark forks
start from the same checked prefix. They sample full-width work
and do not establish the primality of either input.

### Timing gates

Use four warmup pairs per phase, then eight scored pairs.
On shift one mixed the first arm is original (0) or split (1)
in order 0110 then 01101001. Complement for plain and again
for the other shape. Alternate which phase starts each round.
The two scored order subsets have identical size, index sums
and squared index sums. Each adjacent pair exchanges positions.
Record the SM clock and temperature before each visit and keep
all samples. Require valid readings, clean resources and at
most 2% absolute half-to-half rate drift per phase and arm.
Require positive savings for each phase in each half, each
direct order, and each matched slot. Compare times summed
within each group. Require at least 1% total time saved over
24,968 scored steps per arm on each allocation. Report the
four adjacent block comparisons per phase as diagnostics.

### Rate transfer and price gates

For each phase collect pairs of half means and pairs of
separate arm maxima in each half. The original rate is
the maximum of the frozen cooperative rate and all measured
original samples. Charge split the larger of its maximum
absolute sample and that original rate times the largest
split/original sample ratio. Also report a stress price
raising this ratio to at least the maximum of slower split
divided by faster original within each adjacent pair.
Use the largest frozen or observed draw with refresh and
export fees. The [price calculation](gfn_ring_interval_cost.py)
retains the matching [width budgets](gfn_wave_quantile.md)
for both rate orderings. Require primary split prices below
both contemporary original and frozen 112,729.032848 /
113,852.375993 T4-years at both densities separately on each
shape and with inputs pooled before taking maxima. Require
independent receipt and pricing verification before credit.
Assumptions on candidate supply, density, incidents and
rate transfer to sustained production still apply.

### Offline checks

The [replay](gfn_ring_interval_replay.py) pins 59 generated
sources per shape. SHA-256 of the sorted source hash maps follows.

* One 17ce157abbde44b3a7ba210e4a24558b007a96910b243ae08d37ed37180bd09f
* Four 39f836e89487f56fa784e3534e212016a36deefed44c01ceb079aca98de0625b

Both passed independent host and sm_75 Clang checks, compilation
of all three validators, a 3,197-bit exponent check and compiled
multiplier comparison. Mixed triples were 784 and 796 respectively.
The final check used 3.73 CPU / 4.43 elapsed seconds on M4 and
117,751,808 bytes peak RSS. Both synthetic 187-line transcripts
passed. Per shape the main replay rejected 13 corruptions and
four timing failures and reproduced both prior pass/fail results,
using 1.92 CPU / 1.94 elapsed seconds total, peak 81,035,264 bytes.
A separate parser tested the 1% equality, 13 corruptions and
five timing failures per point and reproduced frozen prices.

### Drift diagnostic defined during execution before receiving timings

A compiled host run with distinct paired representatives also
matched every restore, multiplier and endpoint for all 96 arm
visits across both shapes. With 32 scored interval timings per
shape, let A be the phase that begins the scored run, B the
other. Give split log rates sign +1 and original log rates
sign −1. At slot t, use the coefficient of \(x^t\). The order
in the driver yields

\[
P_A=(1-x)(1-x^6)(1-x^8)(1-x^{16}),\qquad
P_B=-x^2(1-x)(1-x^2)(1-x^8)(1-x^{16}).
\]

For instance the first two rounds place A pairs at 0 and 6,
B pairs at 2 and 4, reversing the order within each phase.
The second two rounds negate the first two, and the last
four negate the first four. Each phase eliminates additive
cubic drift in log time indexed by chronological position.
Since \(1-x^6-3x^2(1-x^2)=(1-x^2)^3\), the joint
diagnostic has weights

\[
(P_A+3P_B)/32=(1-x)(1-x^2)^3(1-x^8)(1-x^{16})/32.
\]

Its target is one quarter of the first phase log ratio plus
three quarters of the other. It cancels any common quintic
log drift in slot index. Dividing by \((1-x)^6\) gives
nonnegative coefficients of sum 32 after normalization,
so a bound e on absolute sixth differences allows bias
at most 32e. Equality holds on \(e\binom{t}{6}\).
Both orders passed all degree-zero through degree-six tests.
An independent check gave sixth moment 737,280 before
division by 32. Only the selected order and its complement
of 16 possible schedules with adjacent reversals reach
degree five with these weights. This sensitivity uses
slot index, which can differ from wall time. Arm-dependent
heat, feedback and distinct drift between phases can
invalidate the common drift model. The diagnostic has
no weight in the pass or pricing decision.

## First uninterrupted comparison, shift one

The reference path, every restore and output image, all
18 damage checks and the native resource gates passed.
Split used 64 registers, 65,536 dynamic shared bytes
and one resident 1,024-thread block on each SM for both
multipliers. Scored samples spanned 660–720 MHz and
76–78 °C. The largest absolute half drift was .513135%.

| Phase | Original ms/step | Split ms/step | Saved | Original first | Split first | Slot 1 | Slot 2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4.649126 | 4.541926 | 2.305791% | 2.256263% | 2.355361% | 2.437545% | 2.173927% |
| Plain | 4.622491 | 4.570977 | 1.114414% | 1.079199% | 1.149589% | 1.039415% | 1.189329% |

Split won 16 of 16 paired comparisons, taking 113.760023 s
against 115.751863 s across 24,968 scored steps per arm.
That saves **1.720784%**. The smallest individual gain was
.763505% and the weakest adjacent pair saved .874303%.
The prior V-first losses on the short four-engine sequence
did not recur. This trial changes both interval length
and intervening engines, so either could contribute.
The 1:3 drift diagnostic saved 2.009450% with a sixth
difference sensitivity of .0006343481.

With frozen fee floors 23.203218 and 7.853344 ms, the
primary split rates are 6.357402635 and 6.459828552 ms.
This gives 110,854.743089 / 111,958.568484 T4-years,
saving 1,874.289759 / 1,893.807509 against both original
prices. The stress gives 111,187.718984 / 112,294.615221.
A separate integer-timing replay reproduced both order tests
and all four prices. These are single-workload projections.

Attempt 72c9648fce724d76b2dc8927c99dda8e.
Report SHA-256 eb869bbaa7d6d04967015afd721c535b3c3ed07cc33eadad542a70fbd46faec6.
Build 26.239 s, arithmetic 503.115 s. Received at 541.969 s
after 176 meter checks. The runtime disappeared from the
listing before the usage count cleared. The first controller
timed out waiting for reconciliation after saving the report.
M4 controller 64.50 CPU / 613.12 elapsed seconds, peak
121,651,200 bytes.

The original assignment and source map were verified under
the supervisor lock. Confirmed idle at 684.664 seconds and a
second account read showed zero assignments, zero CU/hour
and zero metered CU. The .251043 CU elapsed equivalent includes
release lag. Both closed replays passed. The main replay used
1.86 M4 CPU / 1.89 elapsed seconds and the separate integer
parser .08 CPU / .10 elapsed.

## Replication on shift four

The first two requests returned HTTP service unavailable at
allocation before any remote setup or timing. The reserved
attempts 32c4ce9b294547169612f6c54e4ad92b and
f787df2999fd485098d8b2dabbcabbdd both closed with zero
assignments, rate and metered units. The controllers used
1.38 and 1.40 CPU seconds, 66.30 and 66.35 elapsed seconds
including the delayed-assignment check.

A third request after a longer interval also returned HTTP
503 without a retry delay. Attempt c312b9bb755e4ad0af7596aa98181a5c
used 1.58 CPU / 66.75 elapsed seconds on the M4. An offline
check matched all three archived source maps to the pinned
shift-four configuration and found no endpoint or result in
any of them. All three ledgers showed closed, idle and zero
metered CU. A fresh free-account read showed zero active
assignments and zero CU/hour.

A fourth allocation, 6a29e591fa364ff699b416f9c049870b,
returned HTTP 503 before assignment. The controller used
1.55 M4 CPU / 67.12 wall seconds, peak 121,995,264 bytes.
All four source maps matched the pinned shift-four build.
All four budgets closed with zero metered CU, no endpoint
and no report. A live account check on December 21 at
approximately 16:00 UTC found zero assignments and zero CU/hour.

After more than six minutes of backoff, a fifth allocation,
56618bc9ab68433d82a3e81d79d07829, again returned HTTP 503
before assignment. Controller cost was 1.46 M4 CPU / 66.17
elapsed seconds with peak RSS 123,994,112 bytes. An independent
read verified all five archived source maps against the
shift-four manifest, closed ledgers, zero charged units, no
assigned endpoints or reports and a live idle account.

The sixth setup began 783.04 seconds after the preceding release.
Attempt 3280dea2af8b4d75a8329c873176b2e6 again received HTTP
503 before assignment, with no retry interval. The controller
used 2.05 M4 CPU / 67.54 elapsed seconds, peak 123,682,816 bytes.
All six archived source maps matched the pinned build. All
six budgets were closed with zero charges and no assigned
endpoints or reports. The live account showed zero assignments
and zero CU/hour after release.

The measured first result qualifies for replication. **Keep
the 112,729.032848 / 113,852.375993 T4-year estimate** pending
an independent shift-four allocation and the joint price test.
The earlier short shift-four test uses a different timer.

## Sensitivity and reproduction

After measurement, apply the same first-workload rates to
the new [uniform sample](gfn_wave_draw.md) as a sensitivity.
Take its required-score rows at both densities, use width
equal to cap times guaranteed credit, three moved blocks per
job as the lower value and the stated upper blocks, seven
extra selection days and the full original tariff. The
upper endpoints apply at the measured rates. The original
costs reproduce at 112,914.086608 / 114,037.120026 T4-years.
The conditional split costs are 111,036.592532 / 112,140.085450,
or 111,370.082991 / 112,476.630811 under the adverse stress.
All assume supply, incident frequencies, a prime-rate
calibration and hardware transfer at full scale.

At the main 256-group prices, a common slowdown of 1.765329%
or 1.765865% from the provisional split rates would erase
the respective projected savings. Divide years saved by
the split bill's primary and retry arithmetic years. Scaling
both rates by that threshold plus one reproduced the frozen
total within 1e−35 T4-year at both densities. The slowdown
calculation is conditional on keeping all other fees fixed.

Offline commands from the project directory use the local
source tree and the original archived receipt.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_interval_cost.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_interval_replay.py 72c9648fce724d76b2dc8927c99dda8e
~~~

For the pending replication run the pinned shift-four driver
on a free T4 using the command below. After verified release
append the option --replication followed by the new attempt ID
to the replay command. Independently check the raw timings,
source hashes, resources, account releases, distinct allocation
identities and both schedules' prices.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_interval_t4.py --point four --run
~~~
