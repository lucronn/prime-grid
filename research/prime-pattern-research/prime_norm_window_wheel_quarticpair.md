# Paired full-size T4 comparison of even and odd multipliers

## Protocol frozen before device timing · December 20, 2026

The [nine-release projection](prime_norm_window_wheel_quarticmargin.md)
can absorb only 124.6398 additional microseconds per square at the
13.236806 ms pilot rate. Variation between previous T4 assignments
exceeded that margin. Use **one assigned device** with both sets
of tables resident and measure the two inputs in the same rounds.

Use \(X=2^{83056058}\) and \(N=X^4+X^3+vX^2+1\) at \(v=-235,-238\).
Each input has 100,009,460 digits. This keeps the exponent, its
radix schedule, the cubic sign, correction weight, length and
initial digits fixed. The two field pairs and the quadratic
coefficient differ. The comparison gives a local cost sensitivity.
Generalizing to other multipliers requires further measurements.

Draw 6,291,456 thresholds from mt19937_64 seeded with 20344276551,
then the balanced digits. Set the last threshold to zero, the
last digit to \(-2^{51}\), and inject \((-1,1,-1,1)2^{46}\) at
the four block starts. Set the four thresholds to zero and the
three preceding thresholds to 63. Require a negative recoded
top and alternating recoded digits of magnitude \(127\,2^{46}\)
starting positive, so both traces exceed signed 64 bits. Use
scales 6, 1, 3, 1, 1, 6, 1, 1. Verify the first step through
the separate host row transform, warp replay and exact integer
check. Require independent GMP hashes of all digits and trit at
steps 1, 2 and 8 for each implementation.

Arm order is odd trace, even trace, odd full Horner, even full
Horner, all using adjacent tiling and outer fusion. Warm up each,
then run 32 rounds of four eight-step chains. Start from 0,1,3,2
and add the round index modulo four. Reverse positions in every
second block of four rounds. Each four-round block balances visit
position and ordered first neighbors. Reset before the events,
time the whole dependent chain, record memory and SM clocks and
compare every final digit and trit against the checked reference
outside the timing events. Repetitions use identical inputs.

Primary test is the nine-release schedule at 1.6 ns per screening
phase against the published revised eleven odd-only releases at
.8 ns, using the odd trace rate for the baseline and the slower
of these two trace rates for all nine-release slots. Also price a
TF17 share proxy and common scan rates. Include setup, per-slot
compilation, proof replay from the previous wider-path estimate,
reserve and handoff. Retain the conditional odds and candidate
supply assumptions of the frozen schedules. Report the pooled
even surcharge, median paired surcharge, halves and both lead
groups against the 124.6398 µs pilot margin and the repriced
calendar. Require the pooled, median, halves and both lead orders
to clear the margin for a robust local pass. Test the direction
of trace versus full Horner for each row using the same splits.
Report any reversal. No retuning or removal of slow visits.

Use one supervised T4 attempt with the existing 150 s work window,
watchdog, rate checks and release reserve. All timings concern
short chains. Discovery odds and completion times are projections.

## Observed performance

The [T4 receipt](<../experiments/short-transform-332268407/race/cuda-quartic-96/17465505fc034c6080821c1b61f4c7c7/report.json>)
has SHA-256 4afa67b3958ce88d6ced7e122f2a3f26312ff3db8b76c4cc3cfb5e58d52f34a2.
Both candidates passed direct substitution at all 23,000 primes
through \(2^{18}\). Each has seven signed binary corrections.
The forced traces were 10,563,333,663,485,853,696 for odd and
10,697,386,121,144,303,616 for even. Four paths per candidate
agreed with the first exact square and the CPU warp reconstruction.
Two serial [GMP oracle](prime_norm_window_wheel_quarticdeviceref.cpp)
runs agreed on all six distinct hashes. All 12 device files of
50,331,652 bytes matched. The 128 timed chains all reproduced the
full last state. Resets give 16 distinct dependent steps across
the two inputs and 1,024 timed squares in 13.605370 GPU seconds.

| Fused path | Mean ms per square | Median ms | Mean SM MHz | Projected days per primary |
| --- | ---: | ---: | ---: | ---: |
| Odd trace | 13.314875 | 13.314552 | 1209.84 | 51.198 |
| Even trace | 13.329370 | 13.330512 | 1191.09 | 51.254 |
| Odd full Horner | 13.247190 | 13.244562 | 1172.58 | 50.938 |
| Even full Horner | 13.254543 | 13.262078 | 1196.02 | 50.966 |

Each primary projection multiplies the observed mean by 332,224,231.
The clock was 5,000 MHz for memory. SM samples ranged from 1,050
to 1,530 MHz. All four paths slowed by 43–71 µs from the first
eight rounds to the last eight. Each of the four orders occurred
eight times. The [driver](prime_norm_window_wheel_quarticpairmain.cu)
balances positions and ordered adjacent pairs.

| First minus second, µs | Mean | Paired median | First half | Last half | Second leads | First leads |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Even trace − odd trace | 14.50 | 10.80 | 12.89 | 16.11 | 18.16 | 10.83 |
| Even full − odd full | 7.35 | 3.72 | −4.71 | 19.41 | 8.12 | 6.58 |
| Odd trace − odd full | 67.68 | 60.35 | 69.02 | 66.35 | 71.51 | 63.86 |
| Even trace − even full | 74.83 | 70.30 | 86.61 | 63.04 | 81.31 | 68.35 |

All six trace surcharges cleared the 124.64 µs margin. Over eight
nonoverlapping four-round blocks the surcharge was 3.57–24.89 µs.
One rolling four-round window reversed direction. The full path
showed a sign reversal even between halves, so there is no reliable
general parity premium.

Full Horner won **32/32** on each input, saving .50834% and .56137%
against trace, .53487% pooled. The four trace interpolation kernels
reported eight bytes each of spill loads and stores at 80 registers.
Full interpolation used 76 registers and zero local bytes. This is
a possible explanation for the gap. Both paths share the adjacent
layout and outer fusion. The small result is specific to these two
inputs, device and compiler. Keep full Horner as the simpler reference
for follow-up work. The separate trace optimization has earned no
credit. Across the four starting-arm groups, the two full-Horner
wins persisted.

An independent audit parsed the raw log, reproduced means, visit
order and splits, checked all 18 archived source or validation
hashes and all endpoint hashes against the original GMP runs,
and checked the eight fields, 32 roots and twists and 128 inverse
identities from the generated headers. The archive keeps digests
of the device files. Recreate exact reference bytes with the oracle.
CUDA 13.0.88 warned about a host constexpr reciprocal in a device
function. The recorded source and command compiled and executed
successfully. Offline replays of all four prior receipts still passed.

## Projected cost at comparable conditional odds

The [calendar replay](prime_norm_window_wheel_quarticpaircost.py)
keeps the [nine releases](prime_norm_window_wheel_quarticmargin.md)
fixed at 1.6 ns per phase and the revised eleven odd-only releases
at .8 ns. At 2,204,178 slots and 733,270,740,295,798 primary
squares, the new plan also needs 284,104 concurrent M4 years.
The old plan has 2,221,353 slots, 740,175,335,542,939 squares
and 250,277 concurrent M4 years. Charge the full 23.2734-second
paired compilation per attempted candidate, setup of 1.972805 or
1.613908 seconds, transfers, raw screening, handoff, 75 reserve
days and the previously priced 108.119-day independent wider proof.
The observed 4,529,005 even rows among 9,117,194 TF17 survivors
give a 49.6754% proxy for the unknown deep mix. The conservative
column charges the slower of the two measured prices and the
larger setup throughout. Other fields could be slower still.

| Primary | Odd-only years | Both, proxy years | Both, slower price years | Proxy saving | Conservative saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| Trace | 312,367.62 | 309,621.70 | 309,791.21 | .87907% | .82480% |
| Full Horner | 310,780.09 | 307,966.54 | 308,052.53 | .90532% | .87765% |

The primary conservative trace saving held for both halves
(.83666%, .81297%), both lead groups (.79752%, .85207%) and the
mean of the two middle pairs by surcharge (.85234%). Every individual
trace round also passed. The repriced all-slot break-even surcharge
is 125.38 µs. In the proxy mix, the trace even rate could instead
reach 13.56727 ms at fixed odd rate. Varying just the scan price
gives 1.65546 ns as the proxy break-even point. At matched .8 ns,
trace saves .88335% in the proxy mix. At matched 1.6 ns the earlier
plan becomes CPU limited. Its 32.15% apparent saving there is
sensitive to the CPU assumption.

The two changes together give 307,966.54 against 312,367.62
projected years, **1.40894%** or 1.01429×. The corresponding
primary work is 307,895.88 T4-years. The slower two-input price
gives 1.38141% combined. Each projection assumes the measured
short-chain rates extend across all exponents and multipliers.
The nominal probability scores are .50008147 and .500081889.
At 99% of the assumed prime rate both fall to .4966. Deep supply,
long-run hardware behavior, conditional odds and successful
proof are unverified. No candidate received a complete power
or a primality label. The 110,663-year figure elsewhere assumes
enough Mersenne candidates at the leading candidate's odds.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quarticpair.py --host --reference
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --pair --verify 17465505fc034c6080821c1b61f4c7c7
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticpaircost.py 13.3148748278125 13.329370170859375 23.273400661999972 --odd-setup 1.972805 --even-setup 1.613908
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticpaircost.py 13.2471900582421875 13.25454267859375 23.273400661999972 --odd-setup 1.972805 --even-setup 1.613908
~~~

The assignment took 61.31 s through release. Build and trial took
23.27 and 26.45 s. Fourteen meter checks identified one T4 at
1.32 CU/h. Estimated consumption was .022481 CU with zero observed
balance change. Release and a fresh account check gave zero
assignments and zero CU/h. Major local runs used 29.83 CPU seconds
for the two GMP generations, 12.33 for host replay and 5.92 for
supervision. Peak observed RSS was 781,205,504 bytes. Other local
checks were partially timed. The Mac ran low priority on battery.

A test on a fresh input with different signs and a longer chain
can check how widely the full-Horner result transfers. For any
further lower GPU price, re-evaluate screening first. The M4 work
already consumes about 92% of the projected elapsed time in
parallel. At fixed 1.6 ns, removing all primary time would still
leave the scan and fixed charges.
