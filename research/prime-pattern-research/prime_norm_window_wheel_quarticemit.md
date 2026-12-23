# Combining carry with the next digit recoding

## Protocol before device timing · December 20, 2026

The [96-step diagnostic](prime_norm_window_wheel_quarticchain.md) put .42706 ms
in recoding and 1.23591 ms in the carry. Feeding recoded
digits from one carry directly into the next transform
can avoid a write and a read of 48 MiB per handoff.
A full 96-step chain still pays for its initial recoding
and final ordinary carry. A gain of .34722 ms per square
would reach the [one-bit schedule crossover](prime_norm_window_wheel_quarticfrontier.md)
at the present conservative rate. Include every recovery
and every kernel launch in the paired comparison.

Use one T4 with a 150 s work window and watchdog. Both arms
share a single compiled implementation of the same two-row
transforms, fields, six-product arithmetic, thresholds and
scales. Test the fresh 96-step input first. Start each
checkpoint from the same initial digits and stop it at 1,
2 or 96 using ordinary output on the final step. Require
all six hashes to match GMP, including the top trit.
Force the full recovery path for the first transition in
a separate two-square replay and require an exact match.
Warm each arm. Check every timed and diagnostic result
against the complete reference state. Report recovery
counts, clocks, registers and stage diagnostics.

Run 16 pairs with alternating lead pattern ABBA repeated
four times, A denoting that the ordinary carry leads.
Keep every visit. Require lower pooled time, paired median
ratio, both halves and both lead-order groups. Only a
directional gain advances to a second supervised trial
using the other modulus, 16 unit steps and the original
negative top input. Require the same checks there.
Use the slower pooled time per arm when comparing
calendars and retain the earlier fallbacks and proof.

## Why three raw lanes suffice

The [lift](prime_norm_window_wheel_quarticdevicecarry.cuh) forms balanced digits
plus the preceding lane's local carry. Flag any digit
outside its centered interval. Write lanes zero through
two of each warp in this raw form. On the remaining
lanes write the digit minus its threshold choice times
its radix, plus the preceding digit's choice. Save lane
31's choice alongside the low and high boundary pieces.

The next kernel joins the preceding warp's pieces to
the first three raw digits. If a carry reaches lane three,
request an exact replay. Apply the same rule separately
when folding the global tail at digits 0, 2n and 3n.
These are group starts. Without any spill, all group joins
are independent, the final edge gives the exact tail and
the three fold corrections produce zero outgoing carries.
Use the original signed normalization for a large multiplier.
A changed threshold choice on lane two would alter lane
three even when no carry reaches it. Request replay there
too. Otherwise recode the first three lanes using the
previous edge's choice, or zero at the origin. The raw
top is zero and the outgoing recoded top is the last
warp's saved choice.

On a flagged result the last kernel uses one block with
barriers to repeat ordinary lifting, joining, exceptional
propagation, folding and recoding from the retained residues,
input and top. Its raw workspace is separate from both the
previous recoded input and the new output. The fast path
only commits the new top. A [serial host check](prime_norm_window_wheel_quarticemitcheck.cpp)
uses unsplit signed 128-bit corrections and explicit threshold
cuts derived from absolute bit positions.

## Schedule check fixed before new CPU timings

Use the slower pooled time per arm from the two GPU trials.
Keep the maximum setup and build across both new and all three
earlier limb trials, the original general field fallback rate,
40 such fallback tests, and all other proof and reserve charges.
Keep the [54 and 55 opening](prime_norm_window_wheel_quarticopening.md)
and reoptimize the shared intervals separately at each price.
Also compare the original 64-class itinerary and full separate
passes at the [one-bit reduction](prime_norm_window_wheel_quarticfrontier.md).
Check all three conditional scores. As a sensitivity, subtract
the smaller absolute paired gain from the earlier, slower rate.

Freeze CPU seeds 20261220761 and 20261220762 for the 54 and 55
schedule. Check separate scans, a triple joining passes 1 to 3,
all disjoint pairs starting at odd passes and all disjoint pairs
starting at even passes. Check every scalar, whole and split list
and both positive controls. Require coverage of every padded
call and its possible suffixes at the first pass's depth.
Count every timing above 10 µs plus 1.6 ns per exponent.
A single overrun rejects complete sample coverage. Reprice
with the peak measured time over each call and its suffixes
plus the entire setup. Require the direction of the paired
saving to persist. Report failures alongside the projections.
Charge hypothetical extra recoveries separately from the 40
field exceptions. Use the larger complete GPU check duration
per replay as a stress scenario and solve for break-even.

## T4 observations

The [paired driver](prime_norm_window_wheel_quarticemit.cu) alternated
the order within each assignment. Every one of the 32 pairs
favored the fused carry. Each arm ran 1,536 timed squares on
the mixed input and 256 on the unit-scale input. The first
recoding and the final ordinary carry are in the times.

| Input | Steps | Ordinary ms/square | Fused ms/square | Time saved | Paired median | First / second half | Ordinary / fused leading |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100,000,022 digits, mixed | 96 | 12.470054 | 12.094921 | 3.0083% | 3.0159% | 3.0114 / 3.0052% | 2.9536 / 3.0629% |
| 100,004,924 digits, unit | 16 | 12.469162 | 12.115273 | 2.8381% | 2.8325% | 2.7920 / 2.8840% | 2.8312 / 2.8451% |

Mean sampled ordinary and fused SM clocks were 1293.75
and 1294.69 MHz on the long chain, 1261.88 and 1264.69
on the short one. The memory clock was 5000 MHz. Weighting
each visit by the mean of its two clock samples gives
2.9416% and 2.6204% saved. In the eight pairs per trial
with lower sampled clock for the fused arm the savings
were 2.9929% and 2.8367%. The clocks between samples
are unknown. The separate diagnostic put recoding at
.42755 and .00686 ms and carry at 1.23671 and 1.27318 ms
on the long chain. The corresponding short-chain times
were .42878 and .02931 ms, 1.24475 and 1.27801 ms.
Ordinary lift, fused lift, head and finish used 44, 46,
39, 41 registers on the long chain and 48, 52, 41, 44
on the short one. Both builds were free of warnings and
register spills.

All 12 checkpoint hashes matched the GMP reference. All
64 timed outputs and four diagnostics matched their full
reference arrays and top trits. Forcing a replay on the
first transition of a separate two-step run worked on
each modulus. Zero natural replays occurred in 1,760 timed
transitions, comprising only **110 distinct transitions**
repeated 16 times. The [validator](prime_norm_window_wheel_quarticemit.py)
also rejected 28 malformed synthetic reports. A separate
archive replay checked the source hashes, report hashes,
GMP comparisons, visit order and savings.

The host verifier checked 13,184 cases per modulus under
undefined-behavior sanitization. On each input it accepted
10,176, detected 896 join spills, 192 fold spills and
1,920 changes of threshold choice. All 651,264 accepted
digits agreed with serial arithmetic. These cases deliberately
stress boundaries. For instance, take the second digit at
half its radix minus one and the third at 1/128 of its
radix minus one, with threshold zero on the third. Incoming
pieces (0,1) flip that third choice without a carry out.
This explains the extra guard.

## Conditional discovery cost

The [offline calculation](prime_norm_window_wheel_quarticemitcost.py)
replayed the receipts and both forward and backward service
clocks. Retain 36.85648243 s build, 1.484300 s setup,
61.08 s transfer and corrections per slot, preparation,
reserve, independent wider proof and 40 potential full
field exceptions priced at 13.084611363 ms/square.
All rows use one T4 with one concurrent M4 thread and
1.6 ns per screening phase. The shared column optimizes
the 128 dispatch masks at fixed 54 and 55 opening depths
and fixed bin ends. The adjusted row subtracts only the
smaller absolute measured saving from the earlier rate.

| Rate source | ms/square | Original 64-class years | One bit shallower, separate years | Shared 54 and 55 years | Shared CPU years | Mask |
|---|---:|---:|---:|---:|---:|---:|
| Earlier three trials | 12.629119 | 290,324.77 | 295,182.02 | 290,198.09 | 257,506.08 | 30 |
| Matched ordinary | 12.470054 | 288,223.23 | 291,464.78 | 287,319.40 | 256,666.76 | 31 |
| Fused | 12.115273 | 286,667.70 | 283,173.79 | **282,128.66** | 253,031.68 | 127 |
| Adjusted | 12.275230 | 287,051.64 | 286,911.87 | 284,416.32 | 254,935.34 | 127 |

Against the matched ordinary arm, the shared schedule saves
**5,190.74 projected years, 1.8066% or 1.01840×**.
The comparison with the earlier projection saves 8,069.43
years, 2.7807% or 1.02860×. The newer ordinary control
itself ran faster. Shared screening uses 2,179,281 primary
slots and 724,470,035,609,747 squares, 278,131.17 primary
T4 years, 7.79 other years and 3,989.70 years of delay.
An independent forward reconstruction reproduced both
matched totals. A separate relaxed cut calculation excluded
a lower delay across all 128 masks at both measured rates.

The unchanged 26-bin boundaries, stream resets and order
let us reuse the [census](prime_norm_window_wheel_quarticopening.md)
of 9,306,635 eligible TF17 and 8,790,679 TF18 entries.
The shared schedule preserves the exponential and two
rational conditional scores .500087571661, .500077664091
and .500078353981. The exponential score drops to .496604126
at 99% of the assumed prime rate. The separate shallower
plan uses 2,218,459 slots and 737,493,573,991,665 squares,
283,131.03 primary years, 7.91 other years, 34.84 years
of delay and 133,127.90 concurrent M4 years. Its scores
are .500091055941, .500081227475 and .500081902360.
The separate plan's cost and scores also passed a second
implementation. Sustained throughput, survival to depth
and the conditional prime rate remain unverified.

### Fresh screening checks

All 776 comparisons of scalar, vector and split strike
lists passed, including controls with 475 and 496 hits.
Of 16 tested windows, 15 cover all required calls and
suffixes across the four rates. Passes 1+2 are extra.
All 1,104 matching-depth timings fit their budgets, with
a peak fraction .937999. Observed peaks in ns follow.

| Windows | Peak ns in increasing order of first pass |
|---|---|
| Eight singles | 6000, 7000, 8000, 18000, 25000, 48000, 18000, 11000 |
| Seven pairs | 21000, 12000, 33000, 25000, 77000, 40000, 27000 |
| Triple 1 through 3 | 27000 |

Peak times including suffixes plus the full setup gave
286,869.33 matched ordinary and 279,499.45 fused years.
This samples short calls. Sustained generation, dispatch,
selection and bitmap publication still rely on allowances.
The original five partitions reproduced 970 strike-list
checks and 1,488 used visits out of 1,680 total. The new
CPU measurement including the archive and calendar replay
took .93 CPU and 1.01 wall seconds with peak 66,338,816 bytes.

### Recovery sensitivity

The largest complete check sequence took 3.098282 seconds
including both reference arms, the forced recovery and output
copies. Assign that entire duration to each extra recovery
and charge it serially so that CPU waits hide none of it.
This is a stress scenario. The isolated replay cost and
its production frequency remain unknown.

| Schedule | Extra ms/square to match control | Squares per recovery at parity | Years at one per 100,000 | Years at one per 10,000 |
|---|---:|---:|---:|---:|
| Shared | .226106 | 13,703 | 282,839.93 | 289,241.41 |
| One bit shallower | .177392 | 17,466 | 283,897.85 | 290,414.40 |

For the earlier 290,198.09-year reference those margins
are .351501 and .300572 ms. A longer run with varied
states and isolated recovery timings would test the margin.
The next arithmetic comparison is the [three-product
rotation](prime_norm_window_wheel_quarticrotation.md) inside complete
fused squares. Its M4 row timings receive zero T4 credit
in this estimate. Both trials stopped at short checkpoints.
A qualifying prime still requires a complete test and proof.

## Receipts and reproduction

The long assignment took 68.993 seconds through release,
21 meter checks, 11.912 s build and 48.002 s trial.
The short one took 37.402 seconds through release, 10
checks, 11.109 s build and 10.714 s trial. Estimated usage
was .025297 and .013714 CU, zero metered change. Both
were released and an independent status read found zero
assignments and zero rate. Report SHA-256 values follow
in the same order.

~~~text
21b88aa618d43f4653b3ce3a5a05da19db2c8c7736dde82f94d58353b7e5da2b
4d7a52661094e21419e4d44779373d90ae66473247871f83619d8295fe46fbee
~~~

The following checks use local archives and the project's
GMP, FLINT and NumPy dependencies. Omit `--measure` for
price replay alone.

~~~sh
python -B prime_norm_window_wheel_quartict4.py --emit-chain --verify 2382a1eeca634eb2853078d2b0195040
python -B prime_norm_window_wheel_quartict4.py --emit --verify a97390f91621455abf4bdfe3121d076c
python -B prime_norm_window_wheel_quarticemitcost.py --measure
~~~

For the serial check compile [the verifier](prime_norm_window_wheel_quarticemitcheck.cpp)
using C++17, `-fsanitize=undefined -DQUARTIC_INNER`, then
repeat with `-DQUARTIC_CONFIRM` added. The two host checks
including compilation took .94 CPU and 1.30 wall seconds
with peak 112,607,232 bytes. The full first-square host
replays via `prime_norm_window_wheel_quarticemit.py` with and without
`--chain` each took about 2.54 CPU seconds and reached
508,133,376 bytes.
