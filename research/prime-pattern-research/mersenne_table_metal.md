# Paired hybrid and two-field measurements on the M4

## Decision rule for the second measurement

The pilot used the step-30 residue at exponent 389,151,821.
Across forward and reverse visits, eight squares took 210.88030,
207.45348 and 228.62995 ms on the 8M hybrid, 10M table and 11M
control. Two-square chains and products favored 8M. The primary
comparison for the follow-up is 10M with the packed carry table
against the stock 8M hybrid. Both plans must pass all arithmetic
checks, including every bit of the final GMP results.

Start the follow-up at the unequal product of the step-27 and
step-30 residues. Time an entrance
square, 12 consecutive width-to-width squares with one queue
drain, and an exit square. Check the full result against 14 GMP
squares, then pause for 320 ms between samples. The 8M plan
leads pairs 0, 3, 5 and 6. Measure the ratio of total middle
times over all eight pairs. Also report both halves and each
lead order. Retain every sample, including any first-visit cost.

Require the same direction in both halves and both lead orders
before treating a mean gain as stable on this test. Use the
power-10 geometry, measured product prices from the pilot and
the independent audit and proof prices on the same exponent
to estimate the effect on a clean negative. Include 11M as a
reference from the pilot. A timing on a T4 or an independent
long-run estimate requires further evidence.

### Memory adjustment before the first paired reading

The attempt with two resident plans stopped at elevated memory
pressure after 20.24 seconds and returned no samples. For the
retry, construct one plan per sample, releasing both it and its
trigonometric cache before constructing the next. Apply the same
warmup on every visit, including the upload readback and width
controls on each 10M visit. Construction and warmup fall outside
the timing window. The pairing, inputs, pauses, correctness
checks and decision rule above apply to all sixteen visits.

The independent GMP process can reuse the two archived inputs,
which must match their published digests. It saves the 14-square
endpoint before the Metal process starts. The driver checks the
endpoint digest before reuse and after each complete run. The
host checks still require AC power and normal memory pressure.

## Pilot measurements

The [Metal driver](mersenne_table_metal.py) compares the stock
8M FP32+M31+M61 hybrid, the 10M M31+M61 plan with a fixed
10 MiB table and the stock 11M two-field control. The hybrid
is rated through exponent 416,410,496. The table plan
reads its uploaded bytes back. Two encodings of the same
residue at the signed wrap give identical transformed data,
changing the residue by one gives different data, and two
squares on opposite sides of a rounding boundary agree
with fresh entrances. These checks exercise the table path.
The fixed table is a reproducible test fixture. The
[probability bound](mersenne_table_carry.md) requires independent
random entries for a predetermined ideal trajectory.

Each plan ran twice per visit, in order 8, 10, 11, 11, 10, 8.
The [timing calculation](mersenne_table_metal_price.py) contains
all twelve triples from the original output. Every chain and
unequal product matched GMP. The untouched operand also matched.
Times in milliseconds include queue completion.

| Plan | Two squares | Eight squares | Product | (Eight − two) / 6 |
|---|---:|---:|---:|---:|
| 8M | 50.92438 | 210.88030 | 45.24643 | 26.65932 |
| 10M | 54.54513 | 207.45348 | 51.34093 | 25.48473 |
| 11M | 58.92696 | 228.62995 | 53.74664 | 28.28383 |

The 10M plan took 1.625% less time over eight squares than
8M. Subtracting the two-square cost would predict a 4.406%
advantage for interior squares. This prediction is sensitive
to measurement noise in both chain lengths. The pilot used
46.13 seconds elapsed, 21.10 CPU seconds and 1,638,170,624
bytes peak RSS, plus a 21.00 second build.

## Paired result on the Apple M4

All 16 visits matched the step-30 seed, the unequal product
and every bit of its 14-square endpoint. Each 10M visit
passed the upload and width controls. The [complete worker
output](mersenne_table_metal_steady.txt) has SHA-256
`2ab68f847335e026874af68190a86c4a3ac31abd6403b15495685a64dd402cd2`.
The driver now pins the observed GMP endpoint digest alongside
the earlier seed digests. The reader rejected 257 synthetic
changes including omitted checks, misplaced table controls,
duplicate rows and invalid durations.

| Comparison | 8M ms per interior square | 10M ms per interior square | Time saved |
|---|---:|---:|---:|
| All pairs | 26.209570 | 25.308815 | 3.43674% |
| First four | 26.040893 | 25.299062 | 2.84872% |
| Last four | 26.378247 | 25.318568 | 4.01725% |
| 8M first | 25.858648 | 25.210134 | 2.50792% |
| 10M first | 26.560492 | 25.407496 | 4.34102% |

The 10M plan won the interior comparison in all eight pairs
and passed the direction rule. Removing any single pair leaves
2.955–3.856% savings. With entry and exit included, the full
14-square chains took 2,939.289251 and 2,860.759207 ms in
total, a 2.672% saving with seven wins. All visits used the
same held-out input and one device. The repeated timings
measure variability over that workload. They give little
information about the probability of an arithmetic failure
over hundreds of millions of distinct inputs.

The retry took 55.53 seconds elapsed and 30.10 CPU seconds,
including GMP generation, with peak RSS 1,158,709,248 bytes.
The cached rebuild took 5.46 seconds elapsed and 5.03 CPU
seconds. The experiment used the local GPU and zero cloud
compute units.

## Cost of one negative screen at exponent 389,151,821

For each positive chain of length n, charge the measured
entry and exit plus (n − 2) times the interior mean. This
extrapolates for singleton chains. Products use the pilot
prices. All 1,024 spans have 371 complete blocks of length
1,024 after 121–128 initial steps.

| Check | Total squares | Positive chains | Singleton chains | Products |
|---|---:|---:|---:|---:|
| Ordinary | 390,200,397 | 382,976 | 0 | 380,928 |
| Triple | 393,434,189 | 1,169,408 | 386,048 | 1,165,312 |

Use the common [power-10 proof model](mersenne_proof_power.py)
with the 11M pilot slope, an independent CPU replay priced
at 0.7898870833 s per square and 196.405 s per unit check.
Proof generation and serial replay cost 14,578 and 308,431 s.
Both 10M arms add the [independent checkpoint audit](mersenne_checkpoint_audit.md)
on the 11M control. Its 1,168,886 squares, 135,206 products,
1,024 reads and setup cost 41,424 s. Charge an extra terminal
unit check to the triple arm.

| Plan | Projected serial days | Saving vs 8M | Speed ratio | Break-even full 11M rerun rate |
|---|---:|---:|---:|---:|
| 8M ordinary | 122.308 | baseline | 1.00000 | — |
| 10M triple + audit | 120.204 | 1.720% | 1.01750 | 1.597% |
| 10M ordinary + audit | 118.759 | 2.902% | 1.02989 | 2.695% |
| 11M ordinary, pilot | 131.722 | — | — | — |

A separate JavaScript calculation from the same raw samples
reproduced the timing and cost ratios. Dropping any one pair
gives 1.248–2.127% savings for triple checks and 2.435–3.307%
for ordinary checks. Both projections lose on pair 6 alone,
where the interior gain was just 0.423%. The next independent
hardware measurement remains open.

The rerun sensitivity adds an entire 11M screen to the
attempted cost. At 1% extra reruns the savings fall to
0.643% and 1.825%. At 5% the plans take 3.665% and 2.483%
longer. Pricing singleton chains at the entire entry plus
exit gives 1.628% savings for triple checks. The ordinary
arm surrenders the triple check's independent fault guarantee
and may need more recoveries. The audit's conditional
missed-prime bound still applies with exact verification,
frozen checkpoints, fresh independent challenges and trusted
recovery on any failure. A hit still requires deterministic
confirmation and independent verification.

Even if the checkpoint audit could share all its work with
the proof at zero additional cost, it would save at most
41,424 / (122.308 × 86,400) = 0.392% of the 8M baseline.
This puts the total savings at 2.112% and 3.294% with all
other costs fixed. Sharing only the point reads and setup
could save at most 0.00974%. This bounds the incentive to
combine the two passes while retaining their guarantees.

These projections assume the short-chain throughput persists
and the proof, audit and recovery prices transfer. The hybrid
also needs long-run floating-point reliability data. The
[T4 comparison](mersenne_table_hybrid.py) has an offline
driver and report checks. The two plans still need a matched
T4 timing. The leading [reciprocal family](prime_norm_window_queueprice.md)
uses different arithmetic, so these timings give it no
discovery-time credit.

Reproduce the cost calculations from disk with
`python3 -B mersenne_table_metal_price.py --steady-log mersenne_table_metal_steady.txt`.
Omitting the log gives the pilot sensitivity. A fresh local
device measurement uses `python3 -B mersenne_table_metal.py --steady`
with the pinned PRPLL build and GMP installed.
