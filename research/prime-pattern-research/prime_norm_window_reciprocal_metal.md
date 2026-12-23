# Timing the direct reciprocal reduction on Apple M4

## Protocol · December 20, 2026

Measure the exact algorithm from the [local carry proof](prime_norm_window_reciprocal_local.md)
on its full production row of 4,613,789 paired positions. Compare
a staged control materializing 96-bit folded coefficients to
a fused version recomputing three sites per block. Both use
the same four-site rule, include the midpoint and outgoing
correction, write all output digits and select the next shift.
Both have 256 lanes, emitting 253 pairs per output group. The
staged control can use all 256 lanes in the product kernel.
It already gets the removal of the two global carry scans.
This is a stronger control than assigning those scans a cost.

Use dense 58-limb multipliers and pack every signed raw input
in 12 bytes. Compare every digit and each per-block histogram
with a separate integer implementation. Include a divisible
signed stress input with a nonzero last coefficient, a full
periodic square and smaller ragged edges. Check the selected
shift from a separate host implementation. Require agreement
before accepting timings. Count GPU timestamps and elapsed
wall time from a command buffer per reduction, after warmup.
Use eight comparisons alternating the lead, retaining all times.
Require savings in both halves and in total. Repeat a positive
result with different inputs in reversed order. Reject any
winning claim on a failed check. Exclude host setup and output
checking from kernel times and report run cost separately.
The timings exclude the spectral transform, CRT lift and the
recoding of the next input. No annual discovery credit from
a reduction alone. Use the existing lock, power and pressure
monitor, one host thread at low priority, and local Metal only.

Also measure a shorter multiplier of ten limbs on the same
raw input. This is a separate sensitivity conditional on the
shorter panel supporting a comparable search. Compare the
two widths by timed group with the lead reversed in alternate
groups. Run both layouts at both widths. Check a second seed
and order for a positive result on either comparison. The
candidate population, strike arithmetic and panel supply
must be repriced before transferring any width saving.

## Measurements

All three tests used the M4 at \(m=4,613,789\) with 12-byte
raw slots. The [Metal kernels](prime_norm_window_reciprocal_metal.metal)
unshift and shorten each row, accumulate both convolutions,
process the top and midpoint in a separate workgroup, center
the result and select the next shift. For \(x=x_0+2^{18}x_1\)
and \(u=u_0+2^{18}u_1\) accumulate \(x_0u_0,\ x_1u_1\)
and \((x_0+x_1)(u_0+u_1)\) in signed 64-bit sums, subtracting
the first two from the third for the mixed term. With
\(|x|<3\cdot2^{36}\), the largest absolute sum is below
\(58(4\cdot2^{18}+1)2^{19}<2^{46}\). The high and low
parts of each final convolution are normalized separately.

The [host](prime_norm_window_reciprocal_metal.mm) timed actual
full-width linear square coefficients of balanced periodic
inputs, after two warmups. The periods were 16, 32, 32,
and energies .7320, .7288, .7320 times the field product.
All used shift zero and factor one. Separately check full-size
signed synthetic data at shift three, factor six, including a
nonzero top remainder. Each run checked 36 short reductions
and eight at full size against an [independent streaming
oracle](prime_norm_window_reciprocal_oracle.hpp). All digits,
histograms, scores and choices matched. The [fixture
generator](prime_norm_window_reciprocal_inputs.hpp) also
passed 112 independent miniature direct squares and 448
stress and multiplier controls. The oracle matched 55 Python
fixtures and rejected 110 altered digits or histogram counts.

| Taps and layout | First GPU ms | Second GPU ms | Reverse GPU ms | Mean GPU ms | Mean wall ms |
|---|---:|---:|---:|---:|---:|
| 58 staged | 15.6000 | 17.4652 | 15.3216 | 16.1289 | 16.6554 |
| 58 fused | 13.4416 | 13.2257 | 15.3607 | 14.0093 | 14.5719 |
| 10 staged | 8.3139 | 9.3730 | 7.9308 | 8.5393 | 9.1483 |
| 10 fused | 5.2851 | 6.1029 | 6.4251 | 5.9377 | 6.4865 |

The first replication swapped the leading tap count but
preserved the within-width order. A third test reversed
each complete four-plan sequence from the first test.
It also poisoned the intermediate histogram buffers and
scores before validation and rechecked the last timed
endpoint. The first two logs have an independent statistical
replay. There was no exclusion of outliers or first samples.

* At 58 taps fusion saved 13.84% and 24.27% in the first two
  runs, then cost .255% more GPU time in the third. The first
  half of that run lost 4.42%. Reject a consistent saving
  at this width, despite the pooled 13.14% decrease.
* At ten taps fusion won 21 of 24 comparisons and each
  half of every run. It saved 30.47% in aggregate or 1.438×.
* Switching from 58 to ten taps won all 24 pairs for each
  layout. Savings were 47.06% staged and **57.62% fused**
  (2.359×). Fused wall time fell 55.49%. This changes the
  sampled population. The timed multipliers exercise the
  two arithmetic widths. They were generated separately
  from the [random progression](prime_norm_window_reciprocal_ten.md).

The three runs took 4.67, 4.75 and 4.94 seconds wall time,
including builds, and 2.37, 2.47 and 2.55 CPU seconds. Total
recorded GPU time was 2.018 seconds. Device allocations were
425,476,096 bytes per run, peak process RSS 326,402,048 bytes.
The smaller preliminary compile and check cost .92 CPU
seconds, with .714 CPU seconds for the oracle fixtures
and .39 for the generator. No cloud time. These are isolated
reductions. A full modular square must still include the
next input recoding, both transforms and exact reconstruction.

## Reproduction

Replay the [first](prime_norm_window_reciprocal_metal.txt),
[second](prime_norm_window_reciprocal_metal_repeat.txt) and
[reverse](prime_norm_window_reciprocal_metal_reverse.txt)
reports using the following commands. For new measurements
omit the log argument, then use the default order, the
replicate option and the reverse option respectively.

~~~sh
rtk proxy /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_metal.py --log prime_norm_window_reciprocal_metal.txt
rtk proxy /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_metal.py --log prime_norm_window_reciprocal_metal_repeat.txt
rtk proxy /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_metal.py --log prime_norm_window_reciprocal_metal_reverse.txt
~~~
