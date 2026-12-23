# Fusing inner row transforms for quartic squaring

## Protocol fixed before T4 timing · December 20, 2026

Use the new sign cohort with \(X=2^{83052291}\) and
\(N=X^4+X^3-72X^2+1\), a 100,004,924-digit TF18 survivor.
Start mt19937_64 at 20261220534. Draw 6,291,456 six-bit
thresholds, force the last to zero, then draw balanced
digits and force the last digit to the negative half radix.
The raw top trit is zero and the recoded top is −1.
Use sixteen dependent unscaled squares. Compare the first
square with a separate CPU radix-two transform and require
all digits and top trit to match independent GMP SHA-256
digests at steps 1, 2 and 16 for all four arms.

Use the same positive fields, full Horner evaluation, adjacent
layout, fused outer rows, radix and carry in all arms.

- **control** uses forward rows, the three-component center and inverse rows.
- **six** combines those three operations within six shared rows.
- **split** moves the length-three DFT to the endpoints and uses
  a diagonal correction between separate binary row launches.
- **two** combines the diagonal correction and both binary
  transforms in two shared rows. This is the primary contrast
  with control. The other arms diagnose the costs of each change.

The length-three transform sends the right cyclic shift to
multiplication by \(\zeta^h\), with \(\zeta=(-1+i\sqrt3)/2\).
Conjugation pairs \((h,k)\) with \((-h,-k)\). For the values
\(L,R\) there, form \(D=L-\overline R\) and subtract
\((1+\omega^k\zeta^h)D^2/4\) from \(L^2\), and its conjugate
from \(R^2\). The inverse unnormalized cubic DFT supplies the
factor three already present in the exit divisor. In transposed
storage \(k=u+512x\) pairs with row \(-u\bmod512\) and column
\(-x-[u\ne0]\bmod512\). Duplicate fixed rows in shared memory
and commit one copy. The fused paths remove two intermediate
read/write pairs across 12 planes of 262,144 sixteen-byte points
in two fields, or 384 MiB of logical traffic per square before
phase tables and duplicated rows. At 320 GB/s that volume alone
takes 1.258 ms. Extra work, cache and occupancy affect the result.

Warm up all arms and check all 12 digests. Measure 16 rounds of
four chains. Visit 0,1,3,2 shifted by the round number modulo
four and reverse positions in rounds 4–7 and 12–15, zero based.
Use whole-chain GPU events, with reset before and full-array and
trit comparison after each visit. Keep every visit. Collect SM
and memory clocks and separately time the seven stages on each
arm, again checking the final state. Report kernel resources.
For a directional gain require agreement of the pooled time
ratio, median paired ratio, both halves and each order relative
to control. Require a fresh independent input before generalizing
a gain. Only sixteen distinct steps enter each arm.

Hold the [eight releases](prime_norm_window_wheel_quarticdual.md)
and screening price of 1.6 ns fixed. Compare projected elapsed time
for the same conditional odds under the measured prices. Include
full common setup, build, corrections, reserve and independent
proof. Compare with the earlier paired receipt separately.
Use one supervised T4 assignment with 150 seconds of work time,
rate checks and a release reserve.

## First T4 result

[Report](<../experiments/short-transform-332268407/race/cuda-quartic-96/dec4406c14d44448922bc1a8019cfa0d/report.json>)
SHA-256 17e7cf454f65e5818932251dc5792ee49a32478569d022acc199c9a1d9b9c8ff.
All four CPU paths matched GMP at step 1. The CUDA trial passed
all 12 reference checks, 64 timed and four diagnostic final-state
comparisons. All durations below are milliseconds per square.
Each arm timed 256 squares in repeated 16-step chains.

| Arm | Pooled | Middle diagnostic | Endpoint sum | Wins vs control | Time saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| control | 13.332956 | 3.927260 | 2.823416 | | |
| six | 13.610405 | 4.394068 | 2.824314 | 0/16 | −2.081% |
| split | 13.395905 | 4.016480 | 2.833954 | 1/16 | −0.472% |
| two | 12.771977 | 3.484630 | 2.830730 | 16/16 | 4.207% |

Two saved 4.222% by paired median, 4.284% and 4.131% by half,
4.222% and 4.193% by lead order. Six used 120 registers and
48 KiB shared memory, two used 86 and 16 KiB, split used 48
and zero. Both cubic endpoints used 12 KiB, with 80 and 76
registers. No spill loads or stores. SM clock samples for control
and two averaged 1289.53 and 1298.44 MHz, memory 5000 MHz.
NVCC warned twice on a host constexpr reciprocal called by a
dual-qualified multiply. Explicitly qualify the constant evaluator
for both targets before the independent test.

The frozen model gives 306,441.01 years for this control and
296,277.08 for two, a 3.31676% saving. The prior paired reference
was 304,639.45 years, a different assignment. At 1.6 ns the
sixth release adds 2,726.32 years of waiting with two. The
percentage saved against control falls to 0.42446% if screening
takes 1.8 ns. The T4 was assigned for 81.16 seconds through
release with eight meter checks, estimated .029760 CU and zero
metered change. Local GMP used 14.41 CPU seconds and peaked at
920,092,672 bytes. CPU replay used 4.47 CPU seconds and peaked
at 504,676,352 bytes. Neither test ran the full exponent.

## Independent input protocol fixed before the second T4 trial

Reuse the [previous confirmation](prime_norm_window_wheel_quarticdevice.md)
fixture \(a=83048220,t=-1,v=1\) with 100,000,022 digits, seed
20261220491, a positive recoded top, two disjoint fields and
scales 1,3,6,1,1,1,3,1,6,1,1,1,1,3,1,1. This tests the original
cohort, a different radix schedule and a smaller carry correction.
The stored independent GMP digests predate both inner trials.
Use the same CPU checks, all four arms, 16 rounds, timing,
reference checks, interpretation rules and one bounded T4
allocation. Require all directional checks on two versus control
to pass on both fixtures. Price each separately, then use the
slower observed pooled time for each arm across the two trials,
the larger build and the larger setup on every slot. This is a
sensitivity check across two fixtures. All costs and probabilities
retain the same eight releases and independent proof allowance.

## Confirmation and combined estimate

[Confirmation report](<../experiments/short-transform-332268407/race/cuda-quartic-96/c6889780d50340268c152e159fc9a4e8/report.json>)
SHA-256 1ec03b1a51e9a57354d24604f50fc5edd36dcf840607288fc42610e251f68703.
All four CPU paths passed, and the GPU passed 12 GMP checks,
64 timed and four diagnostic final-state comparisons. Every
visit of two beat every visit of control on this input as well.
Memory stayed at 5000 MHz. The second run compiled without
warnings or spills. It used the same inner kernel resources.

| Arm | Pooled ms | Middle ms | Endpoint sum ms | Wins vs control | Time saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| control | 13.337041 | 3.928202 | 2.825132 | | |
| six | 13.649817 | 4.423990 | 2.824840 | 0/16 | −2.345% |
| split | 13.416254 | 4.017920 | 2.836550 | 0/16 | −0.594% |
| two | 12.808725 | 3.536980 | 2.836308 | 16/16 | 3.961% |

The paired median saving was 3.948%, both halves 3.986% and
3.936%, and both lead orders 3.951% and 3.972%. The second
control and two sampled SM clocks averaged 1251.56 and
1283.91 MHz. As a sensitivity check, weighting each visit by
the mean of its two clock readings gives 3.55% and 1.48%
savings on the two inputs. On the four rounds per input
with lower sampled clocks for two, it saved 4.06% and 3.89%.
The readings only bracket the timed interval. Sustained
fixed-clock performance remains unmeasured.

Both inputs favor fusing the conjugate pair after cubic
diagonalization. The six-row group and standalone diagonal
center both lost time. Keep the two-row path for future tests.
Using the slower rate per arm and maxima of build and setup,
each slot pays 20.809387 s to build, 1.178673 s to set up,
1.08 s for handoff and 60 s for corrections. The fixed
188.26 days include 108.12 days for the independent proof.
The [calculation](prime_norm_window_wheel_quarticinnercost.py)
agrees in forward and release-delay forms on 2,181,282 slots
and 725,134,745,200,166 primary squares.

| Screening ns/phase | Prior years | Matched control years | Two years | Saved vs control |
| ---: | ---: | ---: | ---: | ---: |
| 0.8 | 304,626.07 | 306,521.51 | 294,381.78 | 3.960% |
| 1.6 | 304,639.45 | 306,534.89 | 296,748.23 | 3.193% |
| 1.8 | 317,093.34 | 317,291.17 | 316,022.84 | 0.400% |
| 2.0 | 340,601.00 | 340,798.83 | 339,530.50 | 0.372% |

At 1.6 ns the two-row path costs 294,320.58 primary T4 years
and 261,759.06 concurrent M4 years. Add 68.32 years for the
initial release, 2,353.07 years for the sixth-release delay
and 6.26 years for the other costs. The projected time falls
2.59035% relative to the preceding 304,639.45-year price.
The .500083251 conditional score retains the unverified
[deep survival, prime rate and dispersion assumptions](prime_norm_window_wheel_quarticdual.md).
A 1% relative prime-rate decrease still drops that score to
.496600. Only 32 distinct steps across two inputs were tested.
They give no prime verdict. A single primary power at the second
rate would take about 49.25 days if that rate held throughout.

At 1.560374277 ns per phase the earlier work just covers
release six. At that price the model predicts 294,394.50 years.
The next test is whether screening or the order of releases
can meet this bound on held-out data and unchanged quotas.
The second T4 assignment lasted 52.49 seconds with 17 meter
checks and .019246 estimated CU. Both assignments together
used .049006 estimated CU and zero metered balance change.
The final meter showed zero assignments and zero rate.
The second host check used 4.65 CPU seconds, 4.99 wall seconds
and 503,463,936 bytes peak RSS.

### Offline reproduction

Use the project Python with FLINT and NumPy for the last command.
The first two build the host replay with clang++. The two
verification commands consume archived reports.

~~~sh
python -B prime_norm_window_wheel_quarticinner.py --host
python -B prime_norm_window_wheel_quarticinner.py --host --confirm
python -B prime_norm_window_wheel_quartict4.py --inner --verify dec4406c14d44448922bc1a8019cfa0d
python -B prime_norm_window_wheel_quartict4.py --inner-confirm --verify c6889780d50340268c152e159fc9a4e8
python -B prime_norm_window_wheel_quarticinnercost.py dec4406c14d44448922bc1a8019cfa0d --confirm c6889780d50340268c152e159fc9a4e8
~~~
