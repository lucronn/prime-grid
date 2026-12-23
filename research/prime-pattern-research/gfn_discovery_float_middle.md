# Concurrent integer and binary32 middle stages on T4

## Device protocol · December 22, 2026

The previous request ended before a T4 was assigned. Repeat
the [frozen benchmark](gfn_discovery_float_middle_t4.py) once,
with the same 13 files, 150-second work window, zero-balance
supervisor, independent watchdog and release verification.
Manifest `60c74ddda6c4782039fcfe27122909ecaca70cdf147f24584557fd9b392e2d32`.
The old archive and current payload agree on every byte.
Use the original six orders per block, two warm-up rounds and
two scored blocks. Each timing covers 32 complete out-of-place
middle calls. The final output and all disabled regions must
match. Verify the independent square results and damage checks.
Preserve the withheld 43-bit outcomes and five-set tags 7–15.

K uses eleven integer transforms. S runs eight integer and four
binary32 transforms serially. B groups four integer rows with
each floating-point pair. T groups two and three, leaving three
integer rows to run separately. F and I disable the integer or
floating-point part of B. Require B or T to beat K and S on
pooled event and wall time and win all four comparisons
simultaneously in at least ten of twelve scored rounds before
considering integration. Check the receipt separately and
recompute all ratios with exact decimals.

Calculate apparent overlap (F+I−B)/min(F,I) and the fraction
necessary to beat both controls in the same observation. Also
grant perfect overlap at unchanged isolated times to check
whether concurrency alone could rescue B under that model.
Report sensitivity by scored block. The middle excludes the
carry and outer columns. Retain the original campaign price
until a complete trajectory wins and replicates independently.

## Result on the free T4

Retire both serial-loop layouts. On the [six-arm trial](gfn_discovery_float_middle.cu)
the faster mixed layout T took **54.225% longer** than K.
The integer-only control I already took **34.481% longer** than K
while computing only eight of the eleven integer rows per input
row. Each of S, B, T and I lost all twelve paired event and wall
comparisons against K. B and T each beat S once and won zero
simultaneous comparisons against both controls.

| Schedule | Event ms per middle | Wall ms per middle | GPU change from K | Wall change from K |
| --- | ---: | ---: | ---: | ---: |
| K, eleven integer | 1.026014661 | 1.026475927 | — | — |
| S, separate | 1.450745662 | 1.451162901 | +41.396% | +41.373% |
| B, four serial integer rows per FP pair | 1.814965755 | 1.815417091 | +76.895% | +76.859% |
| T, two and three plus separate rows | 1.582370311 | 1.582813677 | +54.225% | +54.199% |
| F, B with integer off | 0.763901994 | 0.764327471 | −25.547% | −25.539% |
| I, B with FP off | 1.379796813 | 1.380317758 | +34.481% | +34.472% |

Each row averages 384 scored calls. B took 25.106% longer
than S and T took 9.073% longer. B's GPU excess over K was
77.223% in rounds 2–7 and 76.574% in rounds 8–13. T's was
56.379% and 52.118%. Even the closest individual T round
lost 34.171% on the GPU. Scored sensors spanned 600–1,230 MHz
and 59–62 °C. This short benchmark repeated an out-of-place
calculation on the same inputs. The data do not estimate a
sustained rate for the full power.

Pooled apparent overlap was 43.0334% on GPU and 43.0742% on
the host. The GPU median across rounds was 44.9349%, spanning
−6.0503% to 75.0767%. This statistic includes the effect of
contention, scheduling and frequency variation. Under the
fixed isolated-time model, beating S requires 90.7123% overlap.
Beating K requires **146.3125%**, above the model maximum.
Even with perfect overlap the larger component takes 1.379797 ms.
These controls describe B. T uses a separate launch for three
of the rows.

The arithmetic controls checked 23,068,672 integer words,
8,388,608 floating-point results and three mutations. All 84
samples matched their active reference and unused-region checks.
The compiler reported 15 kernels with zero stack and spills.
K and the eight-row control used 80 registers and three resident
blocks. Standalone FP pairs used 96 and 92 registers with one
block, and both mixed kernels used 80 registers with one block.
B assigns only eight of the 24 warps to its integer loop. The
[new 2:1 placement](gfn_discovery_float_single.md) removes it.

## Why the previous price model missed

The [native model](gfn_discovery_float_middle_native.py) charges
\(\max(V/2,F+I-a\min(F,I))\) per group, where V counts
instruction visits, F counts floating-point arithmetic and I
includes an extra t for each wide or high product. Here
\(0\le t,a\le1\). Its largest relative mixed cost occurs at
a = 0 because K uses integer arithmetic. With the pinned
[compiled paths](gfn_discovery_float_middle_native.py), K costs
\(141(1163+280t)/2\). Both FP paths combined cost
\(2(1612+2020+390+391+190t)\) before the launch factor.
Add \(80+r(1182+293t)\), with r = 8 for B or 5 for T,
and multiply by 13/2. T also costs \(39(1180+286t)/2\).
The charged arithmetic dominates the half-visit term at zero
overlap. Each ratio has positive denominator and reaches its
maximum at an endpoint.

| Arm | Largest modeled time ratio to K | Measured event ratio | Excess over model maximum |
| --- | ---: | ---: | ---: |
| B | 1.455675 | 1.768947 | 21.521% |
| T | 1.455200 | 1.542249 | 5.982% |

Both wall ratios also exceed the whole modeled range. Tuning
overlap and product weight cannot reproduce these measurements.
In particular, apparent overlap from F and I cannot calibrate a.
The static analysis below prices changes in arithmetic work.
Elapsed time needs a new measurement with the new placement.

## Bound on reordering the boundary

Grant arbitrary assignment of 6,144 inverse and forward jobs on
40 slots in 154 epochs, ignoring precedence and the extra cost at
bootstrap. Keep the fixed mix of roles, 4,096 active carry slots
and at most 32 active per epoch. Even this relaxation cannot offset
the measured middle penalties if their ratios transfer and the
existing boundary price applies.

For column i let \(b_i,c_i\) be its inactive and active cost at
perfect overlap. Use nonnegative column prices \(\lambda_i\) and
carry price p satisfying

\[
40\lambda_i\le b_i,\qquad
32\lambda_i+8\lambda_j+p\le\max(c_i,b_j).
\]

With r active slots, choose a highest-price active i and inactive j.
Interpolate the idle-j and pair inequalities with weights
\(1-r/32,r/32\). The right side is at most the epoch peak.
The left side covers all column prices plus \(p r/32\).
At r = 0 use only the idle inequality. Summing gives a lower
bound even if every job placement changes. The [exact checker](gfn_discovery_float_front_floor.py)
interpolates the two price certificates and verifies the 56
inequalities at both endpoints and all four internal switches.
It rejects an inflated carry price. The K boundary is convex
in t and bounded above by its endpoint chord. The middle K
charge is affine and positive.

| Wide product weight | Packed boundary floor | K boundary | K middle | Middle saving needed |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 134,281.125 | 127,344.1875 | 81,991.5 | >8.460557% |
| 2 | 148,015.925 | 150,723.3125 | 101,731.5 | >−2.661307% |

Thus a slowdown of 2.661307% or more rules out a net gain
throughout this model. Using the actual T middle ratio in
the same additive sensitivity would require a **34.91–36.60%**
improvement over K's boundary at the two weights. This bound
applies to the fixed instruction vectors and prices.

## Verification and resources

Attempt `0fba500411294592a9203e01261e6459` returned report
SHA256 `fb5494ad7ffe52fbb4b6cec7dc4a35d677258eca98707dbb5ef68801388dcff7`.
The [second reader](gfn_discovery_float_middle_check.py)
reconstructed clock totals from integer ticks, checked the
manifest, command, occupancy and ordered samples, passed seven
synthetic gate tests and rejected 20 damaged reports. Both
readers agreed on every scored time within 1e-12 ms. Static
vectors come from the matched offline build. The remote receipt
records compiler resources and source hashes.

One free T4 used 8.873571 s to build and 7.479300 s to run.
Receipt arrived 49.680035 s from request. Confirmed release
took 50.266784 s total with four meter checks. Estimated usage
was 0.018431 CU, billed usage zero. A separate status check
showed zero assignments and zero rate. M4 supervision took 4.17
CPU seconds with 132,349,952 peak bytes. The original receipt
and final independent check used 1.19 and 1.29 CPU seconds.
The separate native archive check used 1.66 CPU seconds and
the exact inequality check 0.03. Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
with these commands.

~~~sh
python -B gfn_discovery_float_middle_t4.py --verify 0fba500411294592a9203e01261e6459
python -B gfn_discovery_float_middle_check.py
python -B gfn_discovery_float_front_floor.py
~~~
