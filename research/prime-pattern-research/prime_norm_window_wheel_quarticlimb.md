# Short products inside two-row quartic squares

## Protocol frozen before device timing · December 20, 2026

In the [second two-row test](prime_norm_window_wheel_quarticinner.md),
the two outer transforms and the middle diagnostic cost 8.45 of
12.95 ms. Each performs many exact products in both fields.
A 10% improvement in these stages alone would save about 6.5%
per square. Check whether choosing fields with a full low word
of ones shortens the reduction at the same transform length.
The independent wider proof retains its original fields.

Use \(B=2^{32}\), \(p=KB-1\), \(3\mid K\). Require the original
positive twist, root and interpolation identities, and the same
short coefficient capacity test. Check all active signed rows
over the original 26 bins. Preserve each uncovered position on
the old path and charge the slower implementation there.
Any extrapolation needs that audit. Keep all original slots
and [shared CPU deliveries](prime_norm_window_wheel_quarticcoalesce.md).

Compare complete dependent squares on one T4 with three resident
table sets. The control uses the previous fields and Montgomery
reduction. Aligned changes only the fields. Limb also uses the
six-product reduction. Every arm uses full Horner, the endpoint
cubic DFT, fused outer and two-row inner routines, and the same
carry, scale sequence and randomized thresholds. The first
input is \(a=83052291,t=1,v=-72\). Repeat a directional gain in
a separate assignment on \(a=83048220,t=-1,v=1\), changing the
field pair, carry, recoded top and scale list. Reuse the earlier
GMP digests. Check the full host first square of each arm first.

Require all nine GPU digests per fixture at steps 1, 2 and 16,
and compare the full final digit array and trit after every
timed and diagnostic visit with the checked warmup. Run 18
rounds, with the six lexicographic visit orders, followed by
the six in reverse order, then forward again. Each visit times
16 consecutive steps. Take separate stage timings on all arms.
Report clocks, registers, spills and all pooled times. Check
both limb versus control and limb versus aligned. A directional
improvement must hold on pooled time, median paired ratio,
each half and each lead order for both contrasts and both
inputs. Include the aligned versus control comparison. Keep
all visits. A winning pilot requires the independent fixture.

Use the slower pooled price per arm, maximum setup and the
entire compilation cost per slot in the shared eight-release
calendar. Include all prior charges. Also compare separately
with the 294,395.16-year projection. Recheck the CPU deadline
at each release. No multiplication of independent speed ratios.
Use at most one supervised T4 allocation per input, each with
the existing 150-second work window, watchdog and release reserve.

## Arithmetic identity and field coverage

Let \(H(z)=\lfloor z/B\rfloor\), \(L(z)=z\bmod B\).
A step \(F(z)=H(z)+K L(z)\) satisfies
\(BF(z)=z+pL(z)\). For \(a=a_0+Ba_1,\ b=b_0+Bb_1\),
the [kernel](prime_norm_window_wheel_quarticlimb.cuh) computes

\[
\begin{aligned}
x&=a_0b_0,&y&=a_1b_0,&z&=a_0b_1+L(y),\\
t&=K L(x)+H(x)+L(z),\\
h&=a_1b_1+H(y)+H(z),& l&=K L(t)+H(t).
\end{aligned}
\]

Expanding the first step gives \(F(ab)=Bh+t\).
Consequently \(F(F(ab))=h+l=(ab+(L(x)+BL(t))p)/B^2\).
The two low digits form a number below \(B^2\), so the sum
is below \(2p\) for canonical inputs. A single modular
addition handles both carry and ordinary correction. The
summand \(l\) may individually exceed \(p\).

The intermediate bounds are \(z\le K(B-1)\),
\(t\le (B-1)^2+2B-3\), \(h\le K^2-1\) and
\(l\le(K+1)(B-1)\), all below \(B^2\). The CUDA
specialization uses six unsigned mad.wide.u32 instructions.
The host uses the same split with widened products.
The scalar test compared 2,595,624 cases against direct
128-bit congruences and two explicit radix steps. Of these
1,335,424 involved the four benchmark moduli, including
349,956 carry corrections, 1,726 ordinary corrections and
eight cases with \(l\ge p\).

The [field audit](prime_norm_window_wheel_quarticlimbfields.py)
searched \(p+1\) divisible by \(3\cdot2^{32}\), and used the
opposite sign in the existing signed catalog to obtain
positive twists. It visited 21,122 steps and 1,414 primes.
The 694 distinct selected fields have
\(2^{64}-1-p\le63364\cdot 2^{32}\). All 948 widths agreed
with independent inversion of the native tap bounds. The
1,266 sign and parity classes passed 20,256 endpoint
evaluations, including interpolation. The peak unguarded
load was 1.00001556 and the peak after fallback .9999999554.

Of 64,655,094 raw positions 279 require the older fields.
There are 47 eligible at the 17-bit screen and 40 at 18
bits, distributed 1, 7, 1, 1, 4, 11, 12, 3 by input region.
Any later candidate must have passed both depths. Charge
40 full-length differences at the largest slot length when
the older method is slower. Add 60 seconds of one-time
setup for the aligned catalog, covering the 8.46-second
local audit. Both fixtures pass the new bound. The primary
order is insufficient for the earlier wider proof, so that
proof uses the separately checked original fields.

## Two T4 trials · December 20, 2026

The second input used 100,000,022 digits and the first
100,004,924. Both host replays agreed with the first GMP
square in all three arms. Each T4 trial matched all nine
GMP digests. Across the two trials the device also matched
108 timed and six diagnostic final arrays and top trits.
The 18 digests represent three implementations at three
checkpoints per input. Repeated visits cover only 32 distinct
steps across the two inputs. Both primality tests remain open.

| Input | Control ms | Aligned ms | Limb ms | Saved vs control | Saved vs aligned |
| --- | ---: | ---: | ---: | ---: | ---: |
| First | 13.084611 | 12.984733 | 12.629119 | 3.4811% | 2.7387% |
| Second | 12.725793 | 12.643489 | 12.306527 | 3.2946% | 2.6651% |

Every comparison won all 18 pairs on each input, including
aligned versus control (0.7633% and 0.6468%). Even the slowest
limb visit beat the fastest aligned and control visits on
each input. The paired median savings against control were
3.4365% and 3.3204%. The four half and visit-order comparisons
ranged from 3.4138% to 3.5484% and 3.2838% to 3.3055%.
Against aligned the corresponding medians were 2.7658% and
2.7231%, with group ranges 2.7044–2.7730% and 2.5743–2.7556%.

Sampled mean SM clocks in control, aligned and limb order
were 1195.42, 1190 and 1205 MHz on the first assignment,
1312.50, 1318.33 and 1327.08 MHz on the second. Memory ran at
5000 MHz. Multiplying each visit time by the mean of the two
bracketing SM clock samples gives a sensitivity of 2.7020%
and 2.2213% saved against control, 1.5110% and 2.0198%
against aligned. In the five and seven pairs where limb had
a lower sampled clock than control, limb saved 3.2447% and
3.2584%. The clocks can change during each visit.

| Arm | Forward | Middle | Inverse | Project | Interpolate | Lift |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Control registers | 86 | 86 | 80 | 80 | 76 | 48 / 44 |
| Aligned registers | 92 | 86 | 78 | 80 | 76 | 48 / 44 |
| Limb registers | 88 | 102 | 88 | 80 | 80 | 48 / 44 |

Both compiler logs were free of warnings and spills.
Forward, middle and inverse diagnostics in ms went from
2.4645, 3.6268, 2.5428 to 2.3011, 3.5571, 2.4270 on the
first input, and from 2.3708, 3.4463, 2.4521 to 2.2138,
3.3578, 2.3178 on the second. Use the full dependent
chain times for pricing.

## Discovery cost at fixed candidate supply

The [offline calculation](prime_norm_window_wheel_quarticlimbcost.py)
uses the slower pooled rate per arm. It checks both calendar
directions and keeps the original 2,181,282 slots and
725,134,745,200,166 primary squares. Each slot pays 36.856482 s
for compilation, 1.484300 s for setup, 1.08 s for handoff
and 60 s for corrections. The fixed 188.260083 days include
the independent wider proof. Add 60 s of preparation and
70.141420 days for 40 possible fallback tests on the limb path.

| Screening ns/phase | Prior years | Control years | Aligned years | Limb years | Saved vs prior |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.8 | 294,381.78 | 300,722.27 | 298,427.29 | 290,256.09 | 1.4015% |
| 1.6 | 294,395.16 | 300,735.65 | 298,440.67 | 290,324.77 | 1.3826% |
| 1.8 | 311,838.58 | 312,502.03 | 312,262.29 | 311,408.72 | 0.1378% |
| 2.0 | 335,346.23 | 336,009.68 | 335,769.95 | 334,916.37 | 0.1282% |

At 1.6 ns the same-trial comparison saves 3.4618% (1.03586×).
The prior measurement of the control was faster. The reduction
from the preceding projection is 4,070.39 years (1.01402×).
The new estimate charges 290,193.57 primary T4 years, 7.58
other years, 68.32 years before startup and 55.30 years
waiting for delivery four. CPU work totals 257,574.80 M4
years in parallel. The .500083251 score still assumes the
[deep survival, dispersion and prime-rate model](prime_norm_window_wheel_quarticdual.md).
The short chains establish an arithmetic improvement.
Sustained throughput and discovery odds remain unverified.

A separate scheduling check bounds further savings from
hiding delivery four at 55.30414 years (0.01905%). Using
period 128 in [the scheduler](prime_norm_window_wheel_quarticcoalesce.py)
and (33,13,15) in the two calendar calculations reached the
startup-only floor of 290,269.47 years. Recompiling the
[dispatcher](prime_norm_window_wheel_quarticdispatch.c) with
only the period changed to 128 passed all 386 mock prefixes,
with a maximum 1.284 ns per lookup. Delivery six binds at
12.621962284 ms. This sensitivity used 0.40 M4 CPU seconds.
The headline keeps the original period 64 since the larger
period still needs held-out physical scan timing.

## Receipts and reproduction

The assignments lasted 65.362 and 66.442 seconds through
release, with 21 and 18 meter checks. The two builds took
36.856 and 36.670 seconds and the trials 19.434 and 19.618
seconds. Estimated total consumption was 0.048328 CU.
The recorded balance change was zero. The final account
check showed zero assignments and zero hourly rate.
The two host replays used 6.43 and 6.11 M4 CPU seconds,
7.31 and 6.87 wall seconds, peak RSS 508,903,424 bytes.
The field audit took 8.25 CPU seconds and 8.46 wall seconds.

The two reports have SHA-256 digests
`2d754bf209832b68f80235e4bcb912e56a0c88aced80630dda18c5084caf9827`
and `e8205b6bfdf820185afe4d77fa66899f2096c171e979320dc54250679b61617b`.
Use the archived reports and project Python with FLINT and
NumPy for the cost calculation.

~~~sh
python -B prime_norm_window_wheel_quarticlimb.py --host
python -B prime_norm_window_wheel_quarticlimb.py --host --confirm
python -B prime_norm_window_wheel_quartict4.py --limb --verify bbd3736e334a464b80252f0eeed18ae0
python -B prime_norm_window_wheel_quartict4.py --limb-confirm --verify 2a3db0a29f91420a8f1e202eada3676f
python -B prime_norm_window_wheel_quarticlimbcost.py bbd3736e334a464b80252f0eeed18ae0 --confirm 2a3db0a29f91420a8f1e202eada3676f
~~~

The next test should extend the chain on a fresh input with
independent GMP checkpoints. Measure whether the gain persists
after clocks settle and include the CPU delivery delay before
crediting any change to the estimate.
