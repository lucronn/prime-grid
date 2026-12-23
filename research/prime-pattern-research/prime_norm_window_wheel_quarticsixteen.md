# A paired terminal FFT16 in the quartic square

## Protocol before testing the complete signed-row construction

The [paired FFT8 center](prime_norm_window_wheel_quarticshuffle.md)
still needs two output squares and the square of a difference
per paired frequency. The proposed FFT16 interleaves a sum
and a phased difference before the square. It replaces the
three Gaussian squares with two at the cost of different
twiddles and a changed bridge. Test the complete row mapping,
including the inverse, before any timing claim.

The preliminary independent computation matched 12,288
terminal outputs on already aligned rows over the field
with p=18,874,367. Use the same field for a distinct complete
row test with a dense 512-point reference. Its extension
contains both a primitive 512-squared root and a square
root of that root. Test all 769 physical row groups for
index, phase, bank and ownership identities. On a fixed
panel of boundary and interior groups include every cubic
component, both sides of 256, the two self pairs, zero
offsets and nonzero offsets. Check the signed bridge
against the original unsigned bridge. Start before that
bridge and compare both outputs after undoing it. Check
the factor of eight, a deliberate phase error, the exceptional
256 correction, the right-row conjugation and a wrong signed
representative. Require agreement at every coordinate.

Use an explicit radix 4 by 4 factorization. Price all scalar
products including warp imbalance, loads, exchanges, and
the required normalizing scale. Keep the change only as
a potential device experiment if it lowers product count
at the same exchange budget. No timing, probability or
forecast credit from algebra or simulation alone.

## Compact phase proposal before checking the packed coefficients

For each physical group the odd-input coefficient has the
form C times a 1024th root to the power s(2x+1), with
0 ≤ s < 64 and 0 ≤ x < 8. The 512 addresses use only
340 exponents. Their union with the positive quarter-turn
addresses has size 580. Index 340 real components and
580 differences with one common 32-bit address word per
lane and visit. Require the actual forward and conjugate
products to match direct arithmetic on all 769 groups and
every slot, with no change of the FFT16 result. Count
unique and issued sectors separately, including the mapping
table and both directions. Compare to a direct three-array
layout. Avoid inferring throughput from storage savings.

## Signed bridge and terminal identity

Put \(M=512^2\), \(\Omega=\rho^4\), \(w=\Omega^{512}\)
and \(\mu=w^{32}\). Represent the low row frequency \(u\)
by \(d=u\) through 256 and \(d=u-512\) thereafter. Use
\(\Omega^{nd}\) for time coordinate \(n\) of the bridge.
The partner's signed coordinate is \(-d\). The two
addresses coincide at \(u=256\), requiring an extra
\(w^{-n}\) on the right input and \(w^n\) after its
inverse if committed. This involves two right loads and
one committed right store per field and evaluation root,
or 12,288 pair rotations for both fields together. A
single common signed bridge suffices for all other groups.

In [the fused outer path](prime_norm_window_wheel_quarticouter.cuh) both directions
use the same natural address \(512n+u\). The [host path](prime_norm_window_wheel_quarticdevice.cu)
uses a transposed index on the inverse relying on symmetry
of the original weights. A production signed bridge would
require that index to be transposed back. This experiment
checks a separate implementation of the signed map.

Conjugate the right row before the forward transform and
after the inverse. Its forward result then equals the
conjugate of the original mate at negative full frequency.
For the eight terminal slots of a fixed lane \(s\), let
\(a_x,b_x\) denote the two partial transforms, with
\(x=0,\ldots,7\). Let \(A_k,B_k\) be the FFT8s of
\(a_x w^{s x}, b_x w^{s x}\). Write
\[
 \alpha=(\rho^2)^{d+512s}\zeta^{2h},\qquad
 T_k=\alpha^2\mu^{2k}=\Omega^{d+512(s+64k)}\zeta^h.
\]
Here \(\zeta\) is the primitive cube root and \(h\)
the left cubic component. Interleave
\[
 D_{2x}=w^{s x}(a_x+b_x),\qquad
 D_{2x+1}=-i\alpha w^{s x}(a_x-b_x).
\]
The FFT16 at \(k,k+8\) gives \(A_k+B_k\mp
i\alpha\mu^k(A_k-B_k)\). Square these 16 Gaussian values
and apply the unscaled inverse FFT16 to obtain \(Y\).
Adding and subtracting the two squared values gives
\[
 Y_{2x}\ \pm\ i\alpha^{-1}Y_{2x+1}
 = 8\,\mathrm{IFFT}_8\!\left[
 \begin{cases} A_k^2\\ B_k^2\end{cases}
 -\frac{1+T_k}{4}(A_k-B_k)^2\right]_x .
\]
The upper sign selects \(A_k^2\) and the lower selects
\(B_k^2\). This is exactly eight times the required
pair before removing \(w^{s x}\). It applies to the
self-paired rows too. The downstream inverse steps are
linear, so a production implementation can fold the
inverse of eight into the exit weights of this arm. The
reference checks the raw scale and its removal separately.

## Lane and arithmetic costs

Use \(s=8\lfloor t/16\rfloor+(t\bmod8)\) and
\(b=\lfloor t/8\rfloor\bmod2\). Thread \(t\) takes
\(x=b+2k\) for \(k=0,\ldots,3\) from both rows at the
last transpose. Its partner is \(t\mathbin{\mathrm{xor}}8\)
in the same warp. All eight lanes in a shared transaction
have the same x and visit distinct bank groups. In the
FFT16 it owns two \(r\)'s, \(2b,2b+1\), for input indices
\(r+4k\). A pair of FFT4s over k yields the first frequency
a. Exchange four Gaussian pairs so the same thread now
owns both \(a=2b,2b+1\) and all four r. Use twiddle
\(\mu^{ra}\) before the second FFT4. Apply the \(a=2\)
twiddles before the exchange to balance the two threads.
The inverse reverses the stages. The involutive exchange
moves eight Gaussian pairs per lane over both directions,
the same as the [paired center](prime_norm_window_wheel_quarticshuffle.md).
Predicated register selection and its cost remain open.

Assume a squaring uses two scalar products, a precomputed
rotation three, an eighth turn two and a quarter turn zero.
The reference uses a four-product complex diagonal coefficient.
Count per pair of threads for eight paired frequencies.

| Scalar products | Paired FFT8 | FFT16 | FFT16 with both lanes charged for the trivial external rotation |
|---|---:|---:|---:|
| Common prefix and inverse | 116 | 116 | 116 |
| Terminal external rotations in both directions | 84 | 90 | 96 |
| Terminal butterflies and their inverses | 16 | 40 | 40 |
| Gaussian squarings | 48 | 32 | 32 |
| Separate phase multiplication | 32 | 0 | 0 |
| Total | 296 | 278 | 284 |

The common prefix has four row visits with two FFT8s
and seven three-product rotations apiece. The FFT16
butterflies have two general and two eighth-turn products
per thread per direction. The extra right-side adjustment
for the two exceptional groups has the same operation
count as the earlier zero-offset adjustment. The uniform
comparison saves **4,724,736 scalar products** across
6,152 blocks of 64 pairs, or **4.054% of this inner
product count** excluding those common exceptions.
A reference with a three-product diagonal would cost
288 instead of 296, reducing the difference to 1.389%.
These counts omit additions, constant address work,
occupancy, bridge table preparation and loads.

## Verification and memory cost

The [simulation](prime_norm_window_wheel_quarticsixteen.py) checked all 769 row
groups, 98,432 lane phase squares and 787,456 packed
products in both directions combined. All 14,336
output pairs including independent duplicate copies
matched the original unsigned dense 512-point transforms
on 14 groups. Changing phase, omitting right conjugation
or missing the scale each changed all 14,336 results.
Omitting the 256 correction failed on all 2,048 affected
results. Using unsigned u for alpha failed on 3,072 of
3,072 affected results. A separate review checked the
terminal normalization, lane exchange, costs and inverse
bridge addressing.

The coefficient at \((s,x)\) equals a group-specific
constant times a 1024th root to \(s(2x+1)\). The union
of the 340 exponents with their quarter turns needs 580
difference entries. The [quarter-turn method](prime_norm_window_wheel_quarticturn.md)
thus needs 920 words per group, with three ten-bit indices
in each entry of a common 2,048-byte address map. This
takes 5,659,840 bytes per field plus the map, against
6,299,648 for the paired diagonal and 9,449,472 for
uncompressed odd triples.

Count aligned 32-byte sectors assuming a separate load of
each 64-bit component. Each group touches 230 distinct
coefficient sectors in the compressed table, versus 384
uncompressed. Yet one direction issues **1,011** requests
in sorted layout, **724** with the first-use permutation,
and another **64** for the map. Direct contiguous triples
issue **384**. If the inverse reloads the coefficients,
double these counts. Register retention competes with the
FFT and squaring temporaries. Prioritize contiguous triples
in a device experiment. Storage alone gives no speed credit.

Both initial and packed checks used .70 CPU and .93 wall
seconds in total, peak 109,363,200 bytes on one M4 thread.
No target verdict or price change. Reproduce with NumPy
on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticsixteen.py
~~~

## Shared-memory implementation and protocol before T4 timing

The [device kernel](prime_norm_window_wheel_quarticsixteen.cuh) uses s = threadIdx.x
and b = threadIdx.y. The partner is now t xor 64. This
keeps each side constant throughout a warp. Positions
2,3,6,7 cross on side zero, positions 0,1,4,5 on side one.
After exchange, both sides have natural r order in slots
0,4,2,6 for even a and 1,5,3,7 for odd a. The a=2
rotations precede the exchange. The odd a rotations follow
it. Reverse these operations around the pointwise squares.

Each thread consumes both rows at the four slots
(s xor x)+64x with x=b+2k. It reuses its row-zero slots
to send the crossing registers. After a block barrier,
the opposite side reads those slots, does both FFT4s,
squares, inverts, and writes the return into the very
slots it consumed. A second block barrier hands them
back. During each phase every overwritten address has
a single reader who is also its next writer. The initial
and final transposes each need three block barriers.
The eight total compare to ten in the incumbent center.
In the LLVM device output, both arms had 48 static shared
loads and 48 static stores, zero local loads or stores and
zero shuffles. Static counts include alternate branches.

The direct odd triples use 9,449,472 bytes per field.
Two extra tables of 4,194,304 bytes per field allow
comparison to the original bridge. The conjugate of the
second signed table absorbs the factor 1/8, including
at fixed rows. For column 256 the right input and output
each use conjugation followed by the positive rotation.
The right output is suppressed at both self pairs.

The [CPU replay](prime_norm_window_wheel_quarticshufflecheck.cpp) exercised
the actual source for 14 groups across four evaluation
roots and four 64-bit fields. All 212,992 committed pairs
agreed with ordinary-residue arithmetic at both the raw
eightfold and final normalized scales. All 1,048,576
signed entries and as many scaled entries matched direct
calculations. A corrupted phase changed 4,096 of 4,096
affected pairs. Both packages compiled through LLVM
syntax checks. Host replay including compilation took
2.65 CPU seconds, 3.14 wall, peak 182,353,920 bytes.

Compare the [confirmed turn](prime_norm_window_wheel_quarticturn.md) against
the new center using the existing full state checks,
forced recovery and six GMP hashes. Use one supervised
T4 with watchdog and 150-second work lease per trial.
Keep all 16 paired measurements in ABBA lead order
on the 16-step input. Require a lower pooled time,
median pair ratio below one, and wins on both pooled
halves and both lead groups before running the 96-step
mixed-scale input. Apply the same gates there. Check
registers, spills, stage diagnostics, clock sensitivity
and replay. Estimate the calendar only after independent
verification and both wins, retaining shared CPU costs,
proof, reserve and the independent repeat. A failed
experiment earns zero forecast credit.

## Short T4 result · December 20, 2026

**Retire this implementation.** On the 100,004,924-digit
fixture with a = 83,052,291, t = 1 and v = −72, the new
center lost every one of 16 pairs. Each arm performed
256 timed squares. The two halves were 2.36902% and
2.46317% slower. The two lead subsets were 2.44898%
and 2.38328% slower. Individual regressions ranged from
2.17452% to 2.76733%. The pooled regression was 2.416122%
and the median pair regression 2.397288%.

| Measured quantity | Three-product rotations | Paired FFT16 |
|---|---:|---:|
| Mean ms per complete square | 11.573391 | 11.853018 |
| Median ms per complete square | 11.572582 | 11.847199 |
| Forward diagnostic ms | 1.982936 | 1.976410 |
| Center diagnostic ms | 3.369594 | 3.665002 |
| Inverse diagnostic ms | 2.180888 | 2.183804 |
| Mean sampled SM MHz | 1245.94 | 1258.59 |
| Center registers per thread | 112 | 128 |
| Shared bytes per block | 16,384 | 16,384 |

The diagnostic center took 8.76687% longer. Each of these
two [resource readings](prime_norm_window_wheel_quarticemit.cu) targets the
corresponding specialized kernel. The compiler reported
zero spills and warnings. Both kernels fit four blocks
by shared memory, so the register increase alone provides
no causal attribution. Weighting by sampled clock gave a
3.45545% regression. Across the nine pairs with a lower
sampled clock on FFT16 the regression was 2.47350%.
Memory clock was 5000 MHz.

All six GMP endpoint hashes, both diagnostic and all
32 timed states with top trits passed. Forced replay on
the new arm and all eight timed recovery checks on the
control passed. Mean extra cost was 40.234984 ms, maximum
40.974337 ms. There were zero natural retries on the
15 distinct transitions. An independent audit matched
the archived source, report, hashes, timing and release
records. The short result fails every speed gate and
ends this comparison. Retain the [earlier two-input
estimate](prime_norm_window_wheel_quarticturn.md) of **269,031.04 years**
under its stated assumptions.

The initial assignment `150f91d4f0064fe4b0c3dc80eb8c3e2c`
timed out launching the worker. The same handle lacked
a driver log on polling. Release completed after 44.6964 s
with three meter checks, .016389 CU estimated, zero metered.
After confirming release, the [controller](prime_norm_window_wheel_quartict4.py)
switched the source upload to bzip2. All 18 modes passed
local round trips. The short upload fell from 51,520 to
45,208 bytes. The timeout cause remains uncertain.

Successful receipt `e56933cefffc4215b510e593e6d05a9b`,
report SHA-256
`9612cbf75de99def39d498430ee45a44022776ec476c1c2f9eda02f8623a7980`.
Build 21.485 s, setup 1.586579 s, trial 11.505 s,
44.07248 s through release, 11 meter checks and .016160
estimated CU. The post-release read showed zero balance,
rate and assignments. Total metered across both was zero.

For CPU reproduction use the [paired verifier instructions](prime_norm_window_wheel_quarticshuffle.md#reproducing-the-kernel-check)
with `-DQUARTIC_SIXTEEN` in place of `-DQUARTIC_SHUFFLE`.
Recheck the receipt locally with

~~~sh
python -B prime_norm_window_wheel_quartict4.py --sixteen --verify e56933cefffc4215b510e593e6d05a9b
~~~
