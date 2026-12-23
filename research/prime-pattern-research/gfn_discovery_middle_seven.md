# A common rounded quotient for the shifted eight-term square

## Protocol before testing the range · December 21, 2026

The [integrated tiled kernel](gfn_discovery_shift_slice.md) uses two
comparisons and conditional shifts for each of 16 inputs and eight
negative outputs of the terminal square. The [constant-four fold](gfn_skip_middle_scout.md)
uses a different field inventory. Try a different *fixed* reciprocal
for every one of the 121 primes in the 5,300-key grid. The largest
q gives \(2^{32}/q=3.502\ldots\), so use 7/2, intentionally
underestimating the reciprocal in the smaller fields, where there
is more signed headroom. Compute
\[
 d(x)=\lfloor(7x/2^{32}+1)/2\rfloor,\quad C(x)=x-qd(x)
\]
by a signed high product, add and arithmetic shift, and one
low multiply-add. Use the equivalent shifted full product as a
second spelling. Compare the original two-sided correction,
constant four, seven halves and a variable near reciprocal
rounded in half units. Try other half integers between 2 and 6
as negative controls. A common half integer passing is preferred
to a field-dependent load.

Use the published shifted-grid proof up to the last forward
split, all 36 unordered terms of each octet including every
diagonal, signed Montgomery finish and both join outputs.
Check the domain needed for the *next* inverse steps, including
all discontinuities, legal floor inputs, differences and shifted
wraps on the last representative. Reject on any insufficient
bound, and distinguish a failed interval from an actual overflow.
Test fused forms of the same expressions on unmodified geometric
and perturbed random small instances, including ties and negative
signed values. Compare the complete middle virtual work with
2,340 instructions on both endpoints and the original layout.
Require a reduction of at least 24 virtual sites, equal memory
traffic, no new local memory, calls or barriers, and independent
arithmetic validation before treating it as a candidate for
native scheduling checks. Count signed high products separately.
No measured speed credit from static work. Single thread at low
priority, no device, new labels, cloud or full-width power tests.

## Additional matched control before changing layer indexing

A previous [native compiler check](gfn_fixed_interval.md#offline-preflight)
on a different grid found that a loop over register pairs survived
compilation. Compare the original, common seven-halves, named
layers alone and named layers plus seven-halves. Reuse the
[fixed-index generator](gfn_direct_sass.py) with direct=False
on the actual tiled source. Require all four depth-four runs and
the final depth-one full split to agree as signed words with the
original across all fields, both directions where used, various
bank positions, extremes, geometric and seeded random cases.
Require the fixed-only terminal to agree exactly and the new
terminal to agree modulo q with independent ordered products.
Introduce root, index and arithmetic errors to check sensitivity.
Compare memory and synchronization sites and record the cost of
any extra high products separately. A source-level change that
produces identical virtual work earns no additional credit.
Native compilation is a follow-up if these checks pass.

## Other half-step mixes before testing

The sparse trace below excludes the old four correction at both
sites together. The signed high replacement adds 24 high products
to the middle. Test different numerators p for the 16 inputs
and u for the eight negative outputs. Examine all 4 through 12,
the nearest even numerator at each q, and a fixed-threshold
single correction with no second jump. Require the same range
proof for all fields. Prefer even numerators of eight where the
correction can be a shift. Try a single threshold near R/7
formed by the top four bits, then five through eight, including
ties. Reject on insufficient interval, and keep the sparse control.
Select at most one further arithmetic arm for compilation if it
gives a simpler operation than a signed high product at either site.

## Native protocol after the two PTX panels

Both Clang endpoints saved 28 virtual sites with 24 more signed
high products. Using a shift on the negative results saved
36 with 16 more signed high products. Test the original, seven
halves alone, fixed indices alone, fixed seven halves and
fixed mixed on the integrated low endpoint. Rebuild the chosen
variant with the high endpoint if it passes. Use the real CUDA
13.0.88 compiler and both native readers from the [original
study](gfn_direct_sass.md#reproduction) on sm_75. Reuse verified
archives. Use one temporary Linux ARM64 core with 1 GiB memory.
Keep the seven kernels, match the other six across arms within
each endpoint, require zero stack, spills and local storage
and room for three middle blocks. Check the shift and named
layers separately, verifying every loop and the signed-word
trace. Compare visits, encoded issue distances, dependency wait
sites, wide multiplies and memory accesses. For a clear choice,
require fewer visits and smaller summed encoded distance than
the original with the same or fewer memory operations and
waits. Prefer a Pareto improvement against fixed indices alone.
Report disagreements without converting static counts to time.
Use the fully priced alternative grid only for timing thresholds.

## Range proof and finite census

Put \(R=2^{32}\), \(H=\lfloor R/7\rfloor\), and \(s=q/R\).
The [prior shifted proof](gfn_aligned_octet_shift.md#reachable-range-proof)
gives input magnitude \(\theta q\), where \(\theta=3/2\)
if \(s\ge1/5\) and \(15/8\) otherwise. Call the two cases
strong and weak. The next inverse step requires the sibling
sum and difference to fit signed 32 bits and stay within
\(9q/4\) and \(21q/8\), respectively. The signed high product
returns \(\lfloor 7x/R\rfloor\), so adding one and taking
the arithmetic right shift by one returns d exactly, even
for negative inputs. Low arithmetic uses unsigned words.
For \(|x|<3R/7\) the correction just subtracts q times
the sign if and only if \(|x|>H\). This includes every
input since \(7q<2R\). For any such input interval of
radius b a sufficient output bound is
\(\max(H,b-q)\), since \(q\le2H+1\).

Here and below the continuous inequalities certify the
range throughout \(663224321\le q\le1226309633\).
The field and root identities use the 121 actual primes
congruent to one modulo \(2^{19}\). In particular
\(q(2-q)=1-(q-1)^2\equiv1\bmod R\).

Write X for the corrected input bound, Z for the rounded
wrap product bound and B for the raw output bound after the
signed Montgomery correction. The root quotient error is
at most one half. Row k has k+1 unwrapped terms and 7−k
wrapped terms, counting both orders. Each partial sum is
bounded by the corresponding sum of absolute values. Use
\[
 X=\max(H,(\theta-1)q),\quad Z\le q/2+Xq/(2R),\qquad
 P=\max(8X^2,X^2+7XZ),\qquad B\le q/2+P/R .
\]
For strong fields \(X\le R/7,\ Z\le4q/7\), whence
\[
 B/R\le s/2+\max(8/49,1/49+4s/7)\le16/49,\quad
 B/q\le1/2+40/49 .
\]
For weak fields \(Z<X,\ X\le .175R\), giving
\[
 B/q\le 1/2+\max(8R/(49q),49q/(8R))\le1.725,\quad
 B/R\le.345 .
\]
Thus \(P/R^2\le\max(9/49,8(.175)^2)<1/2\).
Every doubled input and both raw outputs fit signed words.

**Uniform correction.** All raw magnitudes are below \(3R/7\).
For the negative sibling use \(Y=\max(H,B-q)\). In strong
fields \(Y\le R/7\), so \((B+Y)/R\le23/49\) and
\((B+Y)/q\le1/2+75/49<9/4\). In weak fields with
\(7q/8\le H\), use \(B\le q/2+8R/49\) and \(Y\le R/7\).
This gives \((B+Y)/R\le19/49\) and
\((B+Y)/q\le1/2+15R/(49\cdot663224321)<21/8\).
Otherwise \(Y\le\max(H,.725q)\), whence
\((B+Y)/R\le.49\) and \((B+Y)/q\le2.6<21/8\).

**Mixed correction.** Replace only the eight negative output
quotients by \(\lfloor(z+T)/2^{30}\rfloor\), with \(T=R/8\).
Both signs satisfy \(|z|<3T\), so the bias addition fits and
the quotient is \([z\ge T]-[z<-T]\). This sends the two
ties to one and zero. Now \(Y\le\max(T,q-T,B-q)\).
For strong fields \(Y/R\le9/56,\ Y/q\le5/8\), leaving
\((B+Y)/R<.488,\ (B+Y)/q<9/4\). For weak fields
\(Y/R\le.145,\ Y/q<.81\), leaving \((B+Y)/R\le.49\)
and \((B+Y)/q<2.535\). Both continuations restore the
biased inverse invariant.

The [integer census](gfn_discovery_middle_seven.py) visits the
two ends of every constant-quotient piece. The failed-field
counts at common numerators 4 through 12 are 121, 121, 108,
0, 15, 39, 49, 63, 81. The field-dependent nearest half
passes, while the nearest integer fails in 15 fields. Among
all 81 ordered input/output pairs, only (7,7) and (7,8)
pass. For a single symmetric jump at the first integer
of magnitude \(aR/2^b\), widths 4 and 5 have no success.
The feasible numerators are 9 at six bits, 17–19 at seven
and 34–38 at eight.

| Quantity | Largest integer bound | q attaining it |
|---|---:|---:|
| X | 744,095,744 | 850,395,137 |
| Z | 700,748,361 | 1,226,309,633 |
| P | 4,429,427,809,911,308,288 | 850,395,137 |
| B | 1,456,504,096 | 850,395,137 |
| Uniform Y | 613,566,756 | 1,226,309,633 |
| Uniform join | 2,070,070,852 | 850,395,137 |
| Mixed Y | 689,438,721 | 1,226,309,633 |
| Mixed join | 2,090,994,291 | 1,226,309,633 |

The largest normalized joins are 2.482415094 and 2.425476071.
The mixed bias addition reaches at most 1,993,375,008.

## Sparse overflow and generated replay

The [UBSan replay](gfn_discovery_middle_seven.cpp) places
\(755470519-q\) in positions 0–7 and 316,968,819 in positions
8–15 at \(q=1226309633\), with zeros elsewhere. Use a column
block for the first sixteen positions and reuse the result of
one empty block for all other columns. Read physical row zero
and apply the generated transforms and tile permutations up
to slot one. The last split gives eight copies each of
536,871,053 and −252,239,648. This is a signed field input.
No assertion about the frequency of such a vector in an actual
exponentiation is needed.

With four as the reciprocal on both sides the first value
folds to −689,438,580. Row seven has no wrapped products.
The two raw results are 1,488,892,343 and 560,298,481.
Folding the latter gives −666,011,152. Their required
difference **2,154,903,495** exceeds the signed maximum by
7,419,848. The control evaluates this difference in 64 bits.
The mixed version has first raw value 262,582,710 and
difference 928,593,862. The independent prime-researcher
used a scalar forward recurrence and an independently
inverted Montgomery denominator and recovered both results.

For each of 121 fields use 32 starts and vectors including
signed endpoints, transition neighbors, geometric and
perturbed geometric vectors, and deterministic random words.
Check the natural and reciprocal roots by reversing the
17 slot bits, all 495,616 ordered products against the
two triangular squares and the joined results modulo q
with the scale \(R^{-1}\). The two depth-four runs in
both directions and the final full split matched 309,760
signed words against the old loops. A wrong root, a
missing normalization and a swapped register pair were
each detected at least ten times per field. The named
layers preserve every pair because the old mirror index is
\((2\cdot2^{\rm depth}+1-\mathrm{group})\mathrm{Base}-1-\mathrm{start}\),
and its masks and depth order agree with column_pair.
The deepest split uses a full fold even though depth is zero.

## Virtual work

Clang 22 compiled all seven integrated kernels together at
both endpoints. The other six opcode histograms, middle
loads, stores, shuffles and barriers agree. No local memory
or calls appeared. The original middle has 2,340 virtual
instructions with 152 signed high products. Seven halves
has 2,312 with 176. The wide spelling and explicit threshold
have 2,336 each, the offset test 2,337. Named indices
alone leave the Clang counts equal. The mixed version has
**2,304 with 168**, a 1.53846% reduction in instruction
count in this one kernel. Timed pilots, host and PTX work
used 36.26 M4 CPU / 44.41 summed elapsed seconds, peak
174,358,528 bytes. Independent checks used .30 CPU /
.40 elapsed seconds, peak 18,251,776 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_middle_seven.py --ptx
~~~

## Padded rows before the second native panel

The five low-endpoint builds passed. The mixed arm saves
47 visits and 24 encoded distance units relative to the named
layers alone, but has one additional wait site. A previous
[placement](gfn_ring_alternative.py) used a pad vector per row
on a different grid. Test that same middle-only change on the
three named-index arms. Keep tiled global input and output.
Require all four generated exchanges to agree at every
position, a one-register fault to be detected, and preserve
three-block capacity at 17 KiB shared. Compare with both the
unmodified and fixed-only seven-kernel builds. Prefer a cheaper
arm on visits, encoded distance **and** waits. Rebuild that arm,
the original and the strongest simpler competitor at the high
endpoint. Require identical middle code including scheduling
within an arm across endpoints.

## Matched timing threshold before the joint calculation

Use the [original V archives](gfn_discovery_direct_native.md#native-path-reconstruction)
for both reference middles and the integrated trial for both
endpoints. Check their decoded instructions and control fields.
For the selected padded mixed arm and the two simpler controls
test all common nonnegative prices on visits, encoded distance
and waits. Charge the sum of the boundary peaks and the middle
work, with 40 SMs and 16 warps per boundary half, 45,056 warps
per middle. Count the middle only on internal steps. Test
half, equal and double relative middle weight. Use the
[full late fee and protected bridge](gfn_discovery_dot.md#instruction-and-cost-comparisons)
and all retry, proof and replay charges. Compute how much of
the old elapsed rate must follow the combined proxy to tie the
two campaign budgets. Record the worst denominator ray and
include the extra 0.660279 microseconds per new grid wait.
Apply no speed credit. Independently check the selected
transform at full length on the two extreme fields and the
largest input-bound field with geometric coefficients, three
perturbations, signed representatives and damaged scale and root.

## Alternating placements before solving the price game

The padded mixed version wins on encoded distance and visits.
The unpadded mixed version has four fewer wait sites. They have
identical arithmetic, so a predetermined fraction of whole
middle launches can use the padded layout without moving data
between representations. Before retuning, minimize the worst
static ratio over that fraction. Try each of the three relative
prices and also require a single fraction to cover the full
continuous interval from one half to two. Keep all denominator
rays, endpoints and multipliers. Compare the exact optimum
with deterministic schedules of periods up to 32. Reject a
claim of benefit across this uncertainty if the best pure
choice ties or wins. Charge zero extra code-cache or selection
cost in this favorable test and infer no device timing.

## Native results and independent controls

The [native reader](gfn_discovery_middle_native.py) verified the
seven-kernel builds against both disassemblers, matched the
instruction bytes to each cubin and reconstructed the paths
through EXIT. The six other kernels agree within each endpoint,
including decoded operands and scheduling fields. The four
repeated middle arms match across endpoints including every
control word. The first two low builds have four back edges.
All other middles have none. Each warp visits two block barriers.
Registers are per thread. Distance sums the encoded spacings
of individual visits. Wait counts nonempty dependency masks.

| Low endpoint middle | Registers | Visits | Distance | Wait | Wide | Signed high |
|---|---:|---:|---:|---:|---:|---:|
| Original | 80 | 2,565 | 4,556 | 66 | 81 | 168 |
| Seven halves | 80 | 2,510 | 4,515 | 64 | 81 | 192 |
| Fixed original | 80 | 1,982 | 3,752 | 57 | 81 | 171 |
| Fixed seven halves | 80 | 1,947 | 3,813 | 59 | 81 | 195 |
| Fixed mixed | 80 | 1,935 | 3,728 | 58 | 81 | 187 |
| Padded fixed original | 79 | 1,797 | 3,472 | 63 | 84 | 171 |
| Padded fixed seven halves | 79 | 1,769 | 3,480 | 64 | 84 | 195 |
| Padded fixed mixed | 72 | 1,764 | 3,449 | 62 | 84 | 187 |

All twelve builds had zero local, stack and spill bytes.
Each middle uses 20 scalar and 60 double-word global loads,
16 scalar global stores, 32 scalar and eight vector shared
loads, and the same shared stores. Unpadded versions also
issue one uniform constant load. Static shared allocation rises
from 16 to 17 KiB, allowing three 256-thread blocks on a T4
in either case. The 72-register allocation would consume
55,296 registers for three blocks. This is a capacity check.

The padded mixed middle reduces visits by **31.22807%**,
distance by **24.29763%** and waits by **6.06061%** versus
the original. Compare within the padded versions to isolate
the mixed correction. It saves 33 of 1,797 visits, 23 of
3,472 distance units and one of 63 waits. It adds 16 signed
high products. The unpadded mixed version beats the original
on all three metrics but incurs one more wait than fixed
indices alone.

An independent reader matched the 128-bit words from the
ELF sections and reconstructed predicate effects. In the
original the four loop intervals have inclusive instruction
indices 86–191, 496–607, 1647–1754 and 1996–2097. Each
needs two trips, with 17 then 16 enabled guards including
the branch. Two other guards follow the parity of row_start,
uniform over all 512 rows. Treating disabled visits as free
leaves original averages 2,176 / 4,079 / 59. Subtract one
visit and two distance units from each fixed arm in this
comparison. Padded mixed still leads on visits and distance,
but its 62 waits exceed 59. The unpadded mixed arm has 58.
The choice depends on how the device schedules these paths.

All 16,384 exchange positions matched in the four padded
transposes. Corrupting one live register changed one result
per exchange. For the full-length replay, compact away only
the ten other field slices of each tile. The offsets change
by the exact field stride factor eleven. Preserve the actual
32-word pitch, both column phases, all middle masks and the
four exchanges for each of the two mixed placements.
On the three fields 663,224,321,
850,395,137 and 1,226,309,633 the [geometric convolution
oracle](gfn_aligned_octet_shift.py) matched **6,291,456**
outputs per placement. Multiplying the scale by four changed every value.
Damaging one terminal root changed 1,835,008 outputs per field.

## Joint cost and choice of placement

Use the V middle actually dispatched by [ring_slice](gfn_ring_segment.cuh).
Both historical builds give 2,582 / 4,546 / 77. For a
nonnegative price vector x let \(P(x)\) denote the accumulated
boundary peak in one of the two schedules and m the middle
triple. The [joint reader](gfn_discovery_middle_price.py)
charges an internal step at
\[
             P(x)+r\frac{45056}{40\cdot16}\,(m\cdot x).
\]
The relative weight r allows different utilization in the
two stages. Re-evaluate the 213 placement masks of V on each
of the twelve [denominator rays](gfn_discovery_direct_native.md#common-price-bound)
at each multiplier. The numerator is convex on each cone
and the denominator for each fixed placement is linear,
so an upper bound on their ratio at each ray extends across
the cone. Check both endpoints. An independent computation
uses the [four-case certificate](gfn_discovery_direct_native.md#independent-four-case-certificate)
in sixteenths of a unit. Its componentwise lower reference
is (3419840,6932032,157440) and the trial upper vector is
(2746784,5771276,134363). For each pure price the corresponding
component is achieved, allowing the worst multiplier and
endpoint to differ across prices. Adding \(16r(70.4)m\)
to each vector gives the same exact extreme ratios.

At r=1 the smallest reductions across all those prices are
9.537258% for the integrated original, **17.275469%** for
unpadded mixed, 15.909471% for padded original and
**16.370783%** for padded mixed. Distance alone binds for
unpadded mixed and waits alone bind for padded mixed.
This comparison includes both the boundary and the middle.
Adding the earlier boundary or fixed-index saving again
would count some instructions twice.

For a prescribed padded fraction f, each price ray gives an
affine ratio in f. Minimize their upper envelope at its
endpoints and all pairwise intersections. Check every fraction
of denominator at most 32 as a short-period control.

| r | Optimal padded fraction | Minimum saving at optimum | Best short period | Minimum saving there |
|---|---:|---:|---:|---:|
| 1/2 | 0 | 16.821077% | 0 | 16.821077% |
| 1 | 3604186151/17062436864 | 17.826252% | 4/19 | 17.824404% |
| 2 | 53706067397/141693820928 | 18.876892% | 11/29 | 18.876126% |

For fixed f the ratio on a given ray is linear-fractional
in r with positive denominator. Its maximum over the entire
interval is at an endpoint. The half-weight wait price
rises strictly with f, and f=0 already has a smaller worst
ratio at r=2. Thus **pure unpadded mixed** minimizes the
worst ratio over the uncertain interval. Its ratio is
\(835143/1004032\). A single short period has no robust
advantage under these assumptions. These reductions apply
to the static proxy. Disabled sites, overlap, dynamic
launches and clock rates require device measurements.

### Exact solution for all positive relative weights

An independent derivation reduces the price game to two
constraints. Write \(k=45056r/40\), L and U for the
sixteenth-unit vectors above, and \(m_0=(2582,4546,77)\).
Each component of the worst ratio is
\((U_i+k m_i)/(L_i+k m_{0,i})\). Every component decreases
strictly with k since \(m_i L_i<U_i m_{0,i}\) at both
ends of the placement mix. After clearing positive
denominators the coefficients of distance minus visits
are positive at both ends, so visits never bind. Distance
falls with the padded fraction f, waits rise. The sign of
distance minus waits is the sign of \((1-f)P_0+fP_1\)
where
\[
 P_0=-22778922176+18452518k+23388k^2,\quad
 P_1=-22778922176-53201370k-16279k^2.
\]
Consequently \(f=\max(0,P_0/(P_0-P_1))\). The transition
is at \(r=0.59333184967457639\) rounded. For any closed
positive interval take r at the left endpoint. The exact
formula agrees with the intersection enumeration. The
periodic comparison uses long-run fractions within each
priced class, carrying the cycle across short slices.

## Timing required at matched odds

The [alternative inventory](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
has 4,301,440 distinct survivors through 32 bits, with mean
floor 1,632,829.50 at 81.773 bits under the conditional
lift model. Use 1,600,003 / 1,616,167 primaries with
3,187,191 / 3,219,313 retry starts for modeled scores
.5000883668069 / .5000887236915. Keep the [protected
prices](gfn_discovery_direct_budget.md) and remove the
earlier gross arithmetic credit entirely. Include both
screens at full price, the 1.05 retry premium, initial and
repeat fees, proved terminal work, 164 independent checks,
audit, setup, imports, protected exports and redraws,
forced exits, traffic, twelve extra common grid waits and
.660279 microseconds extra on each of 141 new waits.
No credit on the last middle of each slice.

With zero gross arithmetic improvement this costs
120,049.236161 / 121,234.032598 T4-years. Each internal
microsecond saved reduces it by 16.465896880 / 16.632240706
years. To tie the stricter [matched prices](gfn_skip_weave.md#campaign-sensitivity)
112,524.879600 / 113,642.206628 requires a gross cut of
**456.966093 / 456.452387 microseconds**. Take a fraction
of the archived 4,999.562 microsecond step to follow the
joint proxy and give the remainder zero gross benefit.
At r=1 the needed shares are **52.908100% / 52.848623%**
for unpadded mixed and 55.831919% / 55.769155% for padded
mixed. Over the uncertain interval the unpadded shares rise
to **54.337319% / 54.276235%**. This is a threshold test.
A complete measured slice would already include its internal
traffic, waits and exits. Replace each absorbed fee once.

The next timing comparison should use the unpadded mixed arm
and the padded mixed challenger on identical inputs and boundary
schedules with external proof and replay charged separately.
There are no measured T4 savings, new labels or qualifying
discoveries. Continue to use the [bounded-retry baseline](gfn_wave_grant_limit.md#result)
of 112,535.807783 / 113,653.136004 T4-years.

## Native reproduction

Use the pinned offline Python prefix above and run
gfn_discovery_middle_seven.py --dense for the three
actual-length checks. Follow the [ARM64 CUDA build](gfn_direct_sass.md#reproduction)
and regenerate the [two V references](gfn_discovery_direct_native.md#reproduction).
With empty low and high output paths, use these arguments
to Python on the host to stage the source trees.

~~~text
gfn_discovery_middle_native.py stage /var/tmp/middle/low
gfn_discovery_middle_native.py stage /var/tmp/middle/high --point high
~~~

In the guest put the two staged trees at the indicated
paths. Include gfn_direct_sass.py, gfn_discovery_direct_native.py
and gfn_discovery_middle_native.py. Use these commands.

~~~sh
nice -n 19 python3 -B gfn_discovery_middle_native.py build /var/tmp/middle/low
nice -n 19 python3 -B gfn_discovery_middle_native.py build /var/tmp/middle/high --point high
~~~

Transfer the results to the host and use the pinned Python
prefix with the following arguments. This audits the source
and binary pins, both endpoint pairs, all paths and pricing.

~~~text
gfn_discovery_middle_price.py /var/tmp/middle /var/tmp/ref
~~~

Here the build paths were /private/tmp/gfn-middle.bnzvdVdB
and /private/tmp/gfn-seven.F3FWAWlG/reference. The
additional host probes, geometric checks, staging, audits
and pricing used 22.61 M4 CPU / 25.54 summed elapsed seconds,
peak 181,895,168 bytes. The independent native check took
.36 CPU / .43 elapsed seconds at peak 32,309,248 bytes.
The independent price and placement checks took .11 CPU /
.16 elapsed seconds at peak 18,415,616 bytes.
The one-core guest used 21.80 CPU / 22.33 wall seconds
for twelve builds at peak 259,340 KiB and 2.61 CPU / 2.76
wall for extraction. Boot and compiler installation were
additional. The guest was shut down and removed.
