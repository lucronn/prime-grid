# Three shears on the bridge and six coefficients for the center

## Protocol before GPU timing · December 20, 2026

Keep the [confirmed three-product rows](prime_norm_window_wheel_quarticturn.md),
carry, full-width digit states, two fields and proof schedule.
Change the coefficients on the outer transposes and the correction
between the two inner transforms. The [FFT16 trial](prime_norm_window_wheel_quarticsixteen.md)
lost despite saving 4,724,736 products. Here the lane assignments,
block barriers and transform order stay fixed.

Over one dependent square the [bridge](prime_norm_window_wheel_quarticouter.cuh)
uses \(2\cdot2\cdot12\cdot512^2=12,582,912\) complex
multipliers. The [diagonal](prime_norm_window_wheel_quarticinner.cuh) uses
\(2\cdot4\cdot769\cdot512=3,149,824\), including duplicate
rows. Each saves one scalar product for a total of **15,732,736**
or 94,396,416 short multiply-adds with the current field reduction.
Each adds one binary modular addition or subtraction. Counting
unary negations separately, the inverse bridge also avoids the
original conjugation of its multiplier. The three shears
are serial within each of the eight independent positions per thread.
The diagonal products remain parallel. Tables use 4,194,304 and
4,724,736 bytes per field, compared to 4,194,304 and 12,582,912
in the original allocations. Both sets are resident during comparison.

Logical coefficient loads from these two stages fall from 240.0625
to 228.046875 MiB per square. The bridge stays at 192 MiB, the
diagonal drops from 48.0625 to 36.046875. Independent three-word
tables would use 360.09375 MiB. Caches and device scheduling determine
actual traffic. At the long turn trial's time saved per eliminated
product, the potential gain here would be .1791 ms or about 1.53%.
Scaling the three diagnostic stages directly by their short-product
counts gives .4946 ms. These are hypotheses awaiting measurement.

Use one supervised T4 per attempt, watchdog and the 150-second
work window. Compare turn and triple on 16 ABBA lead-order pairs of
16 dependent steps for a = 83,052,291, t = 1 and v = −72. Require
all six GMP endpoint hashes, full digit and top trit agreement for
every timed and diagnostic state, identical replay counts, a forced
recovery on the variant and eight timed replay controls. Keep all
pairs. Require faster pooled time, median pair ratio below one and
faster pooled times on both halves and both lead groups. Only on
passing, repeat with the same gates on the second input at
a = 83,048,220, t = −1, v = 1 for 96 mixed-scale steps. Report
registers, spills, clock sensitivity and separate stage diagnostics.
A stage change alone earns zero credit.

For two successful inputs, price each arm at its slower pooled
time. Include maximum build and setup, prior general-field prices,
handoff, corrections, reserve, proof and independent replay. Use
the same three opening score floors, fixed first two depths and
reoptimized whole and quarter grids. Also transfer the smaller
absolute saving to the prior turn price. For both matched winners
check physical scan intervals using fresh samples excluding the
previous panels. Use seeds 20261225771 and 20261226771, 16 primes
per cutoff and three alternating visits. Retain the 10 µs plus
1.6 ns per phase budget, record every overrun and reprice under
observed maxima plus setup.

## Bridge identity

Let \(c+id=\Omega^{nu}\) for \(0\le n,u<512\). Each
field has odd prime order p before adjoining i. The root
\(\Omega\) has order \(2^{18}\), with \(\Omega^{2^{16}}=i\)
and \(2^{18}\mid(p+1)\). Thus its p-th power is both its
conjugate and its inverse, giving norm one. The only exponent
in this range giving
\(-1\) is \(2^{17}\). Both factors would have to be powers
of two at most \(2^8\), so this never occurs. The [setup](prime_norm_window_wheel_quarticdevice.cu)
obtains all \(t=d/(1+c)\) by prefix products and one field
inverse. It rejects zero denominators. Store only \(t,d\).
Compute
\[
 X=x-ty,\qquad Y=y+dX,\qquad (X-tY,Y).
\]
Since \(1-td=c\) and \(t(1+c)=d\), expansion gives
\((cx-dy,dx+cy)\). Reverse all three signs for the conjugate.

### Why three serial steps arise with a two-word table

Consider a fixed linear circuit on two field inputs. Allow
arbitrary fixed linear data maps and bypasses. Each variable
multiplication uses one of two supplied words directly. Both
words may depend arbitrarily on the rotation. Any coefficient
formed by combining these two words falls outside this model.
For the bridge row \(n=1\) there are 512 distinct rotations.

With three coefficient multiplications at depth at most two,
a word used just once must enter at a source or sink of the
multiplication dependency graph. For a source, choose a fixed
nonzero input annihilating its input linear form. For a sink,
choose a fixed nonzero output functional annihilating the
vector through which its value reaches the output. Each case
removes the once-used word. It leaves an image of a fixed
vector under the rotation or its transpose. This vector image
distinguishes the rotations since multiplication by a nonzero
Gaussian element is invertible.

Each component of this image is a polynomial of degree at
most two in the remaining word. Hence there are 512 distinct
values of that word and a polynomial of degree at most four
for the squared norm. The norm is constant on all 512, so
it is constant identically. The leading vector coefficient
of any nonconstant image would have nonzero squared norm
since \(-1\) is a nonsquare. This contradicts constancy.
With one word the same reasoning allows degree three and
norm degree six. Therefore this two-word circuit requires
depth three with three multiplications. The shears attain
it. A further alternative is to compute a third coefficient
online, paying extra modular additions for parallel products.

## Six-word diagonal

For each thread the four visits at \(x=t+128j\) have
\(C_j=c_j+i d_j=(1+i^j q)/4\). Put \(S_j=c_j+d_j\).
Then \(S_{j+1}=c_j-d_j\) with indices modulo four and
\(d_{j+2}=-d_j\). Store \(d_0,d_1,S_0,S_1,S_2,S_3\)
in three aligned streams of 128 pairs per group. To multiply
\(X+iY=(L-\overline R)^2\) by \(C_j\), form
\[
 D=d_j(X+Y),\qquad (S_jX-D,\ S_{j+1}Y+D).
\]
For visits two and three, reverse both output signs on D and
use the same stored imaginary parts. The result and its conjugate
feed the same two square corrections as before.

Six words are minimal in the following restricted model. Each of
four independent Gaussian products uses three parallel scalar
multiplications, each by a single tabulated coefficient, with fixed
linear input and output maps and no other path from input to output.
The wiring of coefficient slots to the twelve multiplications
is fixed across q.
Write \(q=a+ib\) and require the maps to work uniformly on the
unit circle. The functions \(1,a,b\) are independent on any three
distinct circle points, since a line contains at most two.

Each multiplication contributes a fixed rank-one matrix times
its coefficient. The three matrices must be independent since
their span must contain the complex multiplication plane and
every nonzero member of that plane has rank two for these
\(p\equiv3\bmod4\). Thus each coefficient is a linear combination
of \(c_j,d_j\). No two coefficients within a visit can be proportional.
Otherwise two combined matrices would have to span the entire
plane and one of them would still be rank one. In coordinates
\(A+Ba+Cb\), the four spans are respectively \(A=B\),
\(A=-C\), \(A=-B\), \(A=C\). No three have a common nonzero
element. Each stored scalar can serve at most two of twelve uses,
so the displayed layout attains the bound. This allows arbitrary
constant sign choices. Coupled products and serial shears are
outside this model.

## Independent checks

The [ordinary residue oracle](prime_norm_window_wheel_quarticturncheck.cpp) derived
the phases from each generator in four fields. All 2,097,152
bridge multiplications and 3,149,824 center outputs matched.
The center reference expanded even and odd components directly.
Changing one tangent caused eight errors across both directions
and four fields. Perturbing the second shared imaginary component
changed all 16 affected outputs and preserved the other 16.
The prior 339,456 row products passed as well. The final Clang
UBSan run including both builds used 3.61 CPU seconds, 4.03
elapsed and 177,176,576 bytes peak. Use the [turn checks](prime_norm_window_wheel_quarticturn.md)
with the additional compiler flag `-DQUARTIC_TRIPLE`.

The two configurations passed offline syntax checks. In the short
LLVM PTX, both fields reduced mad.wide.u32 counts from 516 to 468
on each outer direction and 888 to 864 on the center. The respective
block barrier counts were five and ten on both arms. The center
removed one vector load per thread. Neither arm had local-memory
instructions in this intermediate output. The host checks cover
the modified primitives, with full-device correctness tested separately.

## Product minimum for the complete pair

After absorbing right conjugation into the input and output
maps, the center computes
\[
 (L^2-C(L-R)^2,\ R^2-C(L-R)^2).
\]
Three Gaussian squares at two scalar products each and a
three-product rotation attain **nine products per pair**.
The lower bound below concerns one pair with four independent
input coordinates, a fixed homogeneous circuit and at least
512 distinct phases on the norm-one circle. It allows any
fixed base-field linear maps within a degree for free. Each
scalar multiplication by a phase-dependent coefficient counts
once. A scalar product of two data-dependent linear forms also
counts once. Parameters may be tabulated arbitrarily.

At least four data products are needed by output independence,
and at least three parameter products by the circle argument.
Thus an eight-product circuit would have either four data
products and up to four scalings, or five data products and
three scalings. The following derivations exhaust these
possibilities.

- The [four-product and input scaling cases](prime_norm_window_wheel_quarticshearspre.md)
  use the rank of projections, the two output square planes,
  and the Schur complements of five normalized products.
- The [output scaling cases](prime_norm_window_wheel_quarticshearspost.md)
  use restrictions to fixed subspaces and interpolation
  before counting the rank-two forms that could span a circuit.

The arguments underwent separate mathematical reviews. A sign
convention in the one-input-scaling proof was corrected by
defining u as the negative of a coefficient. The claim is a
circuit bound under the hypotheses above. It leaves room for
shared work across frequencies, changed representations,
phase-specific wiring and faster schedules at the same count.

The [finite-field check](prime_norm_window_wheel_quarticshears.py) evaluated the
nine-product formula at 512 distinct phases over the extension
of the field with p=8191. For p=7 and 11 it used elimination
on 41,140 projection matrices and checked the split condition
by projective zeros. There were 416 ordinary rank-two projections
and 208 split rank-two reflected projections. All split
reflected mixed coefficients lay on the predicted single line
for each phase. A sign reversal failed 832 classifications.
These controls test the arithmetic identities used by the
proof. They used .30 CPU seconds, .32 elapsed and peak
12,484,608 bytes on one low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 /usr/bin/python3 -B prime_norm_window_wheel_quarticshears.py
~~~

## Device availability and next measurement

Seven supervised requests returned Service Unavailable. Each
attempt completed its own late-assignment reconciliation and
closed with zero assigned devices, zero balance and zero rate.
The budget histories total approximately 450.047 elapsed seconds
including reconciliation, .165017 CU estimated on elapsed time
and zero metered. All seven lacked an endpoint and CUDA report.
The seventh request accounted for 64.286808 s and .02357183
estimated CU. The last release check showed zero devices.

~~~text
dcc98fd773394d0481bc32a443b2f4d5
c2ca372936e84ac792075e7a86b3dcb9
f38b30134ee743b2bf3849c9cce883c3
c1dc8d5895a84193a2cd634a36ed1805
c55fda66699a4c2da6e61749a97922d7
f77b227557904d3fbcf811d84826771b
07c4320771a74aa6a0dbd3e72f371933
~~~

The measured speed of this change remains open. The earlier
turn and FFT16 receipts still passed verification. Retain the
[turn estimate](prime_norm_window_wheel_quarticturn.md) of 269,031.04 conditional
years at .500091001 on one T4 with one M4 thread. At the next
allocation, run the short comparison first. If the bridge
loses in diagnostics despite a center win, isolate the center
on the original bridge before investing in more serial shear
variants. The controller generates and checks both packages
offline with

~~~sh
python -B prime_norm_window_wheel_quartict4.py --triple
python -B prime_norm_window_wheel_quartict4.py --triple-chain
~~~

## Combined trial and decision · December 20, 2026

The eighth request succeeded. The paired means for the 16-step
input were 11.414313257 and 11.421002567 ms/square. Both arms
passed all six GMP hashes, all state checks, the forced recovery
and all eight timed replay checks. The combined change **lost**
.058605% with 5/16 faster pairs. Its paired median loss was
.06143%, halves .06536% and .05187%, lead groups .06291%
and .05430%. The mean SM clocks were 1296.56 and 1309.22 MHz.
Weighting by the mean SM samples gave a loss of 1.03317%.
In eight pairs with lower clocks it lost .10756%. Memory was
5000 MHz. Reject the combined variant under the original rule.

| Diagnostic ms | Turn | Both changes |
|---|---:|---:|
| Forward | 1.946580 | 1.918304 |
| Center | 3.284654 | 3.420862 |
| Inverse | 2.152988 | 2.058066 |

The outer stages saved .123198 ms in total. The center lost
.136208 ms. Forward, inverse and center used 88/76/112 versus
96/76/128 registers. The latter center reported 32 bytes of local
memory. The compiler logged two 28-byte spill store/load pairs.
Mean extra forced replay cost was 40.39818 ms.

Receipt eeaf9cb26b754c3ea37653da52116d38, report SHA-256
f33ae94f176d1747126e2867e62071201c904b3f68617a5a9bae35dcb2e8de90.
Build 20.490 s, setup 1.125343 s, trial 15.792 s. Release after
63.545958 s, nine meter checks, .023300 estimated CU, zero
metered, zero assignments and zero rate. Offline verification
passed again after adding the bridge comparison.

## Isolate the bridge · protocol before timing

Reverse the original planned isolation because the measured
regression was in the center. Keep both arms on the original
quarter-turn center, including its four-product correction,
and vary only the outer rotations. This eliminates 12,582,912
scalar products per square with the original two-word loads.
The observed diagnostic changes motivate testing a roughly 1%
full-square gain. Credit only the paired full-square results.

Use the same two inputs, launch budgets, 16 balanced pairs,
full states, six hashes, forced and timed recovery checks, and
all five timing gates in the original protocol. Only follow a
short win with the long comparison. For two passes apply the
same matched schedule and fresh CPU checks above with the
original quarter turn as control. The offline packages passed
for both modes. The flag is --bridge or --bridge-chain.

### Short bridge measurement

Receipt 0bbb9b62402f4faeaa2fa84d545a5aae, report SHA-256
e33f987838cbd762696ea9363066a4ca8200218eddec502e2e86d119ee678c2b.
All six hashes, full states and recovery controls passed.
Mean time fell from 11.603340924 to 11.456483662 ms/square,
**1.265646% faster**, winning 16/16. The paired median saved
1.18113%, halves 1.36202% and 1.16956%, lead groups 1.18359%
and 1.34773%. Omitting the first pair gives 1.27176%.

Forward time changed from 1.990276 to 1.959480 ms, center
3.377826 to 3.389904 ms and inverse 2.213774 to 2.093548 ms
in the untimed-stage diagnostic run. Registers were
88/76/112 on turn and 96/76/112 with the bridge, no spills.
The forced replay increment averaged 40.558512 ms.
Build 17.847 s, setup 1.120860 s, trial 10.849 s,
49.41293 s through release including 11 meter checks,
.018118 estimated CU and zero metered. The account was idle.

The sampled clocks complicate attribution. Mean SM samples
were 1210.3125 and 1230.46875 MHz. Weighting elapsed time by
the two-sample mean gave a .37880% **loss**. Using the starting
clock alone gives a 2.99051% loss and the ending clock alone
a 2.56860% saving. No pair matched both samples exactly.
The four lower-mean-clock bridge pairs still saved 1.09631%.
The sole equal-mean pair saved 2.52941%. An independent
review reproduced these results and checked that the compiler
listed just the original turn center for each field in this
comparison. The original wall-clock gates passed.

### Long bridge confirmation

Receipt 31bee413b97b4446bfe9731594cf1bf9, report SHA-256
f47488dad4654ac26a3d74fe7bb511d382cc8edf6150da1d6a24b9d96ef3ec8d.
The 100,000,022-digit input passed all six GMP hashes, every
timed and diagnostic state comparison, forced recovery and
eight recovery controls. Both arms recorded zero timed
recoveries. The two inputs together still cover only 110
distinct transitions. Across the two allocations each arm
ran 1,792 timed squares including repeats.

All 16 long pairs favored the bridge, giving **32/32** over
both inputs. For the long input the mean was 11.528455814
versus 11.396539370 ms/square, a **1.144268%** saving.
The median paired reduction was 1.140918%, halves 1.069931%
and 1.217839%, lead groups 1.070255% and 1.218242%. Removing
the first pair leaves a raw 1.15383% saving. Mean sampled SM
clocks were 1270.78125 and 1268.90625 MHz. The two-sample
clock-weighted saving was 1.294193%. Weighting by starting
samples gave .187854% and by ending samples 2.534921%.
The nine lower-mean-clock pairs saved 1.187029%. Eight pairs
within 15 MHz saved 1.09631%. These are endpoint clock samples,
not an integral of frequency throughout each kernel.

| Long diagnostic ms | Turn | Bridge |
|---|---:|---:|
| Forward | 1.991644 | 1.963294 |
| Center | 3.391322 | 3.413147 |
| Inverse | 2.216130 | 2.084953 |

The same register counts persisted, with zero spills and
compiler warnings. The mean replay increment was 37.655313 ms.
Build 18.156 s, setup 1.119821 s, trial 45.500 s and 73.839199 s
through release with 21 meter checks. Estimated .027074 CU,
zero metered. The independent verification and the account read
passed, with zero assigned devices and zero rate. Both bridge
receipts and the combined trial used .068492 CU by elapsed
estimates in total and zero metered. An independent review
recomputed timings and examined the compiler logs on both.

## Equal-odds cost of the outer change

The [price replay](prime_norm_window_wheel_quarticturncost.py) uses the slower rate
of each arm across both tests. Both come from the short input.
Maximum compilation and setup are 36.85648243 and 1.484300 s.
The smaller observed saving of .131916443516 ms is also applied
to the earlier quarter-turn rate in the adjusted sensitivity.
Keep the earlier 633-row population of 9,306,635 TF17 and
8,790,679 TF18 eligible inputs, 40 possible general-field
exceptions, correction, handoff, reserve and independent wider
proof. CPU time uses one concurrent M4 thread and the previously
specified 1.6 ns/position rate. All 28 integer and 3,003 quarter
grids fit. All selected final tests were necessary to clear all
three original floors, checked again with one fewer.

| Timing basis | ms/square | Prior turn depths | Best whole depths | Best quarter depths |
|---|---:|---:|---:|---:|
| Earlier turn | 11.697848241 | 269,031.04 | 269,185.67 | 269,031.04 |
| Matched turn | 11.603340924 | 267,421.72 | 267,013.14 | 266,922.73 |
| Bridge only | 11.456483662 | 265,913.40 | 263,709.41 | **263,653.84** |
| Adjusted bridge | 11.565931797 | 267,037.51 | 266,153.18 | 266,079.87 |

The matched projection saves **3,268.89 years, 1.224659% or
1.012398×**. The 5,377.21-year drop relative to the earlier
269,031.04 estimate includes a faster control allocation.
One extra recovery per 285.245 squares at the larger measured
mean or 291.208 at the measured maximum would consume the
matched saving if charged serially only to the bridge.

The control uses depths 54,55,59.25,60,60,60,61,61 and
2,181,516 tests, with 725,212,650,298,916 squares. The bridge
uses 54,55,59,59.75,59.75,60.25,61,61 and **2,182,395 tests**
with 725,504,388,561,489 squares. Its slots are 97,100,
95,313, 175,720, 258,704, 341,135, 582,773, 403,734 and
227,916. The bridge gives up some screening to keep the GPU
busy, taking 879 more tests. The nominal time includes
263,382.804 primary T4 years, 262.956 years of initial waiting
and 8.077 other years. The concurrent CPU work is 236,124.46
years. The TF17 exponential and TF17/TF18 rational scores are
.500090532200, .500077766898 and .500078375506 versus control
.500091593659, .500077761099 and .500078455034. At a 1% lower
assumed prime frequency the bridge score drops to .496607318123.

The independently replayed join counts, in boundary order, were

~~~text
126 0 135936590588461 16541771419190393 11903190890814585 8384097056865120 5461291817792897 4042573221773639
60  0 0 14024541639365094 12137898539865048 15122882947605117 7621036880971671 0
~~~

Using span intersection sizes and endpoint differences from
the [CPU note](prime_norm_window_wheel_quarticword.md) and the maximum of prefix CPU
plus suffix GPU times reproduced 266922.730128 and 263653.837435
years. The fresh CPU check at the prespecified seeds covered
128 primes, nine layouts and 3,474 lists with both controls
(475 and 496 hits). All lists matched. Timing coverage failed
on five of 2,880 matching control visits and six of 2,880 bridge
visits, with peak ratios 2.225159 and 1.739639. Charging every
call the largest observed interval or suffix time plus full
setup gave 314157.516640 and 294466.762372 years respectively.
These are stress prices. The 1.6 ns model and constant long-run
GPU throughput remain conditional. The CPU run took 7.43 CPU
seconds, 8.01 elapsed, peak reported RSS 66,666,496 bytes.

~~~sh
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticturncost.py --bridge --physical 0bbb9b62402f4faeaa2fa84d545a5aae 31bee413b97b4446bfe9731594cf1bf9
~~~

The calculation uses the original byte screen. The wider
[CPU windows](prime_norm_window_wheel_quarticword.md) require a joint comparison
before assigning any additional savings.

## Joint experiment frozen before measuring the new CPU panel

For each GPU rate from the two successful bridge allocations
and each CPU screen, select the best of the 3,003 queues using
the eight separate calls, charging each scan the maximum
previously observed in the two [word panels](prime_norm_window_wheel_quarticwordbounds.py).
Add 10 µs per prime per call and charge 5 ns per generated
integer. Include the same three score gates, 40 possible
fallback charges, reserve and independent proof. Price each
change by itself and together. Check the cross difference of
calendar savings and transfer the same 54,55 opening and
existing TF17, TF18 census. Do not combine speedups by product.

Take a fresh CPU sample with seeds 20261222322 and 20261222323
excluding the previous two word panels and the paired bridge
price panel. Collect both CPU arms in balanced order on the
union of all single intervals at the selected depths. Compare
every ordered list to scalar, and require both seed groups,
both lead groups, pooled time and median to improve on the
word arm. Use one M4 thread. No more device requests.
Keep every visit and report budget overruns. Price the fixed
schedules on the maximum of all previous and new observed
scan times per interval, plus setup again. Report separately
whether the direction holds against the comparable unjoined
turn/byte control and whether this improves on the shared
263,653.84 estimate. No additional timing searches on this
panel.

### Four-way result

The [joint replay](prime_norm_window_wheel_quarticbridgecost.py) selected and then
tested the four plans below. Every quota and score passed the
independent checks. The two word plans selected the same list,
depths 54,55,59.25,60,60,60,61,61 and 2,181,516 tests. The
quarter-turn byte plan selected 54,55,59,59,59,59.5,60,60.5.
The bridge byte plan selected 54,55,59,59,59,59.5,59.75,60.75.

| Outer arithmetic and CPU screen | Tests | Initial peak price in years | Higher of prior and fresh peaks in years |
|---|---:|---:|---:|
| Turn and byte | 2,205,984 | 270,046.48 | 270,046.48 |
| Turn and word | 2,181,516 | 266,961.17 | 267,008.31 |
| Bridge and byte | 2,206,756 | 266,727.01 | 266,727.01 |
| Bridge and word | 2,181,516 | 263,586.36 | 264,807.53 |

The fresh sample used 160 different primes across 16 interval
and depth pairs plus 32 positive controls. All ordered lists
agreed with scalar scans. The word screen won 255/256 pairs,
using 50.3238% of byte time. Its median ratio was .5,
lead ratios .492589 and .514039, seed ratios .508268 and .498117.
Each word plan exceeded the old scan allowance twice in 256
visits and stayed within scan plus setup on all visits.
Neither byte plan had an overrun. Across the selected plans
the new word maxima increased from 9 to 12 µs at pass one
and 14 to 16 µs at pass four. The other maxima held.

The combined saving on this matched unjoined model is 2.39222%
at the original peaks or **1.94002%** (1.019784×) at the
higher peaks. At the latter prices the saving is 1,118.69
years smaller than the sum of the individual savings. The
limiting delivery moves from first to sixth. The combined
plan has scores .500091594, .500077761 and .500078455.
It uses 24,468 fewer tests than the unjoined turn/byte plan.

At the old maxima the joint estimate is only 67.47 years
under the shared reference, and at the higher ones it is
1,153.69 years above. In a separate prefix/suffix clock
calculation the exact crossover occurs if 37.6983% of
calls at both affected passes pay the new peaks and the
others pay the old. Even assigning both observed overruns
to each affected pass gives a sample-mean upper estimate
of 263,589.31 years, by using 2/32 of the difference at
each pass. This observation supplies no bound on future
overrun rates. Retain the shared 263,653.84 reference.
One local run used 2.78 CPU seconds, 2.88 elapsed and peak
67,436,544 bytes.

~~~sh
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticbridgecost.py
~~~
