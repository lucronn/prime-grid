# Validating and exporting the eleven-field checkpoints

## Protocol · December 21, 2026

Test whether the [paired T4 gain](gfn_dither_device.md) survives
protected checkpoint conversion, fresh table generation, transfer and
synchronization. The previous margin is 730.74 ms per additional
boundary if the same rates hold.

* Reconstruct each signed digit from six narrow residues and emit
  two balanced base-C digits in the six original wide fields.
  Using a separate reverse computation check all twelve output
  words against the eleven old words, the signed carry, the exact
  original range and the input parity. Verify the negated wrap.
  Fail closed before consuming the output or refreshing the input.
  Check corruption of inputs, outputs, parity and carry. Verify
  the host implementation against an independent integer oracle at
  both endpoints, including exact ties and the limits of the range.
* Compare paired and six-field engines on a supervised T4 at high D.
  Use two consecutive 1,584-step mixed and two consecutive 1,537-step
  plain transitions from the same step-28 input. Alternate timing
  orders within each phase. Use actual exponent bits in mixed and
  all zeros in plain. Check the prefix by GMP, then compare exported
  samples against the independently computed six-field samples and
  check eleven-field agreement at every boundary. Verify corruption
  alarms before timing. Recheck the image after each refresh.
  Use an OS random stream for table fill. Record wall time for
  validation, upload and refresh, including fences, separately from
  arithmetic. Use the existing metered watchdog with a 210 s window.
* Require both phases to improve in aggregate including the new
  boundary costs. For each phase keep the largest of the earlier
  paired price, absolute new block peak, earlier six price times
  the ratio of means or of peaks in this trial. Take the minimum
  absolute saving across phases. Keep the frozen prefix budgets
  and charge the larger of the previous draw sensitivity or peak
  actual refresh per transition plus peak protected conversion per
  sample. Reserve all pre-existing checking charges. If the saving
  survives, replicate at low D with reversed orders. Include both
  endpoints in the same rule. Keep independent-draw, hardware
  incident and campaign throughput assumptions explicit. The next
  decision depends on full-width costs and validated samples.

## Checkpoint construction

Use \(C=(256D)^2,\ B=C^2,\ n=2^{21}\). Each field-major input
word represents \(d/2^{64}\) and each parity byte gives the
unscaled low bit. Reuse the [refresh weights](gfn_dither_refresh.cuh)
for six narrow fields with product P. For cofactor \(M_j=P/q_j\)
let \(t_j\) be the centered representative of \(d/M_j\bmod q_j\).
Append \(M_6=P\) and \(t_6=-\lfloor\sum_{j<6} t_j/2^{30}+1/2\rfloor\).
For valid digits the [quotient error](gfn_dither_device.md#refresh-and-verification)
is below .235, so \(d=\sum t_jM_j\).

The [generator](gfn_dither_export.py) writes \(M_j=A_j+CB_j\)
with \(|A_j|\le C/2\) and computes
\(a_j=\lfloor 2^{31}A_j/C+1/2\rfloor\). Form
\(y=\sum t_j A_j,\ z=\sum t_j B_j\) and
\(e=\lfloor\sum t_j a_j/2^{31}+1/2\rfloor\).
Even untrusted canonical inputs have \(\sum|t_j|<3\cdot 2^{30}\).
The unrounded fixed-point error is below .75, and the rounded
error is below 1.25. One correction therefore suffices to place
\(u=y-Ce\) in \([-C/2,C/2)\), with the corresponding change to
\(v=z+e\). The generator checks \(|y|<2^{111}\), \(|z|<2^{105}\)
and a signed 62-bit bound on the fixed-point accumulation. The
[forward kernel](gfn_dither_export.cuh) uses signed 128-bit arithmetic
for both limbs, with no full-width division in the hot loop.

Center v by setting \(h=\lfloor v/C+1/2\rfloor\). The original
bound \(|d|\le B+B/2^{19}+46000\) implies \(|h|\le1\).
Export the two ordinary wide digits
\[
  u_i+h_{i-1},\qquad v_i-Ch_i,\qquad h_{-1}=-h_{n-1}.
\]
The change in the grouped value is \(h_{i-1}-Bh_i\). It telescopes
to \(-(B^n+1)h_{n-1}\), so evaluation preserves the residue.
The outputs have magnitude at most \(C/2+1\). Each block uses
eight halo lanes to supply the previous carry including the wrap.
An impossible carry gets a rejected witness.

The second kernel independently recovers each wide digit by
mixed radix from the first three 31-bit fields. It checks the
other three, the unique centered limb ranges, the witness and
its predecessor. It recovers \(u,v\), checks the exact two-limb
bound including the low remainder of \(B/2^{19}\), and compares
\(u+Cv\) to all eleven original words after undoing their
\(2^{-64}\) scaling. It also checks parity. A change to any one
field, carry, parity or output fails these checks. A different
self-consistent mathematical input remains a transition fault.
The host receives the sticky rejection flag before permitting
any consumer of the staged image.

A full implementation needs immutable inputs, protected status and
control, and separate mutable state for the two direct rows. After
the stage passes, both rows can consume the same validated sample.
Each boundary must be consumed or copied before reuse. A fresh draw
starts the next transition in separate storage. A faulty refresh
therefore belongs to that transition. The benchmark adds a distinct
host comparison before and after refresh as a test oracle. Persistent
checkpoint identity, storage, nonzero decisions, schedule protection,
restart and incident limits remain assumptions of the budget.

## Host results

The [independent oracle](gfn_dither_export_oracle.py) checked exact
ties, the negative unit, simultaneous ties, both signs at the wrap,
both inclusive range bounds and canonical and noncanonical changes.
The [compiled test](gfn_dither_export_test.cpp) matched all 36,864
output words in 12 small cases and rejected 70 malformed samples
under undefined-behavior checking. It also corrupts every output
channel and both end witnesses. Independent full-CRT calculations
checked the fixtures at the two packed points and both interval ends.

| D | Wide words checked | Conversion ms | Reverse validation ms | Total ms |
| --- | ---: | ---: | ---: | ---: |
| 3,256,033,660 | 25,165,824 | 61.4322 | 98.7809 | 160.2131 |
| 3,536,515,844 | 25,165,824 | 59.8019 | 95.6409 | 155.4427 |

These single-thread M4 timings use deterministic signed limb input
and preallocated buffers. A [connected replay](gfn_dither_device_test.cpp)
also verified the exports against the independent wide comparator
on every valid sample through two consecutive full-size squares per
input, with two refreshes at low D and one at high D. It included
the signed wrap, a tripled square and an ordinary square. Host
elapsed time excludes device transfer and durable storage.

As a sensitivity, charge 160.2131 ms at every conversion on top
of the old measured 16.310935 ms fixture refresh, with all previous
conversion charges retained. The [uniform projection](gfn_dither_results.py)
moves from approximately 101,403 to 103,242 nominal T4-years.
The [list-preserving fractional projection](gfn_dither_budget.md)
moves from 100,741 to 102,580. These substitutions only show the
cost scale. They combine Mac conversion time with T4 step prices.
An additional 100 ms per boundary would add 1,147.76 nominal years.

| Local test including compilation | CPU s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Short oracle and malformed cases | 1.74 | 2.75 | 118,603,776 |
| Full-size host samples | 1.96 | 2.38 | 198,705,152 |
| Connected replay | 11.13 | 11.98 | 415,514,624 |
| Initial CUDA syntax, host syntax, sm_75 generation | 15.81 | 16.50 | 175,079,424 |

## Device protocol details

The [trial](gfn_dither_export_trial.cu) uses the same engines as
the original test. Its hidden-cost timers start after the preceding
device fence, then include the completion fence. The refresh timer
includes a 4 MiB Linux getrandom call with partial-read handling,
CPU to GPU upload and the refresh kernel. The conversion timer
includes both kernels, status reset and host readback. The random
source is an operational timing test. The mathematical error
bound assumes independent uniform draws. The test compares every
export with the six-field engine on the host outside those timers.
Each phase occupies each comparison position once. The low run
reverses the engine order at the same physical slots. This
counterbalancing was refined before any device launch.

The [packager](gfn_dither_export_t4.py) bounds all 3,197 leading
exponent bits by outward truncation after squaring at 3,584 bits
and outward division by W. Logs at 1,160 decimal places agreed.
The two mixed segments contain 771 and 800 triples for high D,
786 and 814 for low D. The [offline replay](gfn_dither_export_replay.py)
pins both 25-file payloads, checks each trial's release and meter,
and rejects altered records. The local check rejected 140 changes
and rejected a deliberately slower joint timing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_export.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_export.py --full
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_device.py --combined
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_export_t4.py --point high
~~~

## Reducing randomness independently of the timing trial

A [separate calculation](gfn_dither_quarter.py) halves the fresh
data per transition to 2 MiB. For four adjacent digits draw one
independent uniform 32-bit word consisting of byte b and four
six-bit integers \(a_i\). Set \(U_i=(256a_i+b)/16384\), or
pass \(4(256a_i+b)\) to the existing carry. Each marginal is
uniform on the 14-bit grid. The common byte introduces dependence
which requires replacing two steps of the [error proof](gfn_dither.md).

For \(r_i=\{x_i/B\}\), set \(j_i=\lfloor16384r_i\rfloor\).
Condition on the low bytes. The ideal variables are independent
and equal \(r_i\) minus a Bernoulli draw of mean
\(p_i=\lfloor(j_i+b)/256\rfloor/64\). The conditional means
\(\mu_i=r_i-p_i\) have magnitude at most \(1/64\).
Over b, \(p_i\) takes two adjacent values at most, with mean
\(j_i/16384\), giving
\(E_b\mu_i^2\le1/(4\cdot64^2)+1/16384^2\).
The sums of squared means within four-digit groups are independent
before conditioning and have ranges at most \(4/64^2\).
Hoeffding bounds the sum over all digits by 133.0078125 except
with probability at most \(e^{-100}\). This also bounds the
absolute bias of every off-diagonal coefficient, using
\(2|\mu_i\mu_j|\le\mu_i^2+\mu_j^2\).

Each digit has at most one ambiguous full draw. If there are
\(c_b\) such possibilities in a group with low byte b, then
\(\sum_b c_b\le4\). The conditional moment generating function
at \(t=.8\) is at most \(z^{c_b}\) for
\(z=1+(2.226-1)/64\). Convexity maximizes its average with
all four possibilities on one byte. The log moment for all
groups is at most \(n(z^4-1)/(4\cdot256)\). Reserving 300
possible changes leaves Chernoff exponent greater than 78.5.

Conditioning only on the low bytes for the off-diagonal sums,
the Bernstein variance bound is \(2n(1/4+1/64^2)^2\) and
the centered summand bound is \(2(1+1/64^2)\). The threshold
exceeds 6,736 and the exponent exceeds 84.9. Union over the
same H states gives
\[
 H\left[(10/27)^{78}+(10/27)^{100}+2n(10/27)^{84}\right]
 <1.65\cdot10^{-15}.
\]
This covers dependent steps with a common table inside each
transition. Require new words after freezing each input and
again on retry. Using this variant requires raising the
corresponding lifting debit in the price calculation.

The verifier checked every marginal, 7,176 adverse vectors,
3,584 wrong wrap signs and 144 recurrent squares. A separate
calculation reproduced the threshold, bias and union. It used
.71 CPU / .73 wall seconds and peak RSS 67,747,840 bytes in
the final replay. At the prior 10 ms refresh floor and 16.310935
ms measured fixture peak the fee-only upside is at most 72.33
nominal T4-years. The current device experiment uses the full
4 MiB table.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_quarter.py
~~~

## T4 long-transition results · December 21, 2026

The two full-width trials each ran 6,242 timed steps per engine,
with a GMP-checked 28-step prefix. At both points all six damage
alarms fired, all restored states passed and all measured endpoints
matched. The two trials use fresh Linux random values with partial
reads and fences included. The independent host audit, setup and
GMP checks are outside the operational comparison.

| D | Phase | Block | First engine | Six ms/step | Paired ms/step | Draw and refresh ms | Validated export ms |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| High | Mixed | 0 | Six | 5.226191 | 4.701218 | 12.877424 | 2.588390 |
| High | Plain | 0 | Paired | 5.426696 | 4.838528 | 12.579983 | 2.585289 |
| High | Plain | 1 | Six | 5.494855 | 5.020969 | 19.006243 | 2.895909 |
| High | Mixed | 1 | Paired | 5.795255 | 5.107697 | 14.256551 | 2.840373 |
| Low | Mixed | 0 | Paired | 5.320175 | 4.743120 | 17.835373 | 2.429349 |
| Low | Plain | 0 | Six | 5.309495 | 4.830013 | 14.165445 | 2.671377 |
| Low | Plain | 1 | Paired | 5.418382 | 4.871827 | 13.360869 | 2.542465 |
| Low | Mixed | 1 | Six | 5.514917 | 5.048963 | 13.266551 | 2.959174 |

Over 12,484 timed steps per method, six took 67.895929 seconds.
Paired took 61.113756 seconds plus .138861 seconds of new boundary
work. Savings including each block's own fees were **9.784552%**,
or 1.10846×, with all eight comparisons favorable. At high D,
mixed and plain savings were 10.815037% and 9.503575%. At low D
they were 9.413601% and 9.365659%. The minimum single gain was
8.263239%. Paired-first trials saved 10.732923%, paired-second
8.817690%. Removing any one comparison leaves 9.489% to 10.009%.
These are descriptive sensitivities on two devices and eight
observations. They establish no long-duration failure law.

The highest validated conversion was 4.154600 ms on the high
seed. Charge this on all 684 potential boundaries, and 19.006243
ms for each of 683 potential refreshes per interval. Across
\(m=318n+1.05J\) intervals at the nominal quota, the new fees
add 265.51 T4-years. Preserve all earlier direct checks, comparison
tariffs, retries, the 79-bit screen, proof and independent replay.
In particular no credit is taken for the pre-existing 0.917122 ms
conversion included in the original checks.

### Joint price and sign change

The low mixed ratio of peaks sets its calibrated rate to 5.390360982
ms. The prior plain rate 5.554901164 ms still binds. The respective
step savings against the six-field rates \(r,s\) are \(\alpha=\)
.497460930 ms and \(\beta=\) .512656245 ms. At this price the
[protocol](gfn_dither_export_replay.py) saves 8,054.35 modeled
T4-years, or 7.33616%, using the smaller step gain for every
step and the uniform 2.1-million-second ceiling.

An additional calculation uses the original list and the
[bin definition](gfn_dither_budget.md#reuse-of-the-measurements)
with the actual phase prices. Work in seconds and put
\[
 \lambda=\alpha/r,\quad G_0=\alpha S-(\alpha-\beta)(8L-1),\quad
 K=\lambda(F+16)-G_0,\quad
 W=L(\alpha-\beta+\lambda(s-r)).
\]
For each job of cost \(C_i=F+16b_i\) and valuation \(a_i\),
the mixed width excess is at least
\((16(b_i-1)-L(s-r)a_i)/r\). Substitute this lower bound
in the saved work. The revised price before new fees satisfies
\[
 C_i-g_i\le (1-\lambda)C_i+K+W a_i.
\]
Here \(\lambda=.08448980578,\ K=3781.353005\) and
\(W=-.079672618\) seconds. The valuation coefficient has
**changed sign** since the short trials. Using a positive upper
bound on the sum of valuations inside the negative term would
undercharge. Instead use the positive part of each coefficient
in the total ceiling
\[
 (1-\lambda)A+\max(0,K)n+\max(0,W)(3n+2557519).
\]
The last term vanishes at the measured rates. This formula
covers shortages without dropping any additional jobs. It
also tolerates a change of sign when future prices are used.

Independent calculations checked the inequality on all 7,071
occupied cells of the 6,413,294-entry shallow inventory. A
fractional check with only the original price constraint gives
101,320.86 nominal and 102,317.66 stressed. It can select
1,530 and 1,558 more fractional jobs than the respective quotas,
explaining why imposing both constraints gives a tighter bill.
The earlier shortened-list projection used the short-block
prices. The following table uses both long-transition receipts
and the original [prefix-recovery](gfn_prefix_recovery.md) quotas.

| Model at the 50% target | Jobs | Six-field T4-years | Uniform transfer | Same-list phase bound | Phase bound with +100 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,654,351 | 109,789.80 | 101,735.45 | **101,320.68** | 102,468.44 |
| 99% density | 1,671,076 | 110,872.35 | 102,736.45 | **102,317.47** | 103,476.83 |

The nominal same-list saving is **8,469.12 T4-years (7.71394%,
1.08359×)** with another 737.89 ms per boundary to break even.
The stress saving is 8,554.87 years (7.71597%, 1.08361×).
The table uses unrounded reference bills. Starting instead from
two-decimal published bills can move the last centiyear.
The scores require the stated density, supply, conditional incident
rates, sustained throughput, independent draws, trusted comparisons,
snapshot storage, restart and proof budgets. A few full-sized
transitions test only part of this model. The two measured
trajectories are short prefixes and plain-square controls.

### Reproduction and receipts

The initial high packaging attempt 5683e42ea7f84eb695bf144f092ca33b
found an occupied Colab account before assignment. After it became
idle the following payloads ran under separate metered watchdogs.
Independent replays of the report hashes, 25-file manifests,
timing order, counts, clock totals, raw and charged savings
and the change of sign agreed.

| Case | Attempt | Build s | Trial s | Live meter checks |
| --- | --- | ---: | ---: | ---: |
| High | 319498f0e02b4a078d21b224b3e44ec4 | 13.135 | 114.976 | 41 |
| Low | f0152f1858fb42c7935e690e4675e37c | 14.444 | 122.747 | 41 |

The report digests are
7718345ebd8897a7cdeceff215b1314ec2244b7009f4834d8a1452632066f8fe
and 9f2f5745e8e80d7bf0ba2be6df649af0ba526019c2025d5caf27d0623d06b53a.
High closed at 139.264 seconds, zero assignments, .051063 CU
elapsed equivalent and zero metered CU. The low report arrived
after 158.482 seconds. The lower endpoint disappeared from the
provider's active list while a separate assignment was active.
Dedicated lookup confirmed the trial was gone. The final idle
meter arrived after 452.891 seconds including the reconciliation
delay. The controller's .166060 CU elapsed equivalent includes
that delay. Both final receipts show zero active assignments,
zero CU/hour and zero metered CU. The final joint replay took
.60 CPU / .63 wall seconds with peak RSS 69,451,776 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_export_replay.py 319498f0e02b4a078d21b224b3e44ec4 --low f0152f1858fb42c7935e690e4675e37c
~~~

### Cross-checks using the smaller candidate pool

The independent [transition invoice](gfn_transition_budget.md)
verified the values above and both neighboring quotas. The phase
calculation added 414.77 and 418.97 modeled years of savings
beyond the uniform rule. Both fall below that study's separate
500-year criterion for a substantial accounting refinement.
The original measured timing test passed.

Using both final receipts, [weighted height](gfn_weighted_signs.md)
and [the reduced screen](gfn_private_prefix.md) together gives
the following separate sensitivity. Each row uses its own
supply, quota, budget and retry calculations. The phase bound
retains each policy's selected list.

| Policy | Nominal jobs | Six-field years | Paired years | Paired at 99% density |
| --- | ---: | ---: | ---: | ---: |
| Original list | 1,654,351 | 109,789.80 | 101,320.68 | 102,317.47 |
| Weighted height | 1,653,705 | 109,747.99 | 101,282.18 | 102,279.21 |
| Weighted with 1,000 fewer private seeds | 1,653,919 | 109,584.17 | **101,111.09** | **102,111.17** |

The last policy saves 8,473.07 T4-years against its own six-field
version (7.7320%, 1.08380×), or 8,678.71 years against the original
six-field search budget (7.9048%, 1.08583×). Its net result
includes 171.08 years from the smaller screen after paying for 214
additional jobs compared with the full weighted list. Half of
the modeled screening credit would leave a 45.77-year improvement
on that comparison. The smaller pool has 4,670,380 shallow
survivors with modeled deep supply at least 1,733,645.056 in
expectation. The 79-bit supply has yet to be counted. The nominal
adjacent scores are .500087447410 and .500087657216 against the
.500087571661 threshold. At fixed caps an increase of 127 ppm in
the two assumed incident means passes and 128 ppm fails. An extra
100 ms per boundary raises this estimate to 102,258.55 years.

The three local checks used 6.79 CPU / 6.93 wall seconds in total,
peak RSS 461,209,600 bytes. These are alternate calculations
on the same two GPU experiments.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_transition_budget.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_weighted_signs.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_private_prefix.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
~~~
