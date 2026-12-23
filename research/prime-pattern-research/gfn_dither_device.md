# Eleven-field folded square and carry on the doubled grid

## Experimental protocol · December 21, 2026

Use the [rounding result](gfn_dither.md) and the same two D values,
field order and bit streams as in the [matched grid](gfn_grid_pair.md).
The open question is whether the 12.6984% butterfly reduction pays for
the denser carry and the two wide fields. Compare a full dot product
and a paired implementation against the ordinary six-field packed carry.
Revisit the 1.05 to 1.29 ms carry estimates with real timing when available.

* Absorb the two-term inverse scale into the weights. At each packed
  point check both multipliers, wrap, parity, extreme lifts, dense
  versus paired arithmetic and successive powers. Include nonaligned
  final blocks and corrupted scale, parity, signed wrap and boundary
  controls. Require agreement with an independent integer calculation.
* Generate sm_75 PTX for both versions. Record static instructions,
  memory use and signs of incomplete unrolling. Treat all of these as
  implementation diagnostics. Device execution is required for timing.
* Use balanced timing orders for identical 48-bit words from the packed
  prefix and all-zero words for plain squares. Use the original wide
  engine as a separate reference. Check all measured boundaries, even
  where redundant digits differ. Log the cost of generating and applying
  a fresh table separately. Fixed seeds are for validation. Deployment
  needs a fresh independent table and protected boundary checks.
* Favor a variant only after confirming a reduction on both phase mixes,
  both halves and both inputs, including boundary costs. Keep the previous
  discovery estimates pending a complete check of throughput, conditional
  prime rates, supply, retries and proof costs. No large search.

### Connected host check

Use a dense full-length input with every digit equal to B/2+1, then
apply a tripled square and a plain square. Compare all boundaries
against the expansion of the first, second and fourth powers of
the all-ones polynomial, using integer sums of linear functions
and their products. Refresh before each step on one input and reuse
one table across both steps on the other. Exercise both carry orders.
Require both sign wraps and a changed terminal word to be distinguished.
This probes full-length recurrence and refresh with a separate oracle.

## Connected arithmetic results

Both packed inputs passed the two consecutive full-size squares on
one low-priority M4 thread. All 92,274,688 post-square words and
8,388,608 parity bits represent the expected signed digits across
the four boundaries. The fast check validates canonical words,
the digit range, the outgoing carry and the terminal wrap. Alternative
digit expansions of the same integer are allowed. At the lower D the
second square used a new table. At the higher D both used one table.

The [CUDA transform](gfn_dither_transform.cuh) uses a 512 by 4096
layout, 16 values per thread and nine outer levels. Splitting the
two wide fields into separate launches keeps their operands in
\([0,2q)\) through the butterfly stages. The nine narrow fields use
\([0,4q)\) going forward and \([0,2q)\) on return. The folded square
starts from canonical inputs representing \(d/R^2\) with \(R=2^{32}\).
The terminal pairs contribute a Montgomery division by R. The
unnormalized inverse contributes \(n/2\). Thus the [carry](gfn_dither_carry.cuh)
uses centered weights \(R^6/((n/2) M_j)\bmod q_j\), where \(M_j=Q/q_j\).
Recovery takes the signed high word of the product and subtracts
the signed high correction from a precombined low multiplier.

The [generator](gfn_dither_device.py) bounds the absolute numerator of
each z dot by the sum of the absolute matrix entries times the maximum
per-column weights, plus 6,507,000,000 for the short correction.
For bound V the signed representative after Montgomery reduction
has magnitude at most \(\lfloor V/R+q/2\rfloor\). All 44 rows on
these two inputs fit signed 32 bits without recentering. A separate
interval bounds the final output accumulator below \(qR/2\), allowing
a single addition of q on negative outputs. Every block carries 254
new digits and two predecessors. All lanes reach both barriers,
including the last partial tile.

### Independent polynomial check

Put \(C=(256D)^2,\ B=C^2,\ P=\sum_{i=0}^{n-1}X^i\) in the signed
polynomial ring. Let S be multiplication by X with sign reversal
at the wrap. Each input digit is \(1+B/2\). The coefficients of
\(P^2\) are \(r_i=2i+2-n\). After the tripled square use
\(s=3r\), integers \(t=\operatorname{trunc}(s/4)\) and the
six-field base-C digits

\[
 u=s+Ss+S^2t,\qquad v=(C/4)S(s-4t).
\]

For the second square, define the ordinary coefficient of the
square of the affine sequence \(a+bj\) through j equal to k by

\[
 F(a,b,k)=(k+1)a(a+bk)+b^2(k-1)k(k+1)/6.
\]

Reflect the upper tail before subtraction. Then
\(w_i=9(F(2-n,2,i)-F(n,-2,n-2-i))\) gives the coefficients
of \(9P^4\). Each is a multiple of four. Take t to be w/16
rounded to the nearest integer with half ties toward zero.
Expanding \((1+B/2)^4\) gives

\[
 u=w+2Sw+3S^2w/2+S^3w/2+S^4t,\qquad
 v=(C/16)S^3(w-16t).
\]

Both formulas produce the ordinary paired value \(u+Cv\) at
each B position using only signed 128-bit calculations on the host.
A separate direct sum checked all 62 fourth-power coefficients at
lengths 2, 4, 8, 16 and 32. The [connected replay](gfn_dither_device_test.cpp)
executes the kernel's register arithmetic and emulates its barrier
phases in order. It checks changed terminal field and parity bits.
The [standalone transform replay](gfn_dither_transform_test.cpp)
also matched all 23,068,672 field words on independent dense inputs
against the natural-order host square.

### Refresh and verification

The [fast comparison](gfn_dither_equivalent.cpp) reconstructs u and v
from three of their six fields and checks the rest plus their parity.
For signed eleven-field digit d, the difference \(d-u-Cv\) has
magnitude below \(2(B-1)\). Congruence modulo \(B^n+1\) implies
integral carries e with \(d=u+Cv-e_{\rm in}+Be_{\rm out}\) and
sign reversal at the wrap. The inverse norm bound \(1/(B-1)\)
forces each carry to be −1, 0 or 1. The first modulus distinguishes
all nine pairs by a compile-time check. Verify the implied digit
against every other field, its parity and its exact bound
\(B+\lfloor B/2^{19}\rfloor+46000\). An independent [GMP decoder](gfn_dither_boundary.h)
uses six fields and checks five redundant words, then a balanced
product tree. This is also a general host boundary codec.

[Refreshing a valid input](gfn_dither_refresh.cuh) only requires
a small integer per position. Fix the existing signed image d.
Generate fresh independent \(U_i\) as in the rounding proof.
Compute \(h_i=\lfloor d_i/B+U_i+e_i\rfloor\) and
\(d'=d-Bh+Sh\). Omitting \(Sd/B^2\) here adds less than \(2/B\)
to the error. For six of the narrow primes with product P, recover
centered \(t_j=d/(P/q_j)\bmod q_j\). Round \(\sum t_j/2^{30}\)
to the nearest integer to get the exact CRT quotient k. The total
error including \(|d|/P\) is below .235. Project each cofactor and
P divided by B with 52 binary places and sum the weighted values
including the \(-k\) column modulo \(2^{64}\). The [interval checks](gfn_dither_refresh.py)
give absolute error below \(2^{-19}\) including the omitted term.
The final quotient lies in \(\{-2,-1,0,1\}\). An 880-byte table
gives all 20 adjustments in all eleven fields including the reversed
incoming sign. This avoids a full canonical base conversion on a
verified sample. The original fault assumptions and fresh-table
requirement apply.

### Local checks

| Check | Result | CPU s | Wall s | Peak RSS bytes |
| --- | --- | ---: | ---: | ---: |
| Full transform, including compilation | 23,068,672 words | 1.64 | 2.09 | 130,170,880 |
| Carry under UBSan, both grids | 16,384 guarded lifts and 432 recurrent steps | 2.99 | 3.54 | 174,718,976 |
| Combined replay, including the small tests | 4 full squares | 8.00 | 8.68 | 306,511,872 |
| Refresh under UBSan | 360,448 field words, 20 corrections | .87 | 1.15 | 69,419,008 |
| GMP boundary codec | 960 accepted, 845 rejected | .97 | 1.19 | 156,057,600 |
| Six/eleven comparison in small rings | 796 accepted, 928 rejected | 2.88 | 3.57 | 148,570,112 |
| Final CUDA syntax and PTX, both inputs | Both layouts compiled | 15.92 | 16.81 | 174,669,824 |
| Offline payload and validator linkage | 20 files per configuration | 1.26 | 1.53 | 97,648,640 |
| Receipt and pricing controls | 42 corruptions rejected | .62 | .70 | 67,436,544 |

The carry tests include the signed guard endpoints, two independent
dot products, wrong multiplier scale, wrong parity and wrong wrap.
An early compile stopped on a C++ assert macro containing a template
comma. Parenthesizing the comparison fixed it. The table shows
successful runs including compiler time and overlapping subtests.

### Static work

Clang 22 device-only compilation at sm_75 with PTX 7.5 and temporary
CUDA runtime declarations gave the counts below. There were no local
memory operations or calls in the listed virtual kernels. Assembly
can still spill registers. The transform rows count one thread for
16 field words. Each carry counts one thread per position including
the two halo lanes. The refresh kernel has 211 virtual instructions
and one barrier per thread, with 248 outputs per 256 threads.

| Kernel | Forward | Middle | Inverse |
| --- | ---: | ---: | ---: |
| Six-field transform | 1,469 | 2,959 | 1,504 |
| Eleven-field narrow | 1,375 | 2,961 | 1,410 |
| Eleven-field wide | 1,486 | 3,228 | 1,524 |

| Carry | High D, a=1 | High D, a=3 | Low D, a=1 | Low D, a=3 |
| --- | ---: | ---: | ---: | ---: |
| Six fields | 408 | 409 | 408 | 409 |
| Dense | 865 | 861 | 867 | 858 |
| Paired | 906 | 902 | 908 | 899 |

The transform sums weighted by launched threads are 9,330,229,248
and 8,413,511,680. Add each carry count times
\(256\lceil n/254\rceil\) at its respective length. This gives
7.317–7.525% fewer static instructions for dense and 6.533–6.741%
for paired. This proxy counts every instruction once even if
predicated, omits refresh and additional launches, and gives equal
weight to 32-bit additions and 64-bit multiplies. Device timings are
needed to resolve the tradeoff.

### Matched device experiment

The [benchmark](gfn_dither_trial.cu) matches the initial state,
step 27 and step 28 across the wide, six-field, dense and paired
implementations. Verify the prefix by exact GMP powering and square.
Replay the last carry eight times on the same inverse and preceding
parity, then compare again. The high point uses multiplier one for
this diagnostic and the low point uses three. Both phases start
from the same state at step 28. The mixed phase consumes the 384
remaining prefix bits. The plain phase consumes 384 zero bits.
Each phase has eight 48-step blocks. The four arms occupy each
timing position once and each directed adjacency once per half.
Verify every refreshed input and every timed endpoint. The timer
for filling the table includes synchronization after the upload.
Reproducible MT19937 tables test the arithmetic. They do not establish
the independent-draw cost for deployment.

The [receipt replay](gfn_dither_replay.py) checks manifest, device,
exact order, exponent words, positive timings, resource attributes,
completion markers, elapsed time and release. For each phase take
the largest of the absolute peak, prior rate times the peak ratio,
and prior rate times either half mean ratio. Take the maximum over
inputs before testing for improvement. Include the larger of 10 ms
and the worst measured table fill plus refresh as a sensitivity.
A measured first-point loss ends this comparison before replication.

Use the [inverse-height pricing](gfn_height_gain.md) and keep every
previous job and retry allowance. For a positive lower saving g in
seconds per step in both phases, every job saves at least
\(332192650g\) seconds after allowing for the order divisor.
The maximum 16-second-rounded job price including valuation credit
is below 2,100,000 s. Thus the *same* selected list fits the original
initial budget A times \(1-332192650g/2100000\), even under a supply
shortfall. From that saving subtract the full fee on
\(683(318n_{\rm jobs}+n_{\rm retry})\) boundary slots. The new
lifting risk is below the existing score slack. Remaining per-boundary
headroom must cover any additional protection, conversion and entropy
costs. At the nominal quota each extra ms costs about 11.49 T4-years.

| Hypothetical saving in both phases | Break-even boundary ms | Conditional years saved at 10 ms |
| --- | ---: | ---: |
| 1% | 85.9475 | 872.64 |
| 3% | 257.8426 | 2,847.72 |
| 5% | 429.7377 | 4,822.80 |
| 7% | 601.6328 | 6,797.88 |

### Initial Colab attempts and reproduction

The high attempt e7381beb6c364895a5f5b2f9e185b8bb reached the trial
stage on a T4 after the download and build. The controller had one
poll timeout and reached its 145-second cutoff before receiving a
report. The assignment ended after 144.00 s, with 17 meter checks,
peak rate 1.32 CU/hour, elapsed equivalent .052801 CU, metered zero.
Release recorded zero assignments. This first attempt yielded no
device measurements. The prepared retry extends the
work window to 210 seconds, retaining the same kernels, workload,
watchdog, meter checks and automatic release. The account was busy
when the retry checked availability. The new assignment had a
different identifier from the released trial. The retry created
only its local source archive 8f003338e5164bd79fd2ac2a4045c626.

The [packager](gfn_dither_t4.py) verifies the case and generates the
two constant headers and packed sources. The following checks are
local. The supervised high trial takes the final command with an
additional --run argument. Use the returned high attempt identifier
as the argument to gfn_dither_replay.py. Only replicate a surviving
variant at the low point. For a joint check pass --low and its
attempt after the high identifier.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_device.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_device.py --combined
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_refresh.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_replay.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_dither_t4.py --point high
~~~

## Replicated T4 results · December 21, 2026

Both 210-second-window trials completed. The local [joint replay](gfn_dither_results.py)
checks the source and report, including the supervised release, for both.
Separate audits reproduced the timing, order, prime-search budget and
sensitivity calculations. Each run included 768 timed steps per engine
and checked the endpoints against independent arithmetic. The first
28 steps also used exact GMP verification at steps 27 and 28.

| Point | Attempt | Build s | Trial s | Assignment s | Checks | CU equivalent | Metered CU |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| High | cb5461e76c714f35b7070575bed09c01 | 13.238 | 96.160 | 123.73 | 32 | .045368 | 0 |
| Low | 5a0ab1f8a383463f8375553de31cf3d1 | 16.317 | 107.113 | 140.18 | 18 | .051398 | 0 |

Peak rate 1.32 CU/hour, zero active assignments on release. The two
report digests are bd9650d1b6165221c6bd4f00f72e63ffcd0df713390ebc523c1fafd7db723a9f
and 560f5b6291a0064f3e5a9d62f24f33adfeb443c407ee68e5c88981b2e116d48e.
Isolated dense and paired carries used .995824 and .951040 ms for
multiplier one at high D, 1.001768 and .952308 ms for three at low D.
All reported 16 KiB shared memory, four resident blocks per SM and zero
local bytes. Paired used 62 registers per thread throughout.

### Measured block performance

The first three columns give mean milliseconds per step. The two
savings columns charge the new method each block's own synchronous
draw, upload and refresh every 48 steps. All eight half comparisons
per variant were favorable on this basis.

| Input and phase | Six | Dense | Paired | Dense saving | Paired saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| High mixed | 5.291096 | 4.727065 | 4.756596 | 6.267% | 5.709% |
| High plain | 5.248430 | 4.696655 | 4.763118 | 6.791% | 5.524% |
| Low mixed | 5.769479 | 5.106741 | 5.095045 | 8.418% | 8.621% |
| Low plain | 5.741639 | 5.083953 | 5.130215 | 7.212% | 6.407% |
| Pooled | 5.512661 | 4.903604 | 4.936244 | **7.201%** | **6.609%** |

Before this charge, dense and paired saved 11.048% and 10.456%.
Each won 29 of 32 raw comparisons and 28 of 32 after refresh.
First position incurred a material timing penalty. Each won 16 of 16
raw comparisons when neither it nor six was first, saving 10.827%
and 8.925%. The two methods have close means. The conservative
phase rule favors paired because it limits the worst slowdown.

### Conditional discovery cost

The predeclared rule selects the high endpoint in both phases. Mixed
and plain prices for dense are 5.418600 and 5.729097 ms, for paired
5.348248 and 5.554901 ms, against 5.887822 and 6.067557 ms.
Minimum step savings are .338461 and .512656 ms. Measured maximum
draw plus refresh was 16.310935 ms. The original inverse-height replay
gives 5,489.45 and 8,411.16 nominal T4-years saved. Use the following
separate repricing on the newer [prefix recovery](gfn_prefix_recovery.md)
list, with the same screen, proof, verification and retry caps.

Let \(m=318n_{\rm jobs}+1.05 n_{\rm retry}\). Credit faster steps only
on the initial budget as above. Charge \(m(683\cdot16.310935+684x)/1000\)
seconds, including a 5% premium on the incremental retry work. Here
x is extra milliseconds per conversion, with any additional table
generation cost spread across those boundaries. The actual draw
fixture is deterministic. The campaign needs independent draws,
verified immutable input, a protected conversion to the wide checker,
independent direct rows and recovery. Those additional costs are open.

| Price case | Reference T4-years | Dense at x=0 | Paired at x=0 | Paired at x=100 ms | Paired break-even x |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 109,789.80 | 104,316.10 | 101,402.74 | 102,550.5 | 730.74 ms |
| 99% density | 110,872.35 | 105,343.23 | 102,400.37 | 103,559.7 | 730.75 ms |

The nominal paired projection saves 8,387.06 T4-years (7.639%,
1.08271×), falling by 11.47756 years per added ms. Nominal and
99% quotas remain 1,654,351 and 1,671,076 jobs at the modeled 50%
threshold. Reuse of their odds requires the same density, supply,
incident and common-failure assumptions. The nominal and stress
incident means have only 109 and 79 ppm of tested upward margin
at these fixed quotas. The [lifting bound](gfn_dither.md) fits the
remaining score margin with independent draws. Short blocks establish
neither sustained device rates nor incident frequencies. A complete
target exponentiation and a qualifying prime are still outstanding.

Replay both archived receipts locally with the following command.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_results.py
~~~
