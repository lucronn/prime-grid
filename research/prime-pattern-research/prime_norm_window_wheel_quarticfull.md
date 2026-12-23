# End-to-end quartic modular squaring

## Protocol · December 20, 2026

Move from [one measured channel](prime_norm_window_wheel_quarticmul.md)
to every coefficient of one complete modular square. Use the active
panel's first TF17 survivor at \(v=1,t=-1\), scanning upward from
83,048,202, and the last at \(v=239,t=1\) scanning downward from
83,050,942. Verify the sieve and digit floor. Do not infer primality
from survival.

Use two negative and two positive twist primes per candidate from
the joint-order catalog, and certify all four roots per prime.
Compare the scaled 10-product negative channel against the shifted
7-product positive channel, both with one-word Montgomery products.
Charge the recoding, all eight projections and channels,
interpolation, parity lift, top correction and both carries.
Check each balanced digit and the final trit across signs. Verify
the complete integer endpoint separately by a GMP square and sparse
reduction. Reject at any difference. Force both signs of a carried
top trit and exercise scales one and three. Use the same six-bit
thresholds across configurations. Change which sign runs first on
the second input. Count setup independently and time operations on
one low-priority M4 thread. Retain a timing gain only if both rows
and both lead orders improve in aggregate. This is a correctness
and feasibility check before any longer run or device test.

## Complete square results

All four pairs passed. Each path took four blocks of 1,572,864
balanced digits, evaluated them at the four roots in each of two
fields and interpolated the answers. Together the two paths ran
64 full channels. All 25,165,824 compared body digits and all four
output trits agreed. All four final trits were zero. The input
trits changed from zero to \(+1\) or \(-1\) in recoding.

Write \(X=2^a,\ N=X^4+tX^3+vX^2+1\). For a root \(x\), twist
sign \(s\) and block length \(n\), the generator satisfies
\(g^n=sx2^{-a}\). The wrap in the channel contributes \(s\),
so the combined wrap factor is \(x2^{-a}\) for either choice.
The inverse weight includes \(x^{-2}\). The four distinct roots
give an invertible Vandermonde matrix, checked by multiplication
by its computed inverse. The two paths use separate field pairs.
The [reconstruction](prime_norm_window_wheel_quarticcarry.md)
uses the diagonal parity to choose the signed lift, incorporates
the carried top digit, scales, balances and reduces the top carry.

The [GMP check](prime_norm_window_wheel_quarticgmp.hpp) packs the
**original** input \(D\) and balanced answer \(Y\) independently
at offsets \(\lceil ja/n\rceil\), including the top digit. It
squares once and checks divisibility of
\(z=\mathrm{scale}\,D^2-X^2Y\) by \(N\). At each step round
\(z/X^4\) to a nearest integer \(q\) and replace \(z\) by
\(z-qN\). Writing \(L=X^4\), the new magnitude is at most
\(L/2+|q||N-L|\), with \(|N-L|<L/4\). For \(|q|\ge2\) this
is at most two thirds of the initial magnitude. At \(|q|\le1\)
it is below \(N\) and divisibility requires zero.
Since \(X\) is invertible modulo \(N\), this establishes the
exact scaled answer for each tested input.

### Matched timings

Seconds on one low-priority Apple M4 thread. The negative branch
uses the scaled ten-product center. The positive branch uses the
shifted cyclic seven-product center. Both use Montgomery arithmetic.
Each row is a single matched observation. The last column times
one independent check of the equal answers.

| \(v,t,a\) | Scale | First | Negative step | Positive step | Negative with setup | Positive with setup | GMP |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1, −1, 83048220 | 1 | Positive | .709379 | .674651 | .984285 | .944931 | .903612 |
| 1, −1, 83048220 | 3 | Negative | .676338 | .615666 | .935544 | .869887 | .877495 |
| 239, 1, 83050932 | 1 | Negative | .801585 | .619259 | 1.082295 | .834680 | .949190 |
| 239, 1, 83050932 | 3 | Positive | .699491 | .613974 | .949857 | .831612 | .918798 |
| **Sum** | | | **2.886793** | **2.523550** | **3.951981** | **3.481110** | **3.649095** |

The step saved 12.583% (1.144×) and the setup-inclusive interval
saved 11.915% (1.135×). Per modulus the step saved 6.885% and
17.843%, per scale 14.365% and 10.626%, and by lead order 8.535%
when positive went first and 16.442% when negative went first.
Dropping the largest gain leaves 8.676% saved. Across all four
pairs, channel time alone fell from 2.318518 to 1.950230 seconds.
Other step work combined rose by .005045 seconds.

Both clocks start after allocating the initial digit and residue
buffers and end before validating the result. The setup-inclusive
clock charges field scratch initialization, plan generation and
destruction. The step clock subtracts the separately timed setup.
Plans were built and discarded per root in this run. The positive
plan replaces the negative rotations during construction. Each
six-bit threshold occupies one byte, giving 6 MiB per table.
The matched comparison includes the field choices and circuit
changes together. The [channel gain](prime_norm_window_wheel_quarticmul.md)
from Montgomery reduction is already present in both paths.

For \(v=1\) the two [range estimates](prime_norm_window_wheel_quarticmix.md)
were .006985108 and .006985109 of the respective field products.
For \(v=239\) they were .999971368 and .999971375. These are
Bernstein bounds under an independent-threshold model. The fixed
seeds and forced last threshold exercise the carry path. The GMP
checks establish each endpoint directly. The experiment leaves
general lift reliability and complete primality tests open.

The independent small verifier harness checked 240 packs, 7,800
sparse reductions, 756 squares, 1,512 corrupted outputs and five
invalid shapes in .66 CPU and .91 wall seconds. The separate carry
replay passed 5,048 calls in both field orders. The first target
run stopped at a missing FLINT matrix convenience method in .87
CPU and 1.01 wall seconds. An explicit identity matrix comparison
resolved it. The full two-row replay including builds took 15.59
CPU and 16.76 wall seconds with peak RSS 793,231,360 bytes.

## Resident-plan confirmation protocol

Freeze two further rows at the last odd TF17 survivors for
\(v=-5,t=1,a=84096739\) and \(v=-235,t=-1,a=83072169\).
Use a fresh dense seeded input per row, a naturally generated
threshold table and no forced carry. Keep eight plans per sign
resident. Start with a separate checked pair to populate the
plans. Feed its common output to the next pair. Time four
successive scales 1, 3, 3, 1, always consuming the previous
answer, alternating first sign and reversing order across rows.
Compare all digits, trits and GMP at every step. The primary
clock includes initial workspace allocation and release for
each call. Require both rows and lead orders to improve in
aggregate, and check CPU time against wall time. Include the
first pair separately to assess setup cost. Limit this follow-up
to two short chains on one low-priority CPU thread.

## Resident-plan result

With tables resident, the full call averaged **.632345 seconds**
for the shifted cyclic path versus **.671312 seconds** for the
scaled negative path. The pooled elapsed saving was **5.805%**
(1.062×). The cyclic path won seven of eight elapsed comparisons
and all eight CPU comparisons. It lost by .000308 seconds of
elapsed time on the second measured step at \(v=-235\).
Per row the pooled savings were 8.489% and 3.115%. They were
5.974% with negative first and 5.632% with positive first.
CPU time fell from 5.339545 to 4.995813 seconds, a 6.437% saving.

All ten pairs passed the external GMP check, including the two
initial calls that built the tables. Both signs agreed on all
62,914,560 body digits and all ten output trits. The recoded
inputs at \(v=-5\) had top digits \(0,0,1,-1,1\), and all at
\(v=-235\) had zero. All output trits were zero. The two
Bernstein load estimates were .052959295 and .052959293 at
\(v=-5\), and .999949339 and .999949332 at \(v=-235\).

Full call times include workspace allocation and release, elapsed
and process CPU seconds respectively. The shared checked answer
becomes the next input. Verification is timed separately.

| \(v\) | Step | Scale | First | Negative wall / CPU | Positive wall / CPU | GMP wall |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| −5 | Setup | 1 | Positive | .949718 / .945149 | 1.065568 / 1.029649 | .989663 |
| −5 | 1 | 1 | Negative | .695594 / .691846 | .620737 / .618196 | 1.068794 |
| −5 | 2 | 3 | Positive | .663146 / .660848 | .629295 / .625953 | .930479 |
| −5 | 3 | 3 | Negative | .665250 / .662826 | .599933 / .597903 | .941401 |
| −5 | 4 | 1 | Positive | .663818 / .660833 | .609680 / .605828 | .925053 |
| −235 | Setup | 1 | Negative | .886077 / .879716 | .774598 / .771061 | .866170 |
| −235 | 1 | 1 | Positive | .652740 / .650433 | .596747 / .594313 | .863624 |
| −235 | 2 | 3 | Negative | .680143 / .677549 | .680451 / .671547 | .861749 |
| −235 | 3 | 3 | Positive | .678801 / .670657 | .673054 / .645533 | .853615 |
| −235 | 4 | 1 | Negative | .671003 / .664553 | .648865 / .636540 | .942150 |

The first calls pooled took 1.835795 seconds on the negative
path and 1.840166 on the cyclic path, a .238% loss for cyclic.
Including those calls, both short chains together took 7.206290
and 6.898928 seconds respectively, saving 4.265%. These checks
use two correlated sequences. They give a more conservative CPU
estimate than the four isolated pairs. They give no calibrated
device throughput or change in the odds of selecting a prime.

The endpoint selection check took .49 CPU and .56 wall seconds.
Building and running both chains used 27.68 CPU and 28.83 wall
seconds, peak RSS 1,405,796,352 bytes. The two methods kept 16
plans in memory between them. Each program ran on one M4 thread.

### Regression and reproduction

After adding the resident mode, rerunning the original four
cases produced four more GMP passes on the same inputs. The
cyclic path again won all four. Pooled step times were 2.761865
and 2.501648 seconds (9.422% saved), setup-inclusive times were
3.778935 and 3.447067 seconds (8.782% saved), and the additional
outer call timer gave 3.794058 and 3.459450 seconds (8.819% saved).
This replay took 15.36 CPU and 16.69 wall seconds with peak RSS
796,147,712 bytes. Across both modes this gives 14 distinct
checked cases and four repeats.

The [driver](prime_norm_window_wheel_quarticfull.py) uses Python
3.12, Clang C++17 and Homebrew GMP at /opt/homebrew/opt/gmp.
It generates the field constants in a temporary directory. The
[projection code](prime_norm_window_wheel_quarticproject.cpp)
builds one specialized translation unit per field. The
[paired benchmark](prime_norm_window_wheel_quarticfull.cpp)
keeps assertions enabled. Run in the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfull.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfull.py --chain
~~~

The next hardware comparison needs identical moduli and inputs,
all eight channels and the carry, plus a measured check of device
memory traffic and actual table layout. Retain the independent
integer endpoint check. The T4 discovery model still depends on
unmeasured timings, deeper sieve survival and prime density.
