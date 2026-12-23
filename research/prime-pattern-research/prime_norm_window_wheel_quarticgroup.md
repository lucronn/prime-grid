# Does a smaller product count speed up the grouped lift?

## Protocol · December 20, 2026

Compare the [five-word direct path](prime_norm_window_wheel_quarticfused.md)
to two bounded implementations of the 2+3 split.
Choose the same two largest indices for the pair.
One method expands products on indices \(j\)
using shift-adds to stay within 22 variable
64-by-32 products. The second uses complementary
constants directly with 64-by-64 multiplication
where useful. Use the same rank table, immediate
carry step and signed digit entry. Exercise every
actual field set and all 18 high-part states.

Before performance comparison check each candidate
against direct cofactor reconstruction and independent
integer outputs through the earlier 37,524 fixtures.
Use optimized and undefined-behavior-instrumented
builds. Verify the existing two- and three-method
drivers still accept their original inputs.

Compare each grouped path to the direct one at
36 sites per batch, all six orders twice each
after warm-up, on two signed rows with distinct
maximum product bit lengths. Charge all table reads
inside the arithmetic loop. Require a lower paired
median and pooled time on **both** rows to retain
an improvement on this CPU. Report the complete
scope of the timing. If neither works, quantify
the maximum role of reducing CRT multiplication
alone before further optimization. Preserve the
prior T4 uncertainties, screening and proof costs.
No target powers, GPU, cloud or new primality labels.

## Result

The 22-short-product method took **18.52% and
20.87% longer** than direct cofactor assembly
in the two M4 series. It lost all 24 comparisons.
Using wider products instead took 8.90% and 11.58%
longer and lost 23 comparisons. All three methods
gave identical coefficients on 37,524 fixtures
in both builds. Keep direct conversion as the CPU
control. The smaller count does not justify a
reduced T4 conversion price.

### Realizing the 22 short products

Use \(R=2^{64}, r=2^{32}, P=R-1,\ p_i=P-r\kappa_i\),
where \(\kappa_i=4+18j_i\). The
[grouped kernel](prime_norm_window_wheel_quarticgroup.hpp)
uses elementary symmetric sums \(F_k\) of the
\(\kappa_i\) and \(E_k\) of the \(j_i\) in the same
subset. With two or three factors, respectively,
\[
 Q_A=P^2-rF_1 P+R F_2,\qquad
 Q_C=P^3-rF_1P^2+RF_2P-rRF_3 .
\]
For a subset of size \(s=2,3\) use the agent's identity
\[
 F_2 v=324 E_2 v +4(s-1)F_1v-16\binom{s}{2}v .
\]
It follows by expanding each pair of \(\kappa\)'s.
Use two successive shift-add multiplications by nine
and a shift by two for 324. The wide control
multiplies by \(F_2\) directly. For the short version,
every actual \(E_2\) fits in 32 bits, including all
inner pairs. The code checks this at setup.

The two-word group sum uses two short products.
For the three-word group sum, multiply each
residue by the first and second elementary sums
of its complementary pair, using six short
products in total. The opposite pair product
applied to the three low words uses six more.
For each of the two other low words compute
\(F_1v,F_2v,F_3v\) with one, one and two short
products. Splitting the last constant at 32 bits
avoids the more costly \(E_3\) expansion. These
counts describe source expressions. A compiler
can substitute machine multiplications for shifts.

For one unsigned word \(v\), let \(u_j=F_jv\).
The unnormalized radix-\(R\) columns for the pair are
\[
 (v+ru_1,\ u_2-2v-ru_1,\ v).
\]
For the triple they are
\[
 \left(-v-ru_1,\ 3v+2ru_1-u_2-r(u_3\bmod r),
 \ u_2-3v-ru_1-\lfloor u_3/r\rfloor,\ v\right).
\]
Split the product \(u_3\) before the shift.
Forming \(ru_3\) directly can require 155 bits.
Here \(u_1<2^{86},u_2<2^{105},u_3<2^{123}\).
Every contribution has magnitude below \(2^{120}\).
At most five such words, one correction word and
an incoming carry fit within \(2^{123}\) in absolute
value, giving the next floor carry below \(2^{59}\)
in magnitude. The final signed 128-bit accumulator
uses arithmetic right shift for negative carries.
Inner sums have at most three contributors. All
18 correction states were tested on each signed set.

### Matched timings

The [replay](prime_norm_window_wheel_quarticgroup.py)
regenerated the original signed fixtures. The
[driver](prime_norm_window_wheel_quarticweighted.cpp)
compares both grouped coefficients to the direct
one before the [common carry and digit step](prime_norm_window_wheel_quarticfused.hpp).
Python then checks 16 output words. Both earlier
timing modes still accepted their inputs. The
paired invocation matched 248 old fixtures, and
the three-way invocation added the 118 five-field
fixtures on the larger selected row.

The two rows minimize and maximize \(F_3\) of the
three-smallest-index group. They give 3,374,411,248
and 29,859,088,251,611,008 respectively. Use the
first 36 cached scale-one samples on each row.
Every order runs twice. Multiply per-batch CPU
time by 65,536 for a whole-square site count.
The table reports median scaled milliseconds and
the paired deltas against direct in the same run.

| Row | Direct | Short | Wide | Short delta | Wide delta |
|---|---:|---:|---:|---:|---:|
| \(193,+1\) | 57.169 | 69.032 | 63.573 | +11.715 | +6.068 |
| \(205,+1\) | 57.252 | 69.310 | 63.822 | +12.011 | +6.327 |

The short version lost six of six orders in both
repetitions on both rows. The wide variant won
once on the smaller row. Each method paid for rank
selection, carry and signed input conversion. The
tables and cofactors were precomputed and hot.
Checksums agreed in every timed comparison. The
direct median differed from the previous series
on other inputs and a different build. Use only
within-run deltas. No full transform, global
transfer, second scan or GPU timing was performed.

### Maximum effect in the arithmetic sensitivity

The [five-field model](prime_norm_window_wheel_quarticnine.md)
at a price of three with projection uses
\[
 B=3(218235120)+661914080+17039360
   +27(20)(589824)=1652163760
\]
addition units. Assume a full unsigned product
costs at most three of these units, and a short
one exactly half a full one. Give the 2,359,296
output sites 20 full products each on the direct
path or 22 short products on the grouped one.
Holding all other work fixed, the largest saving
under these assumptions is
\[
 \frac{(20-11)3(2359296)}{B+20(3)(2359296)}
 =3.5514\%\quad\text{rounded up}.
\]
Even eliminating these 20 products completely saves
at most 7.892% in that model. If \(B\) alone
takes 4.8552013 ms, the product-count reduction is
worth at most 187.20 microseconds. Extra shifts,
tables and additions can consume it. These figures
are sensitivities, not hardware bounds. No transfer
of the M4 timings into the 116,284-year projection.
The 12 releases, 50% conditional score, TF17 pool,
deeper hazards, setup and full independent replay
are unchanged. Retire the 2+3 product-count route
for this CPU implementation. A larger opportunity
would require reducing the number of primary tests
or the transform work itself.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O1 -fsanitize=undefined -fno-sanitize-recover=all prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticgroup-ub
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticgroup
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticgroup.py
~~~

Both builds and the replay used 4.94 CPU and
5.21 wall seconds on one low-priority M4 thread,
peak RSS 106,266,624 bytes. No GPU, cloud,
target powers or new labels.
