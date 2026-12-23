# Shorter rounding tables for the signed GFN square

## Protocol · December 21, 2026

The [signed guard](gfn_pair_envelope.md) established the
incident budget for independent 16-bit draws. The
[short polynomial table](gfn_dither_table.md) covered
the earlier parity-assisted lift with different fields
and a larger guard. Test two replacements for signed
rounding. Both must use fresh independent seed words
after freezing a mathematical input on every attempt,
including retries. Require a uniform probability bound
below \(2\cdot10^{-11}\) per span, covering both signs,
all coefficients, first guard failure along each true
trajectory and all 683 starts. Keep the original
deterministic proof, recovery and audit paths.

* For \(g=128,256\) use groups with equal index modulo
  \(n/g\). Independent polynomials over the 256-element
  field supply the two bytes in each group. Try four
  and six coefficients respectively. Bound the moment
  generating function for each pair of groups by matching
  low moments, allowing individual groups to pair with
  themselves. Check negative unit, ties and diagonal
  terms. Require the reduced-word expansion to agree with
  ordinary evaluation over an entire physical table and
  check the scalar cost and virtual device instructions.
* For a single polynomial at all positions, match even
  moments of the worst perturbed pair contributions by
  coefficient extraction. Test degrees through 255 and
  determine the least even moment certified under these
  bounds. Compare uniform 16-bit marginals and the earlier
  prime-field binning. Test a small field exhaustively,
  including loss of independence after dropping a word.
* Obtain independent calculations for each risk bound.
  Reuse the delivery quotas only if all original per-span
  assumptions hold. Estimate the maximum fee saving using
  the existing matched shift-four price. A T4 measurement
  of total preparation and expansion with checks is needed
  for time credit. The concurrent search-list transfer
  uses the original 4 MiB tables.

## A bound on each perturbed pair

Use the signed envelope notation \(n=2^{21}, L=65536\),
digit radix \(C=B^4\), and its range \([C_0,C_1]\).
Write \(m=1+2^{-19}+64002/C_0\). A canonical digit x
gives the ideal normalized error
\(Y=x/C-\lfloor x/C+U\rfloor\) and the set A of all errors
under a perturbation of magnitude at most \(m-1\) inside
the floor. Since \(2(m-1)<1/L\), at most one draw can
give more than one possible floor. Denote the corresponding
indicator by I. The incoming carry adds at most \(1/C\)
to a digit after choosing an element of A.

Use \(\rho=1/L\) for uniform 16-bit draws. Also allow
\(\rho=1/L+1/q\) with \(q=2130706433\) for the
[earlier binned field](gfn_dither_table.md).
For \(r=\{x/C\}\), Y is r minus a Bernoulli variable with
probability p satisfying \(0\le r-p\le\rho\), including
\(x=-1\) where \(r=1-1/C\). Thus
\[
 |\mathbb E Y|\le\rho,\quad
 \mathbb E |Y|\le 2r(1-r)+\rho\le 1/2+\rho,\quad
 \mathbb E Y^2\le1/4+\rho^2,\quad \mathbb E I\le\rho .
\]
For the second moment, complete the square in
\(r(1-r)+(2r-1)(r-p)\).

Fix a convolution coefficient k and one direction of
deviation. Pair positions by \(i\mapsto k-i\bmod n\).
Remove at most two diagonals. For each other unordered
pair let X be the largest \(\sigma ab\) over \(a\in A_i\)
and \(b\in A_j\), with \(\sigma\) including the wrap and
direction signs. The new estimate uses
\[
 |ab-Y_iY_j|\le I_i|Y_j|+I_j|Y_i|+I_i I_j .
\]
Independence of just these two coordinates gives
\(\left|\mathbb E X\right|\le\gamma=\rho+4\rho^2\).
This halves the leading allowance in the existing signed
bound. Also \(a^2\le Y_i^2+m^2 I_i\). Consequently
\(Z=2(X-\mathbb E X)\) satisfies
\[
 |Z|\le 2(m^2+\gamma)< b=2.00004,\quad
 \mathbb E Z^2\le4(1/4+\rho^2+m^2\rho)^2<v=.250031 .
\]
The [rational check](gfn_grouped_draw.py) verifies that
exceeding the guard in that direction requires
\[
 \sum Z \ge .495 Q/C_1^2-2m^2-n\gamma
               -n(2m/C_0+1/C_0^2)>T=5388.17 .
\]
The maximum within each pair permits implementation
errors chosen using the entire table. Only the reference
trajectory needs fixing before the draw. The existing
first-failure and conditional incident argument then
applies without independence across time.

## Matching a finite number of moments

Suppose c disjoint pair contributions are independent
through order d. Through degree d their sum has the same
moments as in the fully independent model. A centered
summand has absolute moments bounded by \(vb^{j-2}\)
for \(j\ge2\). Taking coefficientwise absolute bounds on
the exponential generating functions gives
\[
 M_j(c)=j![z^j]\exp\{cv(e^{bz}-1-bz)/b^2\}.
\]
Indeed each factor is bounded coefficientwise by one
plus the indicated series with c equal to one. The
exponential dominates its linear truncation since the
majorizing series has nonnegative coefficients. Use
\(M_0=1,M_1=0\) and differentiate to get
\[
 M_j=cv\sum_{i=0}^{j-2}\binom{j-1}{i} b^{j-i-2}M_i .
\]
Only the coefficients up to the available independence
are used.

## Independent groups

Put \(G=n/g\) and group indices by their residue modulo G.
For each group draw d independent 16-bit words. Each byte
lane supplies a uniform polynomial of degree at most
\(d-1\) over the field with 256 elements. Evaluate at
the g distinct byte values \(0,\ldots,g-1\), in order of
increasing index within a group. Uniform coefficients
include zero. The Vandermonde property gives independent
uniform values on any d positions.

The involution on indices descends to the same involution
on group labels. Two distinct groups paired with each other
give g contributions independent through order d, since
any d of their pairs use d positions from each group.
At most two groups map to themselves, by \(2i=k\bmod G\).
After removing diagonals each has at most \(g/2\)
contributions with at least pairwise independence. The
different group orbits are independent.

Define \(\phi_d(x)=\sum_{j\ge0}x^j/(j+d)!\). This function
is increasing for all real x by the integral remainder
formula for the exponential. For even d and \(t=1/50\),
an orbit sum S of c centered contributions therefore has
\[
 \log\mathbb E e^{tS}\le H(c,d)=
 \sum_{j=2}^{d-1}M_j(c)t^j/j!
       + M_d(c)t^d\phi_d(tcb).
\]
This follows by using the true Taylor remainder
\((tS)^d\phi_d(tS)\), then \(\log u\le u-1\).
For a self group use \(H(g/2,2)\). The verifier sums
through term 40 in each remainder and bounds the tail
by a geometric progression. For the full coefficient
use the lower exponent
\(tT-(G/2)H(g,d)-2H(g/2,2)\), overcounting the
ordinary orbits when self groups exist. Multiply its
negative exponential by \(2n(2^{20}+683)\) for the span.
A positive Taylor sum through term 130 lower bounds the
denominator after rounding the exponent down.

| Positions g | Words d | Fresh bytes | Exponent above | Span risk below |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 4 | 131,072 | 53.842 | 1.821 × 10⁻¹¹ |
| 256 | 6 | 98,304 | 54.093 | 1.417 × 10⁻¹¹ |

An independent calculation using falling factorials
for the distinct indices gave respective upper bounds
of \(1.81\cdot10^{-11}\) and \(1.42\cdot10^{-11}\).
Both constructions fit the signed span allowance and
retain the original delivery calculation conditional on
the same incident laws. Grouping consecutive positions
would require a different dependency calculation.

## One polynomial over the whole table

With \(2r\)-wise independent draws, any r disjoint pairs
are independent. For even r the span bound becomes
\(2n(2^{20}+683)M_r(n/2)/T^r\). The common rational
majorant gives \(2.245\cdot10^{-11}\) rounded up at
r=88, \(1.821\cdot10^{-11}\) at r=90 and
\(7.206\cdot10^{-12}\) at r=110. All even orders through
88 miss the target using this bound. An independent
count of set partitions without singleton blocks, with
tighter rounding, reproduced the first pass at 90.

Thus 180 independent coefficients over the field of
\(2^{21}\) elements, evaluated at all distinct points
and projected onto 16 fixed independent binary coordinates,
need only 3,780 bits, or **473 bytes** after discarding four
bits. Alternatively the earlier binned prime-field sampler
can take 216 proposals for 180 accepted coefficients,
using 864 bytes. Exhaustion in a span costs at most
\(683\binom{216}{37}/128^{37}<4.81\cdot10^{-34}\).
These are existence and sampling bounds. The measured
implementations use independent groups.

A four-element field control enumerated all assignments
for the four coordinates with fractional errors at ties,
including the negative unit. Four coefficients recovered
the direct self-group second and paired-group fourth
moments, 25,724 and 11,214,715,536 in scaled units.
Three coefficients gave 23,220 and 11,141,062,032.
The rational and small-field run took .77 CPU / .81
wall seconds on one M4 thread, peak RSS 69,844,992 bytes.

## Expansion and timing

The [expander](gfn_draw_expand.cuh) reduces byte products
modulo \(X^8+X^4+X^3+X^2+1\). The coordinate powers 1, 2
and 4 are linear in the input bits. Powers 3 and 5 are
quadratic. Precompute the linear and mixed differences
once per column, then emit each half by changing only
the constant and linear terms. The host stages 32 columns
at once. The GPU layout uses one column per thread with
contiguous writes across threads. The [replay](gfn_draw_expand.py)
checked all 65,536 scalar products by row permutations and
4,194,304 outputs by independent polynomial long division
and Horner evaluation. The untiled and tiled outputs agreed
including isolated input bits and a changed high byte.

Clang's virtual device code used 649 and 1,531 instructions
per group respectively, 10,633,216 and 12,541,952 per
table, with no local accesses or calls. The physical-width
[connected host check](gfn_pair_connected_test.cpp) used
128 at shift one and 256 at shift four. Deterministic seed
fixtures passed all nine exports, both wrap and damage
controls, and the independent series after a tripled and
a plain square on each base. Time 14.10 CPU / 14.73 wall
seconds, peak RSS 369,328,128 bytes.

For actual fresh input, use one open OS random source,
one preallocated output, one warmup for each path and all
six timing orders twice. Include partial reads and expansion,
then consume every output word outside the timer. On one
low-priority M4 thread the three paths gave the following.

| Method | Twelve tables, ms | Median ms | Maximum ms | Time saved | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full 4 MiB | 86.961252 | 7.263188 | 7.485458 | 0% | 1.000× |
| 128 KiB seed | 17.895749 | 1.468938 | 1.739291 | 79.4210% | 4.859× |
| 96 KiB seed | 22.433709 | 1.867667 | 1.943334 | 74.2026% | 3.876× |

Each grouped method won 12 of 12 paired timings. The full
validation, compilation and timing run used 1.40 CPU /
1.63 wall seconds and peak RSS 119,799,808 bytes. These
times cover Mac table preparation only. The nominal
shift-four model charges
\(683(318\cdot1653856+1.05\cdot3289210)\) preparations.
One millisecond saved in the billed rate buys 11.45735
T4-years. The entire 23.203218 ms draw and refresh allowance
is 265.85 T4-years, an upper ceiling even with instantaneous
generation. Keep the existing price until matched device
measurements include generation, upload, expansion and
refresh. Test the 128 KiB variant first.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_grouped_draw.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_draw_expand.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded.py --only grouped
~~~

## Prespecified device check

Use a single zero-balance T4 assignment with a 110-second
work limit after both search-list jobs release. Choose
128 as the primary arm by the Mac result. Test 256 as a
secondary arm even if it uses fewer input bytes. Reuse
the signed shift-four refresh at d = 55,826,137,939.
Freeze a full image with digit \(C/2+1\) in every slot.
From the exact six-field CRT weights and the rounded
52-bit fixed-point projection, the first draw giving
outgoing one is 32,769. Test every 16-bit threshold
input locally and require every device output to agree
in all eleven fields under the negative wrap. Check the
expanded tables against CPU expansion and inject damage.

Use one warmup for each arm followed by all six orders
twice. Measure from the start of the Linux random read
through host-to-device upload, generation on device for
the two short inputs, signed refresh and final synchronization.
Keep independent checks outside the timer. Require the
primary arm to improve total and peak times, both halves,
and all three positions in the order, with at least
10 paired wins out of 12. For an isolated sensitivity
take the highest of its absolute peak, its mean and
peak ratios applied to the previous charge, and a
floor of the older 10 ms refresh allowance. Keep separate
the test using structured digits and the paired arithmetic
trials using the original random source. Joint confirmation
needs both changes on the same continuous exponent path.

The [seven-file trial](gfn_draw_t4.py) has sorted JSON
source manifest SHA-256
`662ceca554f172a8ce6b659507a820b89a7166858e75405eafbab05343b365c6`.
The generated C++ outgoing function passed all 65,536
threshold comparisons under UBSan. Clang checked host
and device syntax for the full CUDA source using a
temporary runtime declaration header.

## Transfer to the original parity-assisted square

The same random inputs work with the [original eleven
fields and parity](gfn_dither.md). This makes the
preparation change testable even if one retains the
original transform. For its product \(Q_0\), guard
\(.95Q_0\), and the same digit limits \(C_0,C_1\),
use \(m=1+2^{-19}+46001/C_0\). This is smaller than
the m used in the signed moment estimates, so the same
v and b apply. The [refresh](gfn_dither_refresh.py)
satisfies the original error bound including the
omitted predecessor. Direct substitution gives
\[
 .95Q_0/C_1^2-2m^2-n(\rho+4\rho^2)-n(2m/C_0+1/C_0^2)>7437
\]
for uniform words. Keep the exact left-hand side in
the exponent calculation. The arithmetic guarantee
requires the original protected decoder and parity word.

Count every starting image and step in the original two
million jobs plus four million retry spans. This gives
\(H=671017100000000\) states. Multiply the tail by
\(2nH\), using the first 221 terms of the exponential
series in the denominator after rounding the exponent
down to the nearest .001. Only the proof parameter t
changes. The sampler uses the same independent seeds.

| Group | t | Exponent above | Entire campaign arithmetic risk below |
| ---: | ---: | ---: | ---: |
| 128 | .025 | 99.352 | \(2.002\cdot10^{-22}\) |
| 256 | .026 | 100.855 | \(4.453\cdot10^{-23}\) |

An independent calculation using the larger signed m
and .025 for both groups bounded these risks by
\(2.002\cdot10^{-22}\) and \(4.557\cdot10^{-23}\).
These fit the earlier \(1.093\cdot10^{-20}\) rational
allowance. The bounds concern clean arithmetic at fixed
inputs. Other incidents and recovery retain their earlier
assumptions. The extended rational replay took .66 CPU /
.73 wall seconds on one M4 thread. The device trial
above uses the signed refresh. A separate time measurement
is needed for the original parity-assisted path.

## Recovery after a failed launch

The first zero-balance lease
`0cfce10303624fd58a2c27268684c45b` failed during
setup. After the launch response timed out, the
same-runtime poll found no driver log. The lease
closed idle after 45.473 seconds with three meter
checks, zero metered CU and no report or timing rows.
For one recovery, require an idle zero-balance account
and shorten the supervised window to 64 seconds. The
failed lease plus the new work window fit the original
110 seconds. Keep the same watchdog, payload, input,
timing orders and acceptance criteria. Count the first
returned device result regardless of outcome.

## Observed T4 preparation time

The [paired device test](gfn_draw_trial.cu) returned its
report after 19.447 s of the 64 s window. Build time was
5.430 s and the trial took 4.255 s. The lease closed idle
at 19.999 s with five successful checks, a maximum 1.32
CU/hour and .007333 estimated CU. The failed lease had
.016673 estimated CU. Both closed with zero metered CU.
The successful report SHA-256 was
`84af1d62948a4e2a1944231609963bca927679ae7493d0b3e0dcd626e4c8704e`.

| Input | Total of 12, ms | Median ms | Maximum ms | Reduction | Speedup | Wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full 4 MiB | 184.912131 | 13.662416 | 19.708633 | 0% | 1× | |
| 128 KiB, primary | 15.965745 | 1.312515 | 1.480851 | 91.365767% | 11.581804× | 12/12 |
| 96 KiB, secondary | 14.668431 | 1.180720 | 1.432313 | 92.067351% | 12.606129× | 12/12 |

Both grouped paths passed the peak, half, position and
win checks. The primary first and second six totals were
8.287100 and 7.678645 ms against 103.483559 and
81.428572 ms. Its first, middle and last position totals
were 5.467032, 5.269337 and 5.229376 ms against
65.028197, 57.781199 and 62.102735 ms. The exact image
and table checks ran after all 39 preparations including
warmups. Host perturbations of a table and image word
were caught on each arm.

The [offline verifier](gfn_draw_timing.py) accepted the
pinned source manifest, toolchain, zero-balance receipts,
actual work window, order, timings and wall bound.
Synthetic tests exercised six gate outcomes and rejected
40 altered records. Two additional copies with shortened
and overlong windows were rejected.

An independent decimal calculation from the raw rows
reproduced the totals, medians, peaks and charge. The
96 KiB variant beat 128 KiB in 11 of 12 timings. The
primary comparison remains 128 KiB against the full table.

For either grouped path the 10 ms floor dominates every
measured rate and ratio. The isolated sensitivity at
361,566,457,015.5 weighted preparations is **151.274
T4-years**, .129% of the [revised nominal rounded cost](gfn_grid_trial.md).
The observation covers one T4 and one fixed structured
input. Both the original and rounded algorithms can
use short seeds. An improvement obtained by both leaves
their relative cost gap in years unchanged. Do not add
this projection to the arithmetic results until a
continuous mixed trajectory tests both paths under the
same preparation and verification schedule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_draw_timing.py 7ead09b02eed4e0bb8a3e68613c10a7f
~~~
