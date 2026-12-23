# Sharing a dyadic inverse across starts

## Protocol · December 20, 2026

Use the [fixed binary line](prime_norm_window_wheel_binaryline.md)
with \(v_j=v_0+2^s t_j\), \(0\le v_0<2^s\), and independent
high words before planting controls. At the physical width
\(s=110729000\). Compare one centered inverse modulo
\(M=2^{a-2+s}\) and a sorted high-word lookup against a
separate centered inverse modulo \(L=2^{2r-6}\) for each start.
Given a supplied admissible vertical energy \(U_y\), invert
\(n+2n^2=F_{\rm common}-U_y\bmod M\). The exact quotient of
\(n+2n^2+U_y-F_{\rm common}\) by \(M\) should identify both
the rank and the required high word. Reject on any mismatch
against direct integer squares, including multiplicity.

Use \((r,a,s)=(18,11,10),(27,17,15)\), 23 ranks per panel,
16 and 108 panels, and 2,048 supplied positive verticals
per range. Plant actual admissible verticals hitting the
first and last ranks with opposite centered signs, a duplicated
high word with a hit, and a negative quotient. Check wrong
centering and losing duplicates. Generate the supplied
verticals and independent reference outside the timed kernels.
Charge preparing the per-panel intercepts or sorting all
high words, clearing and filling the complete count vectors,
every inverse and lookup. Rotate first method over five paired
process-CPU timings. Predict a lower median time with sharing
in both ranges at 108 starts. Report both panel sizes, ranges
of paired ratios, setup assumptions, full resource costs and
the physical coordinate bound. One low-priority M4 thread
under about one CPU second, with no GPU or cloud.

## Result

One common inverse gave **44.35× and 79.59×** the throughput
of separate inversions on the two 108-panel cells, saving
97.74% and 98.74% of their measured CPU time. Each time
below covers all 2,048 supplied verticals across the stated
number of panels. Times are medians in CPU microseconds.
Ratios use paired times, with the full five-pass range.

| \(r\) | Panels | Separate | Shared | Paired speedup | Matched panel hits | Lost by deduplication | Wrong unsigned lift |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 18 | 16 | 188 | 25 | 7.60 (4.92–9.90) | 9 | 2 | 4 |
| 18 | 108 | 1,157 | 26 | 44.35 (28.71–50.13) | 50 | 22 | 23 |
| 27 | 16 | 214 | 17 | 12.59 (10.75–13.44) | 3 | 1 | 2 |
| 27 | 108 | 1,365 | 17 | 79.59 (63.18–80.29) | 3 | 1 | 2 |

All per-panel count vectors matched the direct square counts
on every pass. Direct validation examined 11,681,792 combinations
of supplied vertical, rank and start including the 16-panel
prefixes of the 108-panel runs. There were 32 and 8 negative
quotients respectively. The two planted high words for the
first and last ranks were 94 and 56 on the smaller band,
9,367 and 8,255 on the larger. The first high word was
copied to a second panel. At \(r=27\) all three observed
hits were planted. These sparse timings on small native words
measure the cost of inverse reuse. They do not measure prime
yield or full-width lookup performance.

## Calculation

Let \(F_*=(X+1+D(3+18v_0)-17)/72\),
\(T=2^{w-s}\), \(L=2^{2r-6}=16TM\). For \(y>0\) with
\(y\equiv\pm2\bmod18\), put \(U_y=(y^2-4)/36\). Every
admissible \(x>0\) has one representation as \(3|4n+1|\).
Substitution gives the exact condition
\[
 f(n)+U_y=F_*+M t_j+Li,\qquad f(n)=n+2n^2 .
\]
The difference \(f(n)-f(n')\) equals \(n-n'\) times an odd
integer, so the inverse is unique modulo every power of two.
For both scaled bands \(f(-M/2)=M^2/2-M/2>23L\).
Every possible solution therefore lies in \([-M/2,M/2)\).
If the centered inverse gives \(n\), take the Euclidean
quotient and remainder
\[
     (f(n)+U_y-F_*)/M=16T i+t,\qquad 0\le t<16T.
\]
Because \(F_*<L\), a negative quotient has rank \(-1\).
Discard any out-of-range rank. Find the first matching
high word \(t\) by binary search in the sorted panel list
and emit every tied position. The comparison kernel solves
the rank equation separately modulo \(L\) at each panel,
using the same magnitude bound to reject large roots.

Both kernels use Newton lifting. Starting at \(n=d\),
\(b=1\) for target \(d\), update \(n\) by subtracting
\((f(n)-d)b\), then \(b\) by multiplying it by
\(2-(1+4n)b\) at the new \(n\). When \(n\) and the
inverse derivative \(b\) are correct through \(k\) bits,
the linear residual cancels through \(2k\) bits and the
quadratic term vanishes there. The derivative changes by
a multiple of \(2^k\), so the reciprocal update also
doubles precision. Unsigned 64-bit words suffice for the
low bits in both scaled bands. The pilot checks the exact
quotient and corrects rounded square roots by integer tests.

The [physical proposal](prime_norm_window_wheel_prefix.md)
has \(M=2^{221459963}\), \(T=2^{110732835}\). The same
centered bound holds since \(M^2/2-M/2>524287L\). For
at least \(2^{18}\) ranks the final label exceeds
\(2^{18}X\), requiring over \(2^{166096409}\) verticals
in a literal traversal. Each common lookup would still
require a full-width inverse and square, extraction of a
high word, and matching it to the stored starts. Sharing
the low word also changes panel dependence. The timed
comparison gives no end-to-end search probability or saving.

## Reproduction

The [C pilot](prime_norm_window_wheel_prefixpilot.c) uses
seeds 2026122001 and 2026122002. A separate bit-by-bit
lift selects three real verticals for the endpoint and
negative controls, taking 3,205 and 2,363 trials respectively.
The remaining supplied energies come from a regular grid of
positive \(y\equiv2\bmod18\) within the clip. The inputs
exclude some large \(y\) available only to larger high words.
The comparison is on identical supplied inputs throughout.

~~~sh
/usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_wheel_prefixpilot.c -o /tmp/prime_prefixpilot_orbit
/usr/bin/time -l nice -n 19 /tmp/prime_prefixpilot_orbit
~~~

On Apple M4 with Apple clang 21.0.0, compilation took .10 CPU
and .10 wall seconds at peak RSS 54,902,784 bytes. The run,
including the supplied-input generation and independent
checks, took .02 CPU and .03 wall seconds at 1,523,712
bytes peak RSS. No GPU, cloud or physical labels.
