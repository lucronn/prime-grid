# Timing parity on complete runs of raw ranks

## Protocol · December 20, 2026

Test whether the [Cantor cube](prime_norm_window_wheel_cantor.md)
can return a whole block parity and one odd rank on an odd answer
faster than a shared square table. Require matching parity and
the same rank under deterministic descent on every input. Predict
a lower median CPU time for the cube at 1,024 ranks in **both**
ranges, including an extra comparison charging its deepest path.
Report the smaller sizes regardless of outcome. Reject a
correctness discrepancy, or the timing prediction if either
range fails. This is a kernel comparison with no primality
labels, fitting or ranking.

Use all ranks \(0\le i<B=4^d,\ d=2,3,4,5\) at labels
\[
 17+72[H+8192(8(d-2)+k)+(1+2(k\bmod4))i],
 \quad H\in\{16384,524288\},\quad 0\le k<8 .
\]
The 64 blocks have disjoint ranges. Count positive solutions
of \(x^2+2y^2=N\). Compare a direct integer walk for each label,
a bitset of squares shared by all ranks, and the cube evaluated
by toggling shifted squares and looking up the doubled terms.
Give all three the same residue restrictions from \(N\bmod72\).
Include setup, clearing, all coefficient calls and decoding.
Compare each individual count with the walk. Replace XOR by
OR as a negative control and check its effect on the parity.

For an odd block, examine quarter parities in increasing order,
inferring an odd fourth if the first three are even. Recurse
until the chosen rank is known. Direct methods can reuse their
complete rank vectors. Additionally time a padded cube traversal
computing three child queries at every depth and following the
last quarter, to charge the maximum query count and largest
possible endpoints. Report this separate synthetic workload
even on even inputs. Use five process-CPU passes of eight blocks
per cell, rotating method order. Report medians and ranges of
paired ratios. One low-priority M4 thread, no GPU or cloud.

## Follow-up protocol after the first timing

The initial paired ratios at 1,024 ranks exceed 23 for both
ranges. Challenge the comparison with a contiguous-run algorithm
that needs no cube. For each admissible \(y\), count triangular
numbers between two moving endpoints in one residue modulo the
compressed stride. Sweep \(y\) downwards and toggle that residue
when a triangular number enters or leaves. Predict this will
beat the cube at 1,024 on both ranges for the actual and padded
paths. Reject on any parity, rank or call-count discrepancy or
if either median timing comparison fails. Use the same blocks
again as a paired engineering check of the same arithmetic.
The new control uses a single machine word for strides through
seven. Its large-stride cost needs separate analysis.

## Results

At 1,024 ranks the cube saved **95.66% and 95.98%** of the
shared square table's time on the two ranges. The follow-up
interval sweep saved another **69.41% and 73.65%** relative
to the cube in a separate paired run. Both predictions passed.
The sweep used the short stride and the absence of holes.
At the physical input width all three producers have prohibitive
explicit loops.

The first timing gave the following medians in CPU microseconds
per block of \(B\) ranks. Each paired ratio is the median of
five ratios of eight-block times, with the observed range in
parentheses. “Padded” charges the full three-child traversal
at every depth, even when the top answer is zero. This counts
the most coefficient calls and uses the rightmost possible
parent at every level. Cache and scheduling effects can still
change individual timings.

| Range | B | Walk | Shared | Cube | Padded cube | Shared / cube | Shared / padded cube |
|---|---:|---:|---:|---:|---:|---:|---:|
| Low | 16 | 5.250 | 5.125 | 2.250 | 4.500 | 2.28 (2.16–2.39) | 1.14 (1.11–1.19) |
| Low | 64 | 34.500 | 31.625 | 5.000 | 13.250 | 6.33 (6.07–6.49) | 2.36 (2.35–2.39) |
| Low | 256 | 182.625 | 158.250 | 11.000 | 31.000 | 14.41 (13.56–14.55) | 5.10 (5.06–5.13) |
| Low | 1,024 | 841.000 | 741.625 | 32.375 | 67.000 | 23.04 (22.72–23.38) | 11.08 (11.01–11.17) |
| High | 16 | 18.750 | 18.000 | 8.125 | 17.625 | 2.23 (2.22–2.27) | 1.02 (1.00–1.06) |
| High | 64 | 81.500 | 74.375 | 12.625 | 34.875 | 5.94 (5.72–6.00) | 2.16 (2.06–2.18) |
| High | 256 | 346.000 | 310.500 | 28.500 | 63.750 | 10.75 (4.30–11.04) | 4.88 (4.73–5.32) |
| High | 1,024 | 1,430.250 | 1,284.500 | 52.500 | 122.875 | 24.87 (24.45–28.14) | 10.48 (10.20–12.55) |

The follow-up used the same clock and definitions. Timings
are in CPU microseconds per block. These are observed timing
ranges on fixed synthetic inputs. They do not establish
statistical uncertainty for other strides, masks or sizes.

| Range | B | Cube | Sweep | Padded cube | Padded sweep | Cube / sweep | Padded cube / padded sweep |
|---|---:|---:|---:|---:|---:|---:|---:|
| Low | 16 | 2.375 | 1.750 | 4.500 | 4.125 | 1.43 (0.83–1.50) | 1.12 (0.67–1.32) |
| Low | 64 | 5.000 | 2.375 | 13.500 | 8.375 | 2.11 (1.95–2.22) | 1.61 (1.36–1.66) |
| Low | 256 | 11.000 | 3.375 | 31.000 | 14.750 | 3.26 (2.84–3.42) | 2.12 (1.82–2.25) |
| Low | 1,024 | 32.250 | 9.750 | 67.875 | 25.250 | 3.27 (2.14–4.23) | 2.62 (2.17–3.12) |
| High | 16 | 8.125 | 5.250 | 17.500 | 12.500 | 1.55 (1.41–1.59) | 1.40 (1.29–1.41) |
| High | 64 | 12.250 | 5.750 | 33.875 | 19.625 | 2.11 (1.88–2.17) | 1.73 (1.50–1.76) |
| High | 256 | 28.125 | 10.625 | 64.000 | 30.125 | 2.62 (1.81–2.91) | 2.12 (1.69–2.20) |
| High | 1,024 | 51.000 | 13.375 | 120.375 | 39.500 | 3.79 (2.29–4.05) | 3.02 (2.30–3.22) |

The direct walk and table agreed on **21,760 individual counts**
from 1,179,665 to 19,979,801 and 37,748,753 to 56,548,889.
Of those, 4,247 had odd count and 4,624 had more than one
representation. All methods agreed on all 64 parities and
the 27 returned ranks. The cube and sweep made the same 248
adaptive coefficient calls in total. Across the eight cells
in row order the calls were 24, 22, 25, 48, 23, 24, 36, 46.
The padded workload required 736 calls. Its accumulated XOR
is the parity of the final rank, which the direct counts
confirmed. Replacing bit toggles by OR in the first factor
changed 18 whole-block answers. The odd labels are possible
prime locations and still require proof.

## Arithmetic and scaling

Checking all \(72^2\) residue pairs shows that
\(x^2+2y^2\equiv17\bmod72\) exactly when \(x\equiv3\bmod6\)
and \(y\equiv\pm2\bmod18\). Write \(x=6j+3\), \(j\ge0\),
and put
\[
 T_j=(x^2-9)/72=j(j+1)/2,\qquad U_y=(2y^2-8)/72.
\]
For labels \(17+72(f+iL)\), set \(m=f+(B-1)L\). The direct
walk moves \(x\) down as \(y\) increases. The shared table
stores one bit per index through \(m\) for membership in
\(\{T_j\}\), then tests \(f+iL-U_y\) per rank and allowed \(y\).

Let \(A\) consist of the integers with \(d\) base-four digits
all zero or one. The cube toggles a bit for every \(T_j+aL\),
\(a\in A\), through \(m\). It XORs the bits at
\(m-U_y-2bL\) for \(b\in A\) with nonnegative index. Each
\(a+2b\) has a unique decomposition since the two digits
give distinct low and high bits in every base-four place.
Thus the lookup sums the desired counts in reverse order.
Each query includes rebuilding the shifts and clearing the
table. With \(D=1+3d\), descent uses at most \(D\) queries
and at most
\[
 \sqrt B+3\sum_{i=1}^d\sqrt B/2^i=4\sqrt B-3
\]
translates on each side. At 1,024 this gives 16 queries and
125 translates. The bound covers odd and even branches.

For the sweep, decrease \(y\) through its admissible values.
Maintain the parity of the number of \(T_j\)'s in each class
modulo \(L\) in the interval \([f-U_y,m-U_y]\). Both endpoints
increase monotonically. A triangular number enters from the
right and leaves on the left at most once. Exactly the class
\((m-U_y)\bmod L\) contributes for this \(y\), since every
rank of the progression is present. Each sweep takes
\(O(\sqrt m)\) arithmetic steps and \(L\) bits in a direct
table. The pilot uses one word. A dictionary of residues could
store the classes present in a very wide interval. Producing
them by this sweep still requires enumerating the coordinates.

On the [physical affine labels](prime_norm_window_wheel_twooffsets.md),
even the first label exceeds \(X=2^{332192808}\). The compressed
square bitmap alone needs more than \(2^{332192798}\) bytes
per live copy. In one query the sweep visits over
\(2^{166096400}\) positive \(y\)'s, using
\(\sqrt{X/2}/9-2\) as a lower bound. For the cube, even
after the largest shift on either side the endpoint is at
least the first label. Thus each left translate enumerates
over \(2^{166096401}\) positive \(x\)'s and each doubled
translate over \(2^{166096400}\) positive \(y\)'s. These
are lower bounds for the tested implementations before any
proof costs. Actual compacted and shuffled blocks also have
holes. The next useful comparison needs an implicit
coefficient computation with a cost bound on gapped ranks.

## Reproduction

The [native pilot](prime_norm_window_wheel_cantorpilot.c) uses
the same direct and shared controls in both passes. The final
version includes the sweep. First compilation and run used
.13 and .29 CPU seconds, .20 and .30 wall seconds, with peak
RSS 56,393,728 and 1,589,248 bytes. The follow-up used .14
and .30 CPU seconds, .14 and .31 wall seconds, with peak RSS
57,524,224 and 1,572,864 bytes. The two builds and runs used
.86 CPU seconds and .95 wall seconds in total on Apple M4,
Apple clang 21.0.0. The follow-up digest was 276690.

~~~sh
/usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_wheel_cantorpilot.c -o /tmp/prime_cantorpilot_orbit
/usr/bin/time -l nice -n 19 /tmp/prime_cantorpilot_orbit
~~~

## Wide-stride holdout protocol

Use new disjoint ranges with compressed origins \(2^{20}\)
and \(2^{24}\), \(d=3,4,5\), two blocks per cell starting at
the origin plus \(16d+k\), \(k=0,1\), and compressed stride
\(L=12289\). Starts differ modulo \(L\) within each range.
The actual step \(72L\) exceeds 19 times the largest square
root in this holdout. The involution \(j\mapsto L-1-j\)
preserves \(T_j\bmod L\), with one fixed point, so at least
6,144 classes are vacant. Use a dense table of
\(\lceil L/64\rceil=193\) machine words, charging the clear
on every sweep. Compare the cube and the sweep on both actual
and padded paths. Check every block against direct counts.
Predict a faster sweep for 1,024 ranks in both ranges on both
paths. Reject a mismatch or any nonpositive median time saving
in those four comparisons. Use three alternating paired passes.

## Wide-stride result

The sweep passed the four comparisons. For 1,024 ranks the
median paired time savings against the cube were **77.12% and
76.92%** on the actual paths and **75.75% and 75.77%** on the
padded paths. Both compared methods agreed with direct counting
on the twelve requested answers and six returned odd ranks,
using 5,376 direct counts. Adaptive calls by cell in the order
below were 9, 2, 21, 8, 2, 21. Each 256-rank cell contained
two even blocks, accounting for its short adaptive timing.

| Origin | B | Cube µs | Sweep µs | Padded cube µs | Padded sweep µs | Cube / sweep | Padded cube / padded sweep |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(2^{20}\) | 64 | 32.5 | 20.5 | 79.0 | 41.5 | 1.59 (1.12–1.85) | 1.90 (1.50–1.94) |
| \(2^{20}\) | 256 | 45.0 | 6.0 | 225.0 | 84.5 | 7.50 (4.63–7.83) | 2.59 (1.96–2.90) |
| \(2^{20}\) | 1,024 | 381.5 | 86.5 | 778.5 | 189.0 | 4.37 (3.71–4.95) | 4.12 (3.34–4.34) |
| \(2^{24}\) | 64 | 161.0 | 60.5 | 365.0 | 140.5 | 2.64 (2.21–2.88) | 2.60 (2.31–2.66) |
| \(2^{24}\) | 256 | 115.0 | 14.0 | 640.5 | 230.0 | 8.14 (5.57–8.21) | 2.70 (2.48–3.37) |
| \(2^{24}\) | 1,024 | 824.0 | 188.0 | 1,252.0 | 303.5 | 4.33 (3.76–4.67) | 4.13 (3.94–4.33) |

At the largest label \(2{,}113{,}123{,}985\), the actual step
884,808 was \(19.2480\sqrt N\). The sweep cleared 1,544 bytes
per query. The largest cube table cleared 3,668,624 bytes.
At the physical stride \(18DP(1+2(t+b))\) the compressed
stride is \(DP(1+2(t+b))/4\), so the direct sweep table
alone exceeds \(2^{110730960}\) bytes even using only
\(D=2^{110730965}\) and \(P>1\). The holdout probes the
large-stride geometry where the workspace still fits in cache.

Compile with the command above and run the second mode.

~~~sh
/usr/bin/time -l nice -n 19 /tmp/prime_cantorpilot_orbit --wide
~~~

The added build, wide run and original-input replay used
.14, .08 and .31 CPU seconds and .16, .08 and .32 wall
seconds, with peak RSS 58,179,584, 5,160,960 and 1,589,248
bytes. The digests were 42426 and 276690. All three builds
and four runs together took **1.39 CPU and 1.51 wall seconds**.
