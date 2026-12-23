# One match pass for a vector of norm counts

## Protocol · December 20, 2026

Test whether the [moving interval](prime_norm_window_wheel_cantorpilot.md)
can emit every positive representation count on a panel at lower
cost than reading its classes separately. As \(y\) decreases,
insert each newly eligible triangular number at the front of a
chain indexed by its residue. Traverse the requested chain only
down to the first expired entry. Each live match supplies a
rank and increments its integer count. Test collisions by
dropping all but the newest match as a negative control.

Use \(N_i=17+72(f+iL)\) on 32 panels. In order take the four
\((f_{\rm base},L)\) pairs \((2^{18},32),(2^{21},96)\),
\((6144,12288),(12288,24576)\). For each take lengths
\(H=251,1021\) and four panels in each cell. Add the global
zero-based panel index to each base. The panels have distinct
residues modulo 32 in compressed units. The latter two cells
per length model the [zero initial quotient](prime_norm_window_wheel_dissect.md).
Use \(m=31\) classes throughout, then check \(m=163\) on
both long wide-stride cells.

1. Request every initial class parity, then recover from the
   first odd class by querying the smaller half recursively.
   Separately time the adaptive final-panel schedule, stopping
   early and peeling the final class before its first query.
   Give each implementation identical panel and query inputs.
2. Compare the streamed count vector, the direct integer walk
   per label, a shared square bitmap scanned per label, and
   a fresh interval parity sweep per query. Give the latter
   direct walks at four or fewer ranks. Include table setup,
   all matches, class reads, decisions and recovery. Verify
   exact vectors, all answers and the rank, including the
   even case. Reject on any discrepancy. Count every input
   and true match, including repeats.
3. Predict that on every 1,021-rank cell at \(m=31\) the
   streamed method beats both full-count controls and the
   per-query sweep on the all-class workload. Charge the
   adaptive schedule separately, including cases where
   recomputing only the requested answers may cost less.
   Report five paired process-CPU passes over each fixed
   four-panel cell, rotating method order. No training,
   prime labels or GPU. Use a low-priority M4 thread and
   less than two CPU seconds.

## Result

The single pass recovered **20,352 exact counts**. On 1,021
ranks and 31 full classes it saved 94.79–96.60% of the time
of the separate sweeps, including recovery. The two 163-class
wide-stride comparisons saved 99.42% and 99.16%. With the
adaptive stop those last two savings fell to 86.72% and
75.93%. The direct walk and shared square table were slower
on every preregistered primary comparison.

The [program](prime_norm_window_wheel_sharedpilot.c) ran each
schedule on identical labels across methods. Times below are
median CPU microseconds per panel, including setup and decoding.
The last column gives the median of the five paired ratios
of separate-sweep time to stream time, with observed range.
Each timing spans four panels. Short timings are sensitive
to clock granularity and cache state. The observed ranges
describe repeated passes on those four inputs.

### Every initial class followed by recovery

| \(L\) | \(H\) | \(m\) | Walk | Bitmap | Stream | Separate | Paired speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 251 | 31 | 300.50 | 261.50 | 2.00 | 82.50 | 38.75 (16.32–41.25) |
| 32 | 1,021 | 31 | 923.75 | 772.50 | 2.50 | 66.25 | 26.50 (14.70–29.38) |
| 96 | 251 | 31 | 572.25 | 518.75 | 4.25 | 163.50 | 38.53 (17.62–58.55) |
| 96 | 1,021 | 31 | 2,391.00 | 2,146.50 | 6.25 | 177.75 | 28.68 (14.35–44.19) |
| 12,288 | 251 | 31 | 535.00 | 444.75 | 9.25 | 179.75 | 21.22 (19.43–33.10) |
| 12,288 | 1,021 | 31 | 4,096.75 | 3,547.25 | 17.75 | 345.50 | 19.18 (15.98–27.64) |
| 24,576 | 251 | 31 | 707.50 | 610.50 | 6.75 | 238.25 | 35.26 (23.28–39.83) |
| 24,576 | 1,021 | 31 | 5,672.00 | 4,976.75 | 16.50 | 492.00 | 29.44 (20.04–36.56) |
| 12,288 | 1,021 | 163 | 4,030.00 | 3,454.25 | 13.00 | 2,135.25 | 171.46 (123.78–177.00) |
| 24,576 | 1,021 | 163 | 5,592.00 | 4,941.50 | 25.50 | 2,996.75 | 119.44 (113.31–161.64) |

### Adaptive final-panel schedule

| \(L\) | \(H\) | \(m\) | Walk | Bitmap | Stream | Separate | Paired speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 251 | 31 | 259.25 | 227.25 | 1.50 | 15.50 | 10.83 (8.86–11.80) |
| 32 | 1,021 | 31 | 841.50 | 716.50 | 1.75 | 12.25 | 7.29 (7.00–8.00) |
| 96 | 251 | 31 | 593.00 | 514.50 | 4.50 | 26.50 | 6.61 (2.83–9.64) |
| 96 | 1,021 | 31 | 2,407.00 | 2,156.75 | 3.50 | 40.75 | 10.86 (4.19–11.64) |
| 12,288 | 251 | 31 | 520.25 | 435.75 | 3.75 | 27.25 | 6.80 (6.19–7.40) |
| 12,288 | 1,021 | 31 | 4,020.25 | 3,437.25 | 16.25 | 79.00 | 4.86 (4.40–6.44) |
| 24,576 | 251 | 31 | 702.25 | 611.50 | 5.75 | 31.25 | 5.26 (4.96–5.68) |
| 24,576 | 1,021 | 31 | 5,747.75 | 5,031.25 | 16.50 | 97.00 | 5.88 (4.28–8.00) |
| 12,288 | 1,021 | 163 | 4,027.00 | 3,496.25 | 8.50 | 62.50 | 7.53 (5.02–8.93) |
| 24,576 | 1,021 | 163 | 5,642.50 | 4,923.00 | 14.50 | 60.25 | 4.16 (2.57–5.23) |

## Arithmetic and cost

Put \(a=f+(H-1)L\). The residue test from the previous pilot
restricts \(x=6j+3\) and \(y\equiv\pm2\bmod18\), both positive.
It remains to count each pair with
\[
 T_j+U_y=f+iL,\qquad T_j=j(j+1)/2,\quad U_y=(2y^2-8)/72 .
\]
For each admissible \(y\) in decreasing order insert all new
\(T_j\le a-U_y\) in increasing order of \(j\), each at the
head of its chain modulo \(L\). Traverse only the chain for
\((a-U_y)\bmod L\). Its triangular numbers strictly decrease.
The first one below \(f-U_y\) ends the traversal. Each earlier
one increments exactly one counter at
\[
                    i=H-1-(a-U_y-T_j)/L .
\]
This quotient is a nonnegative integer in \([0,H-1]\) before
the subtraction. Conversely every representation is scanned
at its unique \(y\) because its \(T_j\) was already inserted
and still lies in the interval. Deleting expired entries is
unnecessary. At most one failed comparison occurs per row.

Let \(n_x,n_y\) count the admissible coordinates through
the last label, \(Z\) the total number of representations
and \(V\) the total requested rank visits including recovery.
The direct-address implementation uses
\[
 O(L+H+n_x+n_y+Z+V)
\]
small-word operations, including zeroing the heads and counts.
The full-class schedule has \(V\le H+\lceil H/m\rceil-1\).
On the adaptive final panel \(V\le H\). This incarnation
stores \(L+n_x+H\) integers plus a reply trace. The largest
input used 24,576 heads, 7,082 predecessor indices and 1,021
counters. The shared bitmap control cleared 3,134,984 bytes
there. A sorted alternative stores \((T_j\bmod L,j)\) in
key and index order and uses binary searches for the two
interval ends on each row. It avoids dense heads at
\(O((n_x+n_y)\log(2+n_x)+Z+H+V)\) word operations.

With the [extended stride](prime_norm_window_wheel_dissect.md)
\(J>X=2^{332192808}\), \(L=J/72>2^{332192801}\).
At \(H=325221\), the last label exceeds \(2^{18}X\).
Even the sorted version requires over \(2^{166096410}\)
positive \(x\)'s to generate the list and over
\(2^{166096409}\) positive \(y\)'s to query it. The
small-input savings cannot support a physical price per row,
or a change in the 50% discovery projection. A further
shortcut would need to generate the actual matches while
skipping almost every unmatched coordinate.

## Checks and replay

The 20,352 unique labels range from 443,537 to 1,805,748,425.
There were 16, 120, 6,312, 12,080 and 1,824 inputs with
six through ten decimal digits respectively. The three full
producers agreed on 15,047 total representations, 3,665
odd counts and 4,378 counts above one. Keeping only the
newest eligible member of each chain changed **2,232 counts**
including 81 on the wide panels. All methods matched the
2,700 answers and 31,430 rank visits per pass across both
schedules and the additional 163-class trials. Every panel
had an early odd class. The timed sample thus left the
final peel and blank exit unexercised. The earlier
[dissection checks](prime_norm_window_wheel_dissect.md)
cover their combinatorial path bounds.

~~~sh
/usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_wheel_sharedpilot.c -o /tmp/prime_sharedpilot_orbit
/usr/bin/time -l nice -n 19 /tmp/prime_sharedpilot_orbit
~~~

On Apple M4 and Apple clang 21.0.0, compilation used .13 CPU
and .14 wall seconds at 56,999,936 bytes peak RSS. The single
run took 2.20 CPU and 2.21 wall seconds at 4,784,128 bytes
peak RSS, digest 1272880. The 2.33 CPU seconds including
compilation exceeded the planned two seconds by .33 seconds.
No GPU, cloud, fitting or full-width search.
