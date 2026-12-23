# Frozen depth-twelve replication of the displaced-hit ranking

On 9,360 small target rows the ranked pair found a prime **2,656**
times. A uniformly chosen eligible pair would average **2,577.79**
wins on the same rows. That is a 1.03034× ratio and an increase of
.836 percentage points. Filtering the targets themselves through
251 won 4,111 times.

## Frozen sample

Before inspecting these labels, fix one setting for the
[displaced-score experiment](prime_norm_window_sampler_offsets.py).
Use depth 12, 13 quotient bits, 720 centers, 64 columns, Python
Random seed 20261220, and the first 46,080 offsets. Reconstruct
the [progression](prime_norm_window_sampler_panels.py) at
\((12,5,1)\) by CRT. For row \(i\) and column \(j\), the source is
\[
 a+ m(Du_i+64i+j),\qquad
 a=75047317786408501,\quad m=148803480,\quad
 D=11\cdot13\cdot17\cdot19=46189 .
\]
Draw \(u_i\) uniformly among 13-bit words. For each position
\(b=0,\ldots,12\), replace \(u_i\) by \(u_i\mathbin{\mathrm{xor}}2^b\)
to obtain the corresponding target row. Offsets are distinct
modulo \(D\), and the 14 quotient words at each offset are distinct.
All labels lie between \(3^{36}/2\) and \(3^{36}\), disjoint from
the previous depth 9, 11 and 13 experiments.

Exclude source columns struck by 11, 13, 17 or 19. This gives
exactly the same eligible set on every target sharing the center.
Shuffle these columns once per center and use this order for every
tie and comparator. Choose the two largest scores
\[
 \prod_{\substack{23\le p\le251\\p\ {\rm prime}\\p\mid\mathrm{source}}}
          \frac{p-1}{p-2}.
\]
The replay uses an integer scale equal to the product of all 46
denominators. For any one of these primes, a strike on the source
rules out a strike at the same prime on its target because the
absolute difference is \(mD2^b\). The score follows the
strike versus blank likelihood ratio. The two choices stay fixed
across all 13 moves. The direct control takes the first two eligible
columns still clear through 251 on each target separately.

## Paired reference

For each center, attach to every eligible column its 13-bit vector
of target primality flags. Enumerate every unordered pair of these
vectors and count the ones in their bitwise union. The resulting
histogram is the distribution of wins for one uniformly chosen pair
across all 13 moves. This preserves every dependence within those
vectors and every paired comparison across moves. There were
808,797 eligible pairs across the 720 centers.

Sum the exact rational means and variances under independent pair
choices across centers. Check each mean separately by summing
\(1-\binom{m-t}2/\binom m2\) over moves with \(m\) eligible
columns and \(t\) primes. Apply the same formula to the target's
own surviving columns for its expected random tie result.

| Pair selection | Wins | Fraction |
| --- | ---: | ---: |
| Source likelihood | 2,656 | .283761 |
| One shuffled eligible pair per center | 2,587 | .276389 |
| Conditional random mean | 2,577.786 | .275405 |
| Target's own late filter | 4,111 | .439209 |
| Target filter conditional mean | 4,149.557 | .443329 |
| Any prime present in row | 9,355 | .999466 |

The conditional random standard deviation is 42.386 wins.
The ranking is 1.845 such deviations above the mean. Convolving
the center histograms gives probability .03363 for uniform pairs
to match or exceed 2,656 wins. The replay checks the floating
convolution against both exact moments.

Across the 720 centers the empirical standard error of the
paired gain is .453 percentage points. A descriptive normal
95% interval runs from −.052 to +1.723 percentage points.
The fixed-data upper tail compares the score with randomized
choices on these specific rows. The new sample supports the
direction of the earlier small-scale result with limited
precision. Extrapolation to large primes requires different
bounds on the likelihood ratios and selection effects.

## Resource checks

The [offline replay](prime_norm_window_sampler_offsetcheck.py)
used 599,040 target labels, of which 448,227 were early eligible,
262,466 survived their own later screen and 66,641 were prime.
An independent check used the original progression function,
direct rational products for all 34,479 eligible source columns,
direct remainders for the target control and primality calls
on every target. It reproduced all selected pairs, both win
counts and the total prime count.

On one low-priority M4 thread, ranking took .0152 CPU seconds
and the control calculations took .2613. Including process startup
and the separate check, both commands totaled 1.10 CPU seconds,
1.18 summed wall seconds and at most 70,139,904 bytes RSS.
Only the frozen toy sample was used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_offsetcheck.py
~~~
