# Combining the five sums before building row scores

The [five-term expansion](prime_norm_window_sampler_rotate.md)
gave all **73,719** test prefixes correctly when combined before
constructing any slot score. At the largest miniature cutoff its
CPU cost was **66.77 times** that of one shared score sweep. The
formal expansion still has more than \(2^{218103724}\) distinct
nonzero pair coefficients at the target cutoff.

## Formal coefficients

Take all eligible prime symbols through the last cutoff \(z\).
For a subset \(S\) evaluate the signed staircase score \(A(S)\)
on the formal product of its primes. For a prime set \(U\)
write \(d_U=\prod_{p\in U}p\). The score is a subset sum of
\(\mu(d_U) w(d_U)\), with the weight zero beyond \(z\).
At \(R=2^{22}\), replace each formal score by
\[
 F(S)=\sum_{j=0}^4 c_j
 \binom{A(S)+R-1}{2R-1+jR/2}\pmod 8,\quad c=(1,4,2,4,4).
\]
Apply the inverse subset transform
\[
 \alpha(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|}F(U)\pmod 8 .
\]
Then at each label \(n\), the mark equals the sum of
\(\alpha(S)\) over \(d_S\mid n\). This follows by summing the
inverse over the prime support of the label through \(z\).
Every index in the original score is squarefree. The transform
combines contributions from repeated or overlapping inputs
before the first row query. A product exceeding every label
can be discarded. A product exceeding \(z\) can still contribute.

For the target weight put \(h=26R-13=109051891,\ z=2^h\).
For \(d_S\le z\) and \(2\le |S|\le23\), the real affine weight
\(R-\log_2(d_U)/26\) has signed sum zero over subsets. Each
integer weight differs from it by strictly less than one half
because the products are odd. Hence \(|A(S)|<2^{|S|-1}\le R\).
A singleton also misses the gate since its weight is in
\([1,R]\). Only the empty subset marks, giving
\(\alpha(S)=(-1)^{|S|}\) throughout this range.

An obstruction beyond the cutoff needs just the primes in
\((z/2,z]\). Each has weight one. On any two distinct such
symbols the four gate values at the empty set, the two
singletons and their pair are \(1,0,0,0\). Thus every pair
has coefficient one. The [prime count bounds](prime_norm_window_sampler_rotate.py)
give more than
\[
  2^h\big(1/h-1.25506/(2(h-1))\big)/\ln 2 > 2^{h-28}
\]
symbols. Their unordered pairs number more than \(2^{2h-58}\).
Each period is smaller than \(K=2^{219000000}\) and coprime
to the wheel. Varying the initial offset therefore realizes
every pair period somewhere at the first address. This count
rules out precomputing a separate entry per formal period.
It leaves open aggregating many periods without listing them.

## Matched controls

The [replay](prime_norm_window_sampler_join.py) uses three
8,191-position rows with common step parameter 30,037 and
rotation denominators 37 and 41. Set \(R=2\) with two literal
cutoffs 4 and \(z\). At 64 this is exactly the stride-four
miniature. At 32 and 48 only the final threshold is shortened.
The first implementation includes the toy wheel, support
products, two subset transforms, all five coefficients,
the shared shifts, exceptional periods and prefix counts.
The second writes individual signed scores with the same
progression code. A third recomputes every label directly from
the rotation definition and both cutoffs.

| \(z\) | Symbols | Formal sets | Live periods | Above \(z\) | Setup s | Combined s | Score sweep s | Literal s | Wrong prefixes if clipped at \(z\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 8 | 256 | 227 | 218 | .000547 | .002189 | .002002 | .009617 | 21,494 |
| 48 | 12 | 4,096 | 2,378 | 2,365 | .012586 | .018208 | .002107 | .012067 | 21,430 |
| 64 | 15 | 32,768 | 12,523 | 12,506 | .113473 | .141083 | .002113 | .013682 | 21,390 |

Times are CPU seconds from one low-priority M4 replay. Setup
is included in the combined measurement. At 64 there were
4,426 shared periods, 8,097 exceptional periods and 49,816
position updates. Truncation failed at 64,314 of 73,719
prefixes. All three complete methods agreed at every prefix.
The timings describe miniature Python implementations. The
period count gives the separate scaling argument.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_join.py
~~~
