# Seven primes on a curve in Prime Grid

An index that favors curved paths found **6.44% more primes per pick**
on the grid and **6.44% more** on a disjoint extension after screening
through 251. The index uses divisibility information through 4,096.
When both sides used that full screen, the measured advantage fell
to **0.002%** on the grid and **−0.080%** on the extension.

[Seven prime stops](<../../../../../figures/Seven primes on a curve.png>) ·
[Interactive viewer](<../../../../../../Explore Prime Grid.html>) ·
[Reproduction script](grid_quadratic_paths.py) ·
[Test on 41,943,040 prize positions](grid_quadratic_transfer.py)

## Follow the path

Select **Trace 7 primes**, then **Next on curve**. In the upper half,
start at **245,253,401**. Move one row up and
1,445 pixels right, then reduce the horizontal step by two pixels
each time. In the lower half reverse both directions. The seven labels
are consecutive values of \(n=t(t+1)+2141\), with successive numerical
gaps increasing by two. The labels immediately before and after the run,
245,222,081 and 245,472,697, are composite.

| t | Prime | Upper pixel (x, y), zero-based |
|---:|---:|---:|
| 15,660 | 245,253,401 | (23,978, 8,898) |
| 15,661 | 245,284,723 | (25,423, 8,897) |
| 15,662 | 245,316,047 | (26,866, 8,896) |
| 15,663 | 245,347,373 | (28,307, 8,895) |
| 15,664 | 245,378,701 | (29,746, 8,894) |
| 15,665 | 245,410,031 | (31,183, 8,893) |
| 15,666 | 245,441,363 | (32,618, 8,892) |

## Rank whole paths before checking pixels

For each odd \(c=1,3,\ldots,16383\), use \(n=t(t+1)+c\). At an odd
prime p, completing the square gives the number of forbidden t residues
\(r_p(c)=1+\left(\frac{1-4c}{p}\right)\). Some paths have no forbidden
steps at p, others have one or two. Relative to losing one residue per
prime, the survival multiplier over a complete period is
\[
 S(c)=\prod_{251<p\le4096}\frac{p-r_p(c)}{p-1}.
\]
The product runs over primes. Enumerating residues and sorting by exact
integer numerators ranked **2,141** first with score 1.08087019. The
bottom, middle and top 64 paths had average scores 0.94675, 0.99919
and 1.06340. All 192 individual scores passed a second calculation
using Euler's criterion. The seven-stop example was chosen after
viewing the prime flags.

The visible sample used \(8192\le t<23168\). The same paths were then
tested at \(23170\le t<38146\), strictly above the largest grid label.
The base increases by \(2t+2>16382\), so all **5,750,784** labels are
distinct. The viewer's numberAt function checked both reflections,
extending the row formula beyond the edge for the second sample.
The viewer's primeProgression and independent FLINT primality tests
agreed everywhere, with 337,937 primes on the grid and 314,943 beyond.

## Compare equal numbers of picks

Within each block of 256 t values, including the final partial block,
take all eligible top-group labels. The reference draws the same number
uniformly without replacement across all three eligible groups in that
block. Its expected hits equal picks times the block's prime fraction.
The standard deviations follow the [hypergeometric calculation](grid_strip_holdout.md).

| Sample | Screen | Picks | Prime hits | Expected hits | Ratio | Reference SDs from mean |
|---|---:|---:|---:|---:|---:|---:|
| Grid | 251 | 200,760 | 110,869 | 104,160.40 | 1.064406 | 36.05 |
| Extension | 251 | 200,559 | 103,179 | 96,940.28 | 1.064356 | 33.51 |
| Grid | 4,096 | 140,293 | 110,869 | 110,867.19 | 1.000016 | 0.01 |
| Extension | 4,096 | 143,276 | 103,179 | 103,261.49 | 0.999201 | −0.59 |

The extension's prime rates at 251 were 45.84%, 48.24% and 51.45%
from bottom to top. At 4,096 they were 72.21%, 71.97% and 72.01%.
The result measures prime yield per screened pick. Runtime also
includes computing the score, screening and testing each survivor.

## Transfer to the prize search

The [Proth list](grid_straight_runs.md) has already been screened
through \(Q=17873999521\). Substituting a quadratic index \(t(t+1)+c\)
in \(1+(2+3i)2^m\) shifts c by \((2+2^{-m})/3\bmod p\) in the root
count. The valid t range must also respect the list's index limits.

For the saved list at \(m=332192807\), rank all \(0\le c<8192\)
with this shifted root count over primes from 257 through 4,096.
The best c is **3,476**. The top 64 have mean score 1.06828. Compare
the same 64 against all 8,192 constants separately at each t. In
the first sample take \(4096\le t<8192\). In the second take even
\(2048\le t<4096\). The steps in \(t(t+1)\) exceed 8,192 in
both samples and the samples are disjoint.

Here a hit means the saved sieve still allows the number. Its
primality remains unknown. The first sample covers 33,554,432
indices, the second 8,388,608. The replay verifies the [mask
digest](grid_straight_runs.md) and checks every exclusion through
4,096 for consistency with the saved mask.

| Sample | Starting screen | Picks | Still eligible through Q | Matched mean | Ratio | Reference SDs from mean |
|---|---:|---:|---:|---:|---:|---:|
| First | 251 | 78,600 | 20,056 | 18,625.73 | 1.076790 | 12.05 |
| Second | 251 | 19,641 | 5,041 | 4,657.70 | 1.082295 | 6.46 |
| First | 4,096 | 56,309 | 20,056 | 19,878.27 | 1.008941 | 1.57 |
| Second | 4,096 | 14,010 | 5,041 | 4,951.45 | 1.018086 | 1.59 |

Using the original 30 top constants below 8,192 directly, without
translating residues, gave 9,080 survivors versus 9,076.76 expected
on the first sample after screening through 251. The 64 adjusted
constants are disjoint from those 30. Across all 8,192 ranks the
linear association with further survival after 4,096 was slightly
negative in both samples. For this check assign weights from −1 to
1 equally spaced by rank. Given n eligible positions with h hits in
one row, the sum of hit weights under uniform sampling has mean h
times the eligible mean and variance \(h(n-h)/(n-1)\) times the
eligible population variance. Summing across rows gives standardized
differences of −0.20 and −1.07. The evidence gives no basis for
dropping eligible positions from the prize search.

A separate [circle calculation](grid_circle_tracks.md) reproduced
all prime flags in the grid's \(17\bmod120\) progression. It also
matched direct sieving on an [additional 33,554,432 numbers](grid_circle_farey.md).

## Limits on further screening

For the resulting score over \(Q<p\le Y\), every local factor is at
most \(p/(p-1)\). For **any** c and \(Y\le2^{64}\), this yields the
deterministic ceiling \(M(2^{64})/M(Q)<1.881\), where
\(M(x)=\prod_{p\le x}p/(p-1)\). The script applies 160-bit interval
arithmetic and the explicit Mertens bounds.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

A sharper model uses a uniform random common translation modulo the
product of all primes in the interval for any fixed finite Y. Each
fixed path's characters are then independent across p, centered, and
bounded by one in magnitude. Since
\(\log S\le-\sum_p\chi_p/(p-1)\) and
\(\sum_{p>Q}(p-1)^{-2}\le1/(Q-1)\), Hoeffding's inequality and a
union bound give
\[
 \Pr\!\left(\max_{1\le i\le8192} S_i\ge e^s\right)
 \le8192\exp\!\left(-s^2(Q-1)/2\right),\qquad s>0 .
\]
Thus with probability at least 99% the best translated score is below
1.00003904. The probabilistic claim concerns complete residue periods
under a random translation. Actual prime probabilities on a short fixed
list require separate evidence. The measured effect is explained by
the extra screen and supplies no demonstrated prize-scale speedup.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_quadratic_paths.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_quadratic_transfer.py
~~~
