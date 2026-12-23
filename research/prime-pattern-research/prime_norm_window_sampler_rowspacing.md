# Do reflected gaps improve the two choices?

## Protocol fixed before generating labels

On a 14 by 14 unit-step grid use a public wheel through 17 and a
binary mask \(X\) of survivors through 127. The eligible set consists
of the surviving positions in the central 8 by 8 square. All rules
get exactly this set. The three-cell border supplies spacing
information. There is no wrap. For each eligible center \(z\) use
\[
 S(z)=\sum_{d\in\{(0,1),(1,0),(1,1),(1,-1)\}}\sum_{r=1}^3
 (4-r)(X_{z-rd}+X_{z+rd}+3X_{z-rd}X_{z+rd}).
\]
This pools short gaps horizontally, vertically and along both diagonals.
Opposite survivors at equal spacing earn a bonus. The prediction is
that centers surrounded by these regular patterns have higher prime
yield. Including the eligibility bit, each score reads 25 sites on
seven rows, with seven on the central row and three on each other
row. Check reflection, reversal and transposition invariance and
compare to direct enumeration on synthetic binary masks.

Use 4,096 separate grids in each of two previously unused bands
\(k=32,42\). With a global row index \(j=0,\ldots,57343\) in
each band, and \(K=4096\), take
\[
 n_{j,i}=1031+510510(2^k+2jK+x_j+i),\quad 0\le i<14.
\]
The row offsets \(x_j\) are independent uniform draws below \(K\).
Row ranges and bands are disjoint. Use NumPy PCG64 streams from
seeds \((20261220,1031,k,t)\) with \(t=0,1,2,3\) for offsets,
score ties, uniform pairs and shuffled labels respectively. Both
bands are evaluation samples with no fitting or tuning. The higher
band is a separate confirmation.

Choose the two largest scores with a uniform tie order. Compare
to two uniform choices without replacement on each identical
survivor list. If fewer than two survive, retain all. Lock both
selections before labeling the core with FLINT primality verdicts.
Also shuffle the labels within each survivor list as a control.
The primary outcome per grid is at least one prime among the two.
With \(P\) primes among \(N\ge2\) survivors the exact uniform
expectation is \(q=1-(N-P)(N-P-1)/(N(N-1))\). The expected
number of primes selected is \(2P/N\).

Report the mean of the paired difference \(1_{\rm win}-q\)
and a normal 95% interval from its grid-level standard error.
Require a positive lower endpoint on both bands to advance
the rule. Also give a simultaneous 95% Hoeffding interval on
both means with half-width \(\sqrt{2\log(80)/4096}\), treating
offsets and tie orders as independent random draws. Measure
shared grid generation and screening, each ranking, and checks
of both chosen labels, including the second on a first win.
Track the full evaluation labeling separately.

## Results

The reflected spacing rule won on **3,326 of 8,192 grids**. The
uniform pairs won on 3,320, with exact conditional expectation
3,329.70. Each method saw 330,425 eligible centers. The full core
contained 75,929 primes, all eligible. The shortest list had 27
survivors, so both methods picked two distinct positions on every grid.

| Band | Eligible | Prime | Scored wins | Uniform wins | Shuffled wins | Expected wins |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 165,183 | 41,200 | 1,745 | 1,773 | 1,819 | 1,788.90 |
| 42 | 165,242 | 34,729 | 1,581 | 1,547 | 1,542 | 1,540.79 |

The paired win differences use the exact expectation, averaging
over all uniform pair choices on each grid. Differences and
intervals are in percentage points. The pooled estimate is the
equal-weight mean with independent band variances added at weight
\(1/4\) each.

| Band | Difference | Approximate 95% interval | Scored primes | Uniform primes | Shuffled primes | Expected primes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | −1.072 | [−2.551, +0.407] | 2,005 | 2,015 | 2,081 | 2,043.01 |
| 42 | +0.982 | [−0.473, +2.436] | 1,763 | 1,725 | 1,712 | 1,721.75 |
| Both | −0.045 | [−1.082, +0.992] | 3,768 | 3,740 | 3,793 | 3,764.76 |

For the simultaneous check, \(1_{\rm win}-q\in[-1,1]\) gives
two-sided tail at most \(2\exp(-4096t^2/2)\) per band by Hoeffding.
The resulting half-width is 4.626 percentage points in each band.
Neither band met the advance criterion. The combined ratio of selected
primes to expectation was 1.00086. These samples test a particular
score on miniature unit-step rows with independent starts. Extending
the claim to the large moving rows would require a separate argument.

## CPU costs

The [single-thread replay](prime_norm_window_sampler_rowspacing.py)
charged all 1,605,632 positions, including the halo, to each method.
Times below are CPU milliseconds. Selection includes generating the
tie order or random permutation and sorting. Both methods check
16,384 choices, and the separate truth pass labels all 524,288
core positions for evaluation.

| Band | Draw and mask | Score and choose | Uniform choice | Scored checks | Uniform checks | All core labels |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 26.526 | 18.303 | 7.810 | 3.351 | 2.918 | 66.750 |
| 42 | 22.063 | 15.824 | 7.775 | 3.165 | 3.360 | 69.242 |

The end-to-end totals were 89.232 ms with spacing and 70.452 ms
with uniform selection. Spacing cost 26.7% more on this run. The
times are short single-run measurements. All 1,024 direct scores
and 4,096 symmetry comparisons agreed. The offline M4 run used
0.49 CPU seconds, 0.61 wall seconds and 89,882,624 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowspacing.py
~~~
