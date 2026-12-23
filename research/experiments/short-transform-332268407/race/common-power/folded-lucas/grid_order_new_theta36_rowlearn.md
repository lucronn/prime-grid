# Can overlap patterns rank the surviving cells?

A logistic ranker found a prime in the first seven tests on **254 of
512 unseen grids**. A uniform random order of the same survivors
would average **271.62 grids**. The slight training advantage reversed.
The held-out difference was −3.44 percentage points, with a 95% paired
bootstrap interval from −7.75 to +0.91 points.
[Offline replay](grid_order_new_theta36_rowlearn.py)

The [Prime Grid scanner](grid_census_diagonal.md) compares bands of
ordinary primes. This experiment transfers its spacing idea to the
small-prime elimination map of an affine search. Each tested number
has 127 bits. The [prize-size calculation](grid_order_new_theta36_rowrank.md)
allows any fixed scoring function on the same local regions.

| Sample | Distinct labels | Survivors | Primes | Seven-test wins | Uniform mean | Pair accuracy |
|---|---:|---:|---:|---:|---:|---:|
| Training | 524,032 | 59,516 | 6,041 | 280 | 269.58 | 51.870% |
| Held out | 523,968 | 59,540 | 6,107 | 254 | 271.62 | 50.062% |

On the held-out grids the mean cost to the first prime or exhaustion
was **10.117 tests**, compared with **9.739** under random ordering.
The ratio was 1.039 with a 95% interval of 0.958 to 1.121. Within a
grid, a prime beat a composite 50.062% of the time, with a 95% interval
of 49.30% to 50.83%. These results give no reason to pay for this
ranking model on the larger grid.

## Grids and labels

Use a reduced [unwrapped affine grid](grid_order_new_theta36_rowjump.md#choosing-the-grid).
Each seed draws a fresh prime q by rejecting composite odd values in
\([2^{43},2^{44})\). Set \(X=2^{126},\ D=\lceil X/q\rceil\). Draw
Z uniformly from \([0,D)\) and V uniformly from
\([1,\lfloor D/2^{48}\rfloor]\). Draw 16 independent row indices t
in \([0,2^{14})\) and retain each distinct row once. Use 64 columns,
\[
         n_{t,i}=1+q(D+Z+tV+i),\qquad 0\le i<64.
\]
Training used seeds 100,000 through 100,511. The fit finished before
generating evaluation seeds 200,000 through 200,511. All 1,024 steps
were distinct. All labels in the sample had 127 bits, and no surviving
label appeared twice across either set.

For every prime p through 127, strike
\(i=-q^{-1}-D-Z-tV\bmod p\). Direct gcds against the primorial checked
every sampled mask cell. FLINT classified all 119,056 survivors. A
separate [order and discriminant check](grid_order_new_theta36_screenyield.md#a-bounded-number-of-auxiliary-prime-tests)
using q and base two or three certified all 12,148 primes, with
\(q^3>3X\). Every remaining survivor failed the base-two Euler
condition independently.

## What the model sees

Each survivor receives a 9 by 9 patch of binary survival flags, using
the four adjacent **physical row indices** on either side. Extra rows
receive only the small-prime screen. Missing edge cells and the center
of the patch are set to zero. Four directions are horizontal, vertical
and the two diagonals.

* Two features count other survivors in the sampled row and column.
* Three count surviving neighbors in centered 3, 5 and 9 wide squares.
* For each direction and distance one through four, two flags indicate
  whether either or both of the opposite neighbors survived.
* For each direction and distance one or two, count all pairs of
  surviving patch cells separated by that displacement.

These 45 features depend only on the elimination mask. The model
receives the prime classifications of training survivors as targets.
It standardizes each feature using training means and standard
deviations, then fits logistic regression by eight Newton steps.
The objective is mean negative log likelihood plus
\(0.001\lVert\beta\rVert^2/2\) for the non-intercept coefficients.
Rank each grid by decreasing linear score, breaking ties with an
independent seeded uniform draw. No tuning uses the held-out grids.

The training matrix has rank 37. Seven horizontal inputs are always
zero because of parity and divisibility by three. The 3 × 3 count is
the sum of the four distance-one direction pairs of either and both
flags. Regularization and unit scaling of constant features keep the
fit defined. Resolving every tie at the seventh test as favorably or
unfavorably as possible gave the same 280 training and 254 held-out
wins. The direct checks found disjoint training and evaluation labels.

## Comparison with random ordering

The primary outcome was set to finding any prime in seven tests before
evaluating the held-out data. For a grid with s survivors and h primes,
the exact probability under a uniform random order without replacement is
\[
         p_g=1-\frac{\binom{s-h}{7}}{\binom s7}.
\]
For independent random orders conditional on these counts, the sum of
coefficients of degrees 254 and above in
\(\prod_g (1-p_g+p_g z)\) is **0.94936**. This is the chance a random
ordering would meet or exceed the ranker's count on these same grids.

The random expected cost to first success is \((s+1)/(h+1)\) when
\(h>0\), and s on an empty grid. Pair accuracy pools all \(h(s-h)\)
prime-composite pairs within each grid, counting each pair once.
For prime ranks \(r_j\) starting at one, the number won equals
\(hs-\sum_jr_j-h(h-1)/2\).

The intervals use the 2.5th and 97.5th percentiles of 4,096 resamples
of entire held-out grids with replacement. Each resample keeps the
frozen model's ranking paired with its own grid's random expectation.
They describe variability across reduced grids at this fixed fit.
The prize-size distribution and its yield require separate evidence.
The run used 15.45 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowlearn.py
~~~
