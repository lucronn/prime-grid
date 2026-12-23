# Eight directions in Prime Grid

The **34 multiples of 30** took all 34 top spots among 512 even spacings
on each of three samples. Restricting a scan to those 34 reproduced
the same rankings in 0.817 seconds versus 1.875 seconds across the
three samples, **2.30× faster** including generation of the prime pixels.
This speedup applies to ranking crosshairs in these samples. On the
100-million-digit list the pattern gave no detectable improvement
beyond existing divisibility checks.

[Two magnified crosses and the spacing scan](<../../../../../figures/Prime crosshairs at 990 pixels.png>) ·
[Interactive grid](<../../../../../../Explore Prime Grid.html>) ·
[Replay and quick scan](grid_crosshair.py) · [Plot](grid_crosshair_picture.py) ·
[Probability calculation](grid_crosshair_bound.py)

## How to find the pattern

In the viewer search for **419875217**, then **430530473**. In the upper
half the zero-based centers are (17,505, 3,569) and (11,524, 3,244).
Move 990 steps along the row, column and both diagonals in both directions.
All 16 outer values are prime. Both centers are 17 modulo 24 and have
no prime divisor through 251. The first is prime. The second is
\(3,571\times120,563\). These two illustrations are separate from the
test data. The viewer's numberAt and primeProgression routines and
independent FLINT tests agree on all 18 positions. Reflected cells in
the lower half repeat the same values.

Let \(W=32767\) and \(A=(W^2+1)/2=536838145\). On the upper half,
\(n=A-Wy-x\). At distance \(d\) use the eight neighbors
\[
     n\pm d,\quad n\pm Wd,\quad n\pm (W-1)d,\quad n\pm (W+1)d .
\]
Pick an odd center if **at least three** neighbors are prime. Rank
spacings by the fraction of picks at which the center is prime.
Test every even distance from 2 to 1,024. Each has at least 2,000
picks. Starting at \(A+bW+2\), use \(2^{18}\) consecutive odd values
with \(1024\le x<W-1024\) imposed afterwards to prevent wrapping.
Each sample has 245,752 centers. Negative grid row numbers continue
the same progression beyond the original top edge.

| \(b\) | Winner | Prime centers among picks | Lowest rate at a multiple of 30 | Highest rate elsewhere |
|---:|---:|---:|---:|---:|
| −10,000 | 990 | 6,560 / 28,707 | 19.31% | 16.81% |
| 6,000 | 630 | 5,617 / 26,379 | 18.17% | 15.79% |
| 10,000 | 990 | 5,170 / 24,726 | 18.07% | 15.89% |

A multiple of 30 carries the same remainders modulo 2, 3 and 5 from
the center to all eight arms. One prime arm in these ranges therefore
excludes all three divisors at the center. At 990 it also excludes 11.
When centers with prime factors through 251 are removed, the mean rates
at multiples of 30 and the other spacings are respectively 52.33% and
52.34%, 48.71% and 48.77%, and 48.36% and 48.21%. The quick scan ranks
the **raw** rates. Any new region can have different leaders.

## Fresh rows at the fixed 990-pixel spacing

Use the 2,970 rows immediately above the picture, disjoint from the
three samples. Divide this strip into 11 squares of side \(3d\),
starting at column zero. Use the middle \(d\times d\) tile of each
as centers, keeping odd values. The nine translates of the middle tile
are disjoint, so no pixel enters two crosses. The viewer's progression
sieve and a second sieve of increasing odd numbers agreed throughout.
FLINT checked every perfect cross and one further cross per tile row.

Compare within each tile and row, drawing the same number of centers
uniformly from the eligible positions. A group of size \(s>0\) with
\(a\) picks and \(b\) primes contributes \(ab/s\) expected hits.
The comparisons below [use sampling without replacement](grid_strip_holdout.md).

| Rule | Eligible | Picks | Prime centers picked | Expected | Observed / expected |
|---|---:|---:|---:|---:|---:|
| Three prime arms | 5,390,550 | 563,864 | 119,513 | 55,832.68 | 2.14056 |
| Same, center screened through 251 | 1,081,498 | 242,435 | 119,513 | 119,654.77 | 0.99882 |
| Three arms free of factors through 251, center screened too | 1,081,498 | 766,529 | 378,648 | 378,489.61 | 1.00042 |

The second row is 0.66 reference standard deviations below its expected
count. Fourteen crosses had **all eight** outer pixels prime. Six had
a prime center. Three of the eight composite centers survived the screen.

All eight prime arms force a simple test on the center. The distinct
prime factors of the displacements have product
\[
 D=2\cdot3\cdot5\cdot7\cdot11\cdot31\cdot43\cdot127\cdot151
  =59,050,393,710.
\]
Any common prime divisor of the center and \(D\) would divide a prime
arm larger than that divisor. Directly requiring \(\gcd(n,D)=1\) removed
3,303,057 centers while keeping all 533,995 primes. This is an ordinary
small-prime sieve. All the prize candidates in the next test already pass it.

## Test on the actual large numbers

For the [two diagonals](grid_joint_diagonals.md) take \(B=2^{332192806}\),
\(k_u=3u+1,\ 0\le u<2^{27},\ N_u=1+k_uB\). Start with the
11,650,396 eligible labels after trial division through \(2^{28}\).
Use the last rule in the table. For a displacement \(\delta\) and
\(5\le p\le251\) prime, strike its arm at
\[
 u=-(1+B+\delta)(3B)^{-1}\pmod p.
\]
All arms are 2 modulo 3 and odd. Compare predictions to independently
verified divisors in \(2^{28}<q\le2^{34}\), matching within successive
blocks of 32,768 labels. The endpoint is **surviving this extra screen**.

| Predictions | Survived | Expected | Observed rate | Overall rate |
|---:|---:|---:|---:|---:|
| 8,259,096 | 6,801,642 | 6,802,330.92 | 82.3533% | 82.3617% |

The difference is −1.17 reference standard deviations. Using this rule
to delete the other labels would discard 2,793,828 survivors without a
compositeness proof. The screen leaves 9,595,470 eligible labels.

## How much can any neighboring pattern reveal?

The next bounds concern a **model** for these 9,595,470 labels.
They are separate from the measured rates. They allow free observation
of every neighboring status in the indicated windows around **every**
label, arbitrary scoring, and previous individual test outcomes.

For a finite set of primes \(q>Z=2^{34}\), draw \(B\bmod q\)
independently, uniformly either among all nonzero residues (\(r=1\))
or among all nonzero squares (\(r=2\)). The second model preserves
that \(B\) is a square. A cell is positive if no draw makes its value
zero modulo \(q\), and it passes a separate mask. Masks may include
fixed small-prime exclusions and independent per-cell random thinning.
They are independent of the draws. A forced small-factor composite
must have a zero mask. The actual fixed power has additional arithmetic
constraints. The table bounds the ratio of a target's conditional
success probability to its own prior in the specified model.

| Information available per label | Nonzero residues | Nonzero squares |
|---|---:|---:|
| One fixed eight-arm spacing and previous centers | <1.005040× | <1.010105× |
| All 512 spacings and previous centers | <1.193433× | <1.424281× |
| A full 32,767 × 32,767 neighborhood and previous centers | <1.722930× | <2.968485× |

For target \(i\), a prime above \(Z\) can strike both \(N_i\) and
another cell \(N_j+\delta\) only if
\[
           q\mid k_i(1+\delta)-k_j .
\]
For \(|\delta|\le(W^2-1)/2\), the determinant has magnitude below
\(Z^2\). If nonzero it has at most one such prime divisor. If zero,
the cell is \((1+\delta)N_i\). Apart from the target itself, which
is excluded from observations until tested, this is a forced composite
with \(1<1+\delta<Z\). This collision calculation is exact.

Now condition on target success. Restore the unconditional distribution
by independently replacing each draw with the target's forbidden root
with probability \(r/(q-1)\) if that root belongs to the chosen set,
and refreshing the target mask. The root has exactly this mass before
conditioning. This operation preserves a given observed pattern if:

* Each dark cell with an active mask keeps one prime that struck it.
* Each bright cell avoids replacement at the one possible shared prime.

At most \(F\) draws need protection for \(F\) observations. Thus for
any observed event \(E\) defined by those pixels,
\[
 \frac{\Pr(N_i\text{ succeeds}\mid E)}{\Pr(N_i\text{ succeeds})}
 =\frac{\Pr(E\mid N_i\text{ succeeds})}{\Pr(E)}
 \le\prod_{\text{first }F\text{ primes }q>Z}\frac{q-1}{q-1-r}.
\]
The statement assumes the conditioning events have positive probability.
An adaptive transcript also qualifies. Fix the selection algorithm's
random coins and keep each answer on that path. The next choice is
then identical. A collective measurement involving the unknown target
itself would supply different information.

Use \(F=9,595,470\) times 9, 4,097 or \(W^2\), respectively. For the
first row use \(\exp(rF/(Z-r))\). In the other two rows \(Y=41F\)
satisfies \(\pi(Y)>Y/\log Y>Z+F\). With \(M(x)=\prod_{q\le x}q/(q-1)\)
the product is bounded by
\[
               (M(Y)/M(Z))^r\exp(8/(Z-3)).
\]
Indeed the extra log per prime is at most
\(r/(q-1-r)-r/q\le8/(q-3)^2\). The calculation uses 160-bit intervals
and the explicit Mertens bounds in the [budget calculation](proth_interval_budget.md).
[Prime count and Mertens estimates, Dusart, Theorems 6.9 and 6.12](https://arxiv.org/pdf/1002.0442)

As a check, exact enumeration by integer counts across primes 13 through
59 gave all 512 outcomes for nine cells with \(k=1,4,7\) and offsets
\(0,\pm2\). The largest ratios were 1.327231 and 1.454854, below the
respective ceilings 1.460803 and 2.182561.

For a cost illustration assume a marginal chance at most \(2\cdot10^{-7}\)
per eligible center, above the usual rough-number estimate
\(e^\gamma\,34/332192806\approx1.823\cdot10^{-7}\).
At the larger full-window ceiling the resulting conditional probability
is below \(5.937\cdot10^{-7}\) per new test. Multiplying conditional
failure probabilities requires at least **1,167,510 tests** to reach
50% in that model. The [planning budget](proth_interval_budget.md)
allows 13 ordinary tests in a year. Neither the experimental results
nor the modeled bounds justify spending that budget on this ranking.

## Shared calculations

A separate [power-of-two construction](grid_translate_family.md)
supplies a Lucas proof and a way to select a candidate given at most
29 parity answers. Its 58.85% lower estimate depends on a model and
access to the exact answers. Obtaining those answers at prize size
remains open. The [unshifted Hecke relations](grid_translate_hecke.md)
and [translation signs](grid_translate_sign.md) each leave unresolved
information in the earlier two-diagonal calculation.

## Replay

From this directory, the first command ranks just the 34 promising
spacings above viewer row 10,000. Omit the option to reproduce all three
samples, the separate 990-step test and the large-number comparison.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_crosshair.py --quick-row 10000
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_crosshair_bound.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_crosshair_picture.py
~~~
