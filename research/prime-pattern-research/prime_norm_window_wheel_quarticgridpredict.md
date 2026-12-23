# Can two-dimensional sieve patterns predict the next prime?

## Frozen design · 2026-12-20

A displaced band can match because small divisors line up.
Test whether those matches give **additional** prime yield once
the same small divisors have been screened for everyone. This is
an analogue on signed quartics. An improvement here would still
require independent, larger-scale validation. It gives no
authority to discard candidates as composite.

### Data and labels

Use \(X=2^a,\ L=X^2,\ N=L^2+(tX+v)L+1\). Enumerate the grid
with rows indexed by \(a\) and columns by increasing \(v\) coprime
to three, taking the unique \(t=\pm1\) such that
\(v+t(-1)^a=0\bmod3\). This ensures \(N=17\bmod24\).
Train on all survivors at \(64\le a<192,\ 900\le v<1380\).
The primary test uses \(192\le a<288,\ -839\le v\le-360\).
Replicate at \(288\le a<384,\ 66\le |v|\le239\), keeping positive
and negative strips spatially separate. The latter uses the
actual coefficient range. No shared exponent or absolute
coefficient across arms. Leave \(a\ge384\), other families and
the previous narrow Jacobi panel alone.

Sieve all cells through 31, 251, 4096 and \(2^{17}\) in stages.
Use only the resulting masks as predictors. No neighboring
prime labels or future test outcomes. Freeze both sets of
scores before labeling either evaluation arm.
Use the exact [Euler certificate](prime_norm_window_wheel_quarticwitness.py)
at base 3 with Python-integer base 6 replay for every positive.
A minus-one endpoint forces the order modulo each prime divisor
to be a multiple of \(L\), even for even \(v\). The only possible
composite below \((L+1)(2L+1)\) with this property is \((L+1)^2\).
Here \(|tX+v|<L\) and \(tX+v\ne2\). At a prime both bases are
nonresidues by \(N\bmod24\). This proof covers larger training
coefficients independently of any irreducibility assumptions.

### Scoring and decision

* For each mask, count survivors and reflected pairs at radii
  2, 4 and 8 along each axis and diagonal. Record each directed
  gap capped at 9. Count coincident survivors across a parallel
  strip displaced by one or two cells on either side over offsets
  −4 through 4, excluding the center. For diagonals use the
  other diagonal to translate. Outside a strip use zero.
* Fit 32 steps of least-squares gradient boosting to prime flags
  centered within each training exponent. Use greedy binary
  trees of depth two with at least 48 rows per leaf, learning
  rate .15 and deterministic tie order. Refit on labels shuffled
  within exponents as a negative control. Check detectability
  with a synthetic label equal to the presence of a horizontally
  reflected pair at radius two in the final mask. No tuning.
* Use all training survivors. Form one pool per evaluation
  exponent by uniform sampling without replacement from the
  final mask, capped at the nearest integer to
  \(.7799922132/[-\log(1-17 e^\gamma/(4a+1))]\). This approximates
  the [archive prior](prime_norm_window_wheel_quarticexchange.md#what-a-predictor-would-have-to-retain)
  before observing any labels, without equating these families.
  Log shortages. Use NumPy PCG64 with seed 20261220717 plus
  arm index (train 0, primary 1, replication 2). Use the shuffled
  order to break ties. Shuffle training labels independently
  with seed 20261220720.
* At each exponent select the increment in the cumulative floor
  of \(263602/2328340\) times pool size, resetting per arm.
  Compare with uniform order, raw final neighbor count at
  radius eight summed across directions (higher first),
  shuffled training and a conventional deeper sieve through
  \(2^{19}\) on identical pools, survivors first. The cutoff is
  a stress test for large savings. Smaller gains can pass.
* Primary statistic is the number of pools with at least one
  selected prime. Compare the grid model to the exact uniform
  hypergeometric hit probability in each pool with a one-sided
  Poisson-binomial tail under independent random order. Advance
  only for a tail below .05 **in both arms**, more hit pools
  than deeper sieving in both and a positive cost-adjusted
  advantage. Secondary measures are prime recall, yield lift,
  fraction of positive pools recovered and 95% percentile
  intervals from 4096 paired 8-exponent block resamples. Report
  the 92.7065% hit-retention benchmark separately. No other
  score is eligible for promotion.
* Report CPU time for generation, feature extraction, training,
  ranking, extra screening, selected tests, full evaluation and
  replay separately. Charge all training, including labels, to
  this pilot. A uniform baseline needs only the common sieve and
  its selected tests plus replay. Use one low-priority M4 thread.
  No cloud, target powers or change to the search cost forecast.

### Selections locked before opening evaluation labels

The two evaluation pools contain 2,334 and 3,017 of 4,584 and
3,208 survivors. The quotas are 264 and 341. The replication
was short of the intended pool size at 53 exponents, reducing
mean modeled prior hazard from the intended .780 to .720.
An independent progression-based sieve matched all mask counts
and both sample fingerprints. The synthetic control obtained
all attainable hits in both arms. SHA-256 records below use
little-endian int32 pairs (a,v) in sample order, and NumPy
packbits in default big bit order on the chosen flags.

~~~text
train sample a9a770ed0c6c8bc593e50c5993daa6a12e0c3ff489efa6293ae4375c13d7d8b9
primary sample d4a65204fb39caae6219f23175de5b51577cc25481f95e4fe8c1fb7535d3bc57
replica sample 91d086d4aaea41a4a6a1b3c1eb9ea09f5c25eb6f2fd5b5736984a96fa2cc0e7e
primary frozen grid 334d3ca53b8c7cc3e6565fc85bd44a3858e52051733e4b309e071715ce723d5b
primary extra strikes 229 planted hits 76 vs uniform 8 grid index sum 308538
replica frozen grid 4617edd57459ef5c4ae81856f9b1d475b056827e987078edf4529265a46509f3
replica extra strikes 301 planted hits 91 vs uniform 14 grid index sum 515195
~~~

## Held-out result

The [replay](prime_norm_window_wheel_quarticgridpredict.py)
used 5,915 training survivors including 379 primes. Independent
base-six GMP evaluation on both held-out samples confirmed all
pool totals, the selected hits and all 192 test quotas. The
frozen masks matched on both runs. The model missed 128 of 136
primes at the chosen budget. The planted positive control
detects a pattern defined in terms of the inputs themselves.

| Quantity | Primary | Replication |
|---|---:|---:|
| Initial grid cells | 30,720 | 22,272 |
| Evaluated survivors | 2,334 | 3,017 |
| Prime count | 69 | 67 |
| Pools containing a prime | 47 | 55 |
| Grid picks | 264 | 341 |
| Grid primes and hit pools | 2 | 6 |
| Uniform expected primes | 7.5885 | 7.5833 |
| Uniform expected hit pools | 7.3920 | 7.4457 |
| One-sided upper tail for hit pools | .99717537 | .77565272 |
| Grid prime recall | 2.90% | 8.96% |
| Grid yield relative to uniform | .264× | .791× |
| Grid retention of positive pools | 4.26% | 10.91% |
| Fixed uniform draw | 4 | 4 |
| Deeper sieve | 6 | 4 |
| High neighbor density | 6 | 8 |
| Shuffled training labels | 2 | 8 |

All the scored methods had one selected prime per hit pool.
The independent counts used the exact integer convolution of
the hit and miss numerators for each exponent. For \(m\)
cells, \(r\) positive and \(b\) selected, the uniform-order
miss probability is \(\binom{m-r}{b}/\binom{m}{b}\). This
conditions on the actual margins and uses independent random
rankings across pools. No assumption that prime values are
independent is required for that randomization baseline.

In 4,096 paired block resamples the 95% intervals for grid
retention were [0, .1013] and [.0357, .1933]. For prime
recall they were [0, .0694] and [.0278, .1695]. For yield
relative to uniform they were [0, .6407] and [.2460, 1.4984].
Independent enumeration by dynamic programming over all
\(12^{12}\) ordered block resamples gave retention intervals
[0, .1042] and [.0351, .1964]. Twelve blocks per arm limit
precision. The two tails fail the advancement rule and even
the higher observed retention falls far short of the 92.7065%
stress benchmark. These smaller quartics do not establish a
bound on target-size prediction. Retire this ranking and leave
all earlier supply and proof charges in force.

### CPU accounting

Measured Apple M4 process seconds on one low-priority thread,
including initial prime generation and product setup in the
common baseline. Selected test timing comes from individual
measurements within the full validation pass. The uniform and
grid methods use the same prime table, including the small
cost of generating through the deeper limit.

| Cost | Uniform | Grid | Deeper sieve |
|---|---:|---:|---:|
| Common evaluation preparation | .823588 | .823588 | .823588 |
| Training grid sieve and Euler labels with replay | 0 | .887752 | 0 |
| All grid features | 0 | .091527 | 0 |
| Fit and predict | 0 | .597756 | 0 |
| Extra sieve including product | 0 | 0 | .989260 |
| Selection | .000792 | .000371 | .000563 |
| Selected Euler tests | .211934 | .213050 | .212309 |
| Replay of selected primes | .031385 | .039332 | .036290 |
| Total from unrounded measurements | 1.067699 | 2.653376 | 2.061886 |
| Observed hit pools per CPU second | 7.49 | 3.02 | 4.85 |

The deeper sieve struck 229 and 301 additional cells without
removing a prime. Full evaluation labels took 1.875774 seconds
with another .485178 for positive replays. The earlier mask
freeze used 4.33 CPU and 4.43 wall seconds. The evaluation run
including controls used 7.17 CPU and 7.35 wall seconds with
peak RSS 183,222,272 bytes. The independent no-label checks
used .75 CPU seconds, mask regeneration 5.15 and evaluation
3.70. Small-number CPU timings are pilot costs only. No new
GPU trial or physical-size power.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticgridpredict.py --evaluate
~~~

## Why displaced small-prime masks can repeat without a yield gain

This is a separate exact result in a translation model. Freeze
any list from one evaluation exponent using the earlier masks
and a fixed fitted model. Translate the evaluation coefficients
together by \(P u\) with \(P=\prod_{p\le B}p,\ B=2^{17}\).
The cubic signs and all previous masks are preserved. Let \(u\)
be uniform modulo the product of any finite set of distinct
primes \(q>B\). This artificial ensemble generally leaves the
allowed coefficient range. The result concerns survival of
additional sieve stages only.

For each \(q\), divide the translated value by \(X^2\) modulo
\(q\). The expression is
\(v+tX+X^2+X^{-2}+Pu\). By the Chinese remainder theorem
the new strikes independently choose one uniform class of
\(v+tX\bmod q\) per prime. Each candidate has survival
probability \(\rho=\prod_q(1-1/q)\) regardless of the
geometry. At a fixed sign there are no collisions since the
coefficient span is below \(B\). The entire survivor-count
law is then identical for all lists of the same size.

For mixed signs compare with an ideal list whose residues
are distinct at each \(q\). Replace one prime at a time,
conditioning on survivors of all other primes in the hybrid.
With zero or one survivor both versions have the same hit
probability. With at least two survivors the ideal strike
cannot clear the list. The actual strike can do so only if
all remaining cells have the same residue. This requires
exactly two opposite signs. The loss at that prime is at most
\(1/q\) times the probability that one specified member of
the pair survived all other primes, summed over colliding
pairs. Each such term is at most \(\rho/(q-1)\).

For a given opposite-sign pair each collision prime divides
\(2X+v_+-v_-\), nonzero and below \(2^{a+2}\). There are
at most \(\lfloor(a+2)/17\rfloor\le22\) such primes.
With \(k\le4\) choices there are at most four opposite-sign
pairs. Thus for any two lists of equal size the absolute
difference in the probability of at least one survivor is
at most \(88\rho/131072\). Both probabilities lie on the
same side of the ideal. Even conditional on any survivor in
the original pool, the gap is at most **0.06714 percentage
points**, since the conditioning event has probability at
least \(\rho\). This applies to fixed choices in the uniform
translation ensemble. It supplies no primality inference at
the particular offset zero.

An independent review confirmed the argument. The direct
check below used \(B=11\) and all 4,199 translations at
13, 17 and 19. All 118 marginal counts and 853 lists
passed, with 273 lists showing collisions and a strict
loss. Runtime .11 CPU seconds and .13 wall seconds.

~~~python
from itertools import combinations
from math import comb, gcd, prod
from collections import Counter

primes = (13, 17, 19)
period = prod(primes)
step = 2*3*5*7*11
counts = Counter()
for a in range(8, 32):
    x = 2**a
    masks = {}
    for v in (-5, -4, -2, -1, 1, 2, 4, 5):
        t = (-1)**a * (1 if v%3 == 2 else -1)
        r = v + t*x
        n = x**4 + x*x*r + 1
        if gcd(n, step) != 1:
            continue
        flags = bytes(gcd(n + u*step*x*x, period) == 1 for u in range(period))
        masks[r] = int.from_bytes(flags)
        assert masks[r].bit_count() == prod(p-1 for p in primes)
        counts["cells"] += 1
    for k in range(1, 5):
        ideal = sum((-1)**(j+1)*comb(k, j)*prod(p-j for p in primes)
                    for j in range(1, k+1))
        for rows in combinations(masks, k):
            union = 0
            for r in rows:
                union |= masks[r]
            gap = ideal - union.bit_count()
            bad = [p for p in primes if len({r%p for r in rows}) < k]
            assert 0 <= gap <= sum(prod(q-1 for q in primes if q != p) for p in bad)
            counts["lists"] += 1
            counts["collision"] += bool(bad)
            counts["positive loss"] += gap > 0
print(counts, period)
~~~
