# A shorter prime screen on one integer cubic

The [single cubic](prime_norm_window_sampler_origin.md) previously
cleared .50 at exponent 57 million with 8,388,608 positions.
At 12 million positions the exponent can fall to 40 million. At
\(2^{26}\) positions it can fall to **30,357,140**. The price is
more positions and less time per position. The 12-million case
gives about .261 seconds per position. The largest case gives
.0458. An explicit visit to every prime below even the shortest
cutoff would exhaust the calendar by an exponential margin.
The [independent line designs](prime_norm_window_sampler_iid.md)
already have cutoffs near 30 million. The change here gives
comparable depths on one cubic with only four large input words.

## What the screen must provide

Use the same ternary wheel through \(W=2^{20}\), unused sample
space and \(K=2^{219000000}\). For independent uniform
\(a,b,c,d\in[0,K)\) the \(N\) distinct positions are
\[
 n_i=o+m\{a+(1+b)i+ci^2+di^3\},\qquad 0\le i<N\le2^{26}.
\]
The [size bound](prime_norm_window_sampler_bulk.md) still gives
at least 100 million digits and \(n_i<2^{332192840}<D^3\)
since even \(2^{81}mK<2^{332192810}\). Select a uniform sample
without replacement of at most \(k=3\) or 4 marked positions
and use the existing deterministic proof and independent replay.

The mark must depend on the individual label and may use its
address and any randomness independent of the four coefficients.
The same random tape may be used across every address. Require
every prime marked, and only labels coprime to all primes through
\(2^{26}\) eligible. For any such gate **an upper bound on the
mean number of marked composites suffices**. With \(2^{26}\)
positions and four attempts the threshold certified here is
37.146 expected marked composites. This permits clustered false
marks and removes the need to estimate their pair probabilities.
Availability of a mark at the stated price is still required.

## Prime moments with one marked composite fixed

Write \(A\) for the number of primes and \(F\) for the number of
marked composites. Use Dirichlet GRH, \(H=332192840\), the
[wheel bounds](prime_norm_window_sampler_log.py)
\(V_-=.04049846092781,\ V_+=.04049846092782\), and
\[
 l=\frac1{V_+H\ln2},\qquad
 u=\frac{(1+1/W)^3}{V_-(H-34)\ln2},\qquad
 \epsilon=2^{-180}.
\]
Fix the external randomness. Condition by events on at most
three earlier addresses, requiring primes except possibly for
one marked composite. For the intersection \(E\) and any other
address \(i\),
\[
 l\Pr(E)-\epsilon\le\Pr(E,\ n_i\ {\rm prime})
                       \le u\Pr(E)+\epsilon .
\]
Indeed the [integer lines](prime_norm_window_sampler_origin.md)
in the direction \(\prod_{j\ {\rm fixed}}(X-j)\) preserve all
earlier labels and thus the events. Their number is now at most
\(2^{78}K^3\). The absolute error after averaging is at most
\(2^{H/2+30+78}/K<\epsilon\). Every gap prime beyond the wheel
is covered by the eligibility condition. Each individual gap
has at most one such prime.

For \(1\le j\le4\), \(\mathbb E\binom Aj\) lies between
\(\binom Nj l^j\) and \(\binom Nj u^j\), up to
\(2\epsilon\binom Nj\) either way. For \(0\le j\le3\) the
corresponding bounds for \(\mathbb E[F\binom Aj]\) are
\[
 \binom{N-1}j l^j\,\mathbb E F
 \quad\text{and}\quad
 \binom{N-1}j u^j\,\mathbb E F,
\]
up to \(2\epsilon N\binom{N-1}j\). Sum over the distinguished
marked composite **first**, then extend its event by each of
the \(j\) specified primes, using \(u<.001\) to sum the errors.
Finally average over the shared randomness.

## Integer selection certificates

For each plan the [replay](prime_norm_window_sampler_cubicgate.py)
gives two fixed polynomials \(C,D\) in the binomial basis, with
orders \(1,\ldots,4\) and \(0,\ldots,3\), respectively. All
coefficients use denominator \(10^{12}\) and have magnitude
below one. They satisfy, for every pair of nonnegative integers,
\[
 C(a)+fD(a)\le
 1-\frac{\binom f r}{\binom{a+f}r},\qquad r=\min(k,a+f).
\]
The right side is the exact chance of drawing at least one prime.
The exploratory floating-point linear programs used a finite
grid and some trial solutions violated inequalities. Only the
rounded, separately checked coefficients enter the bound.
From 96 onward every initial forward difference of both
polynomials, including order zero, is strictly negative. Newton's
formula keeps both negative for every larger integer. Below 96
the slope \(D\) is strictly negative and the replay checks every
pair with nonnegative left side by exact integer arithmetic.

Evaluate \(C\) with \(\binom Nj l^j\) for positive coefficients
and \(\binom Nj u^j\) for negative ones. Call the result \(C_*\).
Do the same for \(D_*\) using \(N-1\). The gross floor is
\[
 C_*+D_*\,\mathbb E F-16N^4\epsilon .
\]
In each case \(D_*<0\). At the largest size
\(C_*\approx .8185522767,\ D_*\approx-.00851898043\).

For the numerical schedules mark every position surviving
through \(2^\ell\). At a fixed address freeze \(b,c,d\)
and vary \(a\). The [smooth majorant](prime_norm_window_sampler_smooth.md)
therefore needs only the unconditional unit-step estimate
\[
 \mathbb E F\le N\left(\frac{1+2^{-122}}{V_-S_*}
                       -l+\epsilon\right).
\]
Here \(S_*\) uses the analytical denominator limit
\(2^{109499900}\). At this limit the endpoint error factor
above one is below \(2^{-122}\). The observation itself only
uses the smaller cutoff. The table gives the consecutive-integer
crossing of each certificate and its net floor at a rounded
exponent. Net floors are rounded down.

| Proofs | Positions | Crossing | Rounded exponent | Net floor | Seconds per position |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 12,000,000 | 39,873,183 | 40,000,000 | .50061290 | .26060 |
| 4 | 16,000,000 | 34,677,913 | 35,000,000 | .50247326 | .19520 |
| 4 | 24,000,000 | 32,080,942 | 33,000,000 | .50920952 | .12980 |
| 4 | 32,000,000 | 31,096,802 | 32,000,000 | .50958824 | .09710 |
| 4 | 56,000,000 | 30,479,079 | 31,000,000 | .50630844 | .05505 |
| 4 | 67,108,864 | 30,357,140 | 31,000,000 | .50761804 | .04577 |
| 3 | 24,000,000 | 43,229,080 | 44,000,000 | .50551996 | .31169 |
| 3 | 56,000,000 | 40,476,140 | 41,000,000 | .50435230 | .13301 |

Deduct \(.002102+2^{-60}\) for arithmetic and execution and
\(kN/2^{128}\) for finite rank sampling. The calendar reserves
75 days, three setup hours, 120 input seconds for at most
109,500,064 bytes, .001 seconds per position and the
[projected T4 proof charges](prime_norm_window_sampler_stages.md).
The 16-million plan leaves 3,123,315.86 seconds for the entire
screen. Even if the first \(2^{32}\) range were free, the
[prime count lower bound](prime_norm_window_sampler_cubic.md)
allows under 25.1 ns per prime through \(2^{52}\) if traversed
explicitly, leaving all further work unpaid.

## Tests

The exact checks covered 8,845 count pairs plus the infinite
tails and 7,804 hands sampled without replacement. A separate
2,048-word model used independent fair prime flags and a
single coin that marks every composite or none. The second
factorial moment of false marks doubled versus independent
flags, while all four required mixed moments agreed exactly.
Four exploratory probes and two full replays used 2.40 M4 CPU
seconds, 2.75 summed wall seconds and at most 72,253,440 bytes
RSS. The final replay alone took .44 CPU seconds. No production
labels, GPU, cloud computation or predictive holdout.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_cubicgate.py
~~~
