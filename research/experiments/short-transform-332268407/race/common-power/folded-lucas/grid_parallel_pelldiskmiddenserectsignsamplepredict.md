# Can the opposite sign predict a prime?

The opposite sign gave a **1.78×** increase in prime yield on fresh
small examples. Its signal comes from the two signs excluding each
other's divisors. After equal trial division, the leading tenth had
**360 proven primes against 361.73 expected**. This removes the
reason to prefer those cells after the same screen.

On the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md), 732,183 pairs
survived together. Treating the signs as independent during screening
predicts 776,687. Accounting for their interaction predicts 730,937.

After the actual \(2^{44}\) screen, the [shared-factor model](grid_parallel_pelldiskmiddenserectsignsampleaudit.md#the-model-being-checked)
gives a gain below six parts per million from further trial information
about a companion, simultaneously across the grid with probability
above 0.99999999. A much stronger observation of all other open
labels gives a bound of 1.009× under the stated assumptions.
[Replay](grid_parallel_pelldiskmiddenserectsignsamplepredict.py)

## Why a companion helps before screening

Write \(N_\pm=Y^2\pm Y+1\), \(Y=(3sq)^D\), with D a power of three.
The numbers are coprime, since their difference is \(2Y\) and
each is odd and coprime to Y. At a trial prime \(p=6Dk+1\), each
sign is struck with probability \(a_p=1/(3k)\) for a uniform input
unit. The two strikes are mutually exclusive. Across independent
trial primes the individual survivor fraction is \(\prod(1-a_p)\).
The pair fraction is \(\prod(1-2a_p)\), giving 94.11% of the
independent pair estimate at the actual cutoff.

At each prime, condition only on whether the companion was struck.
Divide the resulting survival chance of the target by its original
survival chance. Multiply these ratios to give the score
\[
 L=\prod_{\text{companion hit}}\frac{1}{1-a_p}
   \prod_{\text{companion missed}}\frac{1-2a_p}{(1-a_p)^2}.
\]
For example at \(D=3\) a companion hit by both 19 and 37 guarantees
the target passes those checks. These two observations contribute
\(1.5\cdot1.2=1.8\) to L.

## Actual reduced prime counts

Use the original row and column lists at \(D=3\). Keep the 988
columns coprime to 19, 37, 73, 109, 127, 163 and 181, the eligible
trial primes up to 181. All rows are units there. Draw 128 rows
without replacement from the sorted list using Python's seed 813.
The first 64 give plus targets, the other 64 minus targets.
The lower yield after equal screening on the first two panels
prompted a replication. Draw 128 fresh rows using seed 814 from
the remaining sorted list, keeping the same orientation rule.

Rank each panel by decreasing L on the seven companion checks
alone, breaking ties in sampled row order then increasing column.
Each panel starts with 63,232 different targets. Take the first
6,323. For the equal-screen control apply the seven divisibility
tests directly to all targets and take the first tenth of the
remaining list rounded down. Expected counts in either selection
use its share of the relevant panel times the panel's prime count.

| Panel | All primes | Top tenth before | Expected | Direct survivors | Top tenth after | Expected |
|---|---:|---:|---:|---:|---:|---:|
| Initial plus | 1,867 | 317 | 186.69 | 27,073 | 182 | 186.68 |
| Initial minus | 1,853 | 294 | 185.29 | 26,860 | 155 | 185.30 |
| Fresh plus | 1,822 | 302 | 182.19 | 26,974 | 172 | 182.17 |
| Fresh minus | 1,796 | 342 | 179.59 | 27,017 | 188 | 179.55 |

The [cubic test and fallback witnesses](grid_parallel_pelldiskmiddenserectsignsample.md#a-single-product-check)
proved all 7,338 prime outcomes. FLINT checked the targets passing
the necessary cubic comparison. The fresh panels gave 644 primes
against 361.79 expected before direct screening. Neither the earlier
surplus nor the apparent reversal persisted after equal screening.

## Learning the companion's exact prime status

Use the audit's model after the \(2^{44}\) screen. This fixes all
prior results. Each pair has the same assumed individual rate r below
\(2.36\cdot10^{-7}\), with independent final draws after the modeled
extra local tests. Set \(K=\lfloor(2^{44}-1)/(6D)\rfloor=613014\).
For two open signs at a cell the joint probability is \(r^2 J\),
where the product concerns only the additional local tests.
\[
 J=\prod_p\left(1-\frac1{(3k-1)^2}\right),\qquad
 1-J\le\sum_{k>K}(3k-1)^{-2}\le\frac1{9(K-1)}.
\]
Even learning that the companion is composite increases the target's
assigned rate by a relative amount \(r(1-J)/(1-r)<4.28\cdot10^{-14}\).
This conditions on a binary answer only.

## Learning entire local tables

At every extra p the audit assigns independent uniform units to
address primes and reuses them in all products. The chosen finite
list of p is fixed in advance, with enough local survival probability
to support the assigned marginals. For each target suppose a predictor
can observe the following.

* The **companion** version sees every local strike of the opposite
  sign in the same cell.
* The **full** version sees the strikes and final prime or composite
  outcomes of every other open label. It also sees all random prime
  assignments except one of the two row factors. Hide the factor
  occurring in fewer open labels. The assignments are part of this
  random model.

Write \(b_p\) for the strike chance for the target conditional on
its allowed information at p. Each predictor's conditional prime
rate is \(r\prod_p(1-b_p)/(1-a_p)\), since the final draws are
independent and other labels' strikes are already given in the full
version. The log multiplier is bounded above by the sum of independent
quantities
\[
 Z_p=\frac{\max(0,a_p-b_p)}{1-a_p}\le B_0=\frac1{3(K+1)-1}.
\]
In the companion version \(Z_p\) can be positive only on an opposite
hit. Its expectation is \(a_p^2/(1-a_p)\).

For the full version, the replay counts open labels at each row
prime. Taking the less frequent endpoint of each edge leaves at most
\(m=38041\) other open labels using that hidden prime. There are at
most \(c=1389\) open labels in any one row. At p the Dth power of
the hidden assignment is uniform in a group of size \(6k\). Each
of these labels forbids two values of the hidden power. Let T be
the target's two forbidden values and F the union for the others.

The chance that at least one of the m others is hit is at most
\(ma_p\), contributing at most \(ma_p^2\) to the expected positive
drop in strike chance. On no hits the conditional distribution is
uniform outside F, giving a positive drop of at most \(|T\cap F|/(6k)\).
For each other row, the ratio of the assigned products includes
a separate independent endpoint to the first power. Thus each pair
of forbidden values matches with probability \(1/(6k)\).
In the same row the [column exponent bound](grid_parallel_pelldiskmiddenserectsignsampleaudit.md#why-most-tuples-stay-independent)
gives at most \(3/(6k)\). The companion has no intersection.
Summing the four possible comparisons per other label shows
\[
           \mathbf E Z_p\le(2m+2c)\frac{a_p^2}{1-a_p}.
\]

Take \(H=1\) for the companion or \(H=2m+2c\) for the full predictor.
Let \(u=K+1\), \(d=5\cdot7\cdot11\cdot13\). Each period of k has
2,880 residues with \(\gcd(6Dk+1,d)=1\). Summing over periods and
using a decreasing integral bound gives
\[
 \sum_p\mathbf E Z_p\le
 \mu=H\frac{2880}{9(1-1/(3u))}
      \left(\frac1{u^2}+\frac1{du}\right).
\]
Convexity bounds the exponential moment of each \(Z_p\) by the
chord between zero and \(B_0\). Multiplying, optimizing the exponent
and taking a union bound over all 3,566,711 open labels gives, for
\(x>\mu\),
\[
 \Pr\{\text{any multiplier}\ge e^x\}
 \le3566711\exp\!\left(\frac{x-\mu-x\log(x/\mu)}{B_0}\right).
\]

| Observations | \(e^x\) | Probability upper bound |
|---|---:|---:|
| Companion table | 1.000006 | \(7.60\cdot10^{-9}\) |
| All other open tables and outcomes | 1.009 | \(4.35\cdot10^{-15}\) |

For a policy selecting at most 2,090,000 tests, require the decision
to include each target to depend only on its own allowed observations
and external randomness. One example is deciding which plus signs
to test using data from the minus signs. This condition excludes
rankings that expose each candidate's own outcome via another score.
Sum the conditional rates of selected labels where their own
multiplier is below 1.009, and charge the exceptional event once.
This gives success below
\(2090000\cdot1.009\cdot2.36\cdot10^{-7}+4.35\cdot10^{-15}<0.498\).
The bound depends on the audit's probability assumptions.

## Replay

The default checks the full-size mask and probability bounds.
Run each reduced panel separately with the indicated number from
one through four.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsamplepredict.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsamplepredict.py --panel 4
~~~
