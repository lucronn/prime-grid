# Granting all character tests up to a prime cutoff

## Protocol before sampling · December 21, 2026

The [sparse quartic calculation](gfn_gaussian_sparse.md)
puts the 50% inventory price floor at just over 56,000
nonlinear gates per passing position. At low cost, stress
the reason behind that result. At \(q=1+4mk\), put
\(u=4k\) and let g be the largest divisor of u supported
on rational primes up to B. Give away the entire character
of order g for every candidate, including all its divisors,
their products, and tag setup. Require one powered
orientation only where the complete condition matches,
retaining the same formal keys, after the same split
screen through 36 bits. For \(g>512\) permit completely
free screening. This is a test of the maximum saving from
these tags in the stated architecture.

* Use B=2,3,5,7,11,13,17,23,31,47,61,97,127,251,509,
  1021,4093 and 65521. Measure the spectrum by 4,096
  uniform late prime draws with replacement, Python 3.12
  Random(20261221595). Choose k uniformly from 4,096 to
  \(5\cdot2^{57}-1\), reject composite q, verify with
  FLINT, and retain all repeated occurrences. Group by
  g and report the discarded fraction. Test mean price
  lower bounds simultaneously at total risk .0001
  using Hoeffding on bounded prices. Reproduce a subset
  of the spectrum by a second arithmetic procedure.
* Use only the existing fresh independent odd-generator
  powers, fixed ramified shift and sampled .45 marginal
  cap, with the [physical leading rows](gfn_gaussian_sparse.py).
  Account for arbitrary postselection of a sparse final
  list and common strikes and tags. Require a uniform
  lower activation estimate for every possible group
  subset, allowing 0.5% multiplicative deviation on strata
  with at least \(2^{38}\) positions. Debit any payment
  assigned to smaller strata. Require explicit error
  allowances for the uniformization and the empirical
  prime-count and price tests. Charge the singleton
  variance only once across strata. Check all tag orders
  divisible by four through 512 by an independent gcd
  calculation and check the pair formula on tiny fields.
* Use .49 for the common probability allowance on
  row-count deviations, and check the adjacent integer
  rank weights. Also run .09. Use the same two full
  price transfers including setup, retries, proof
  replay and audits. Report which prime cutoffs still
  rule out filling J with probability one half at the
  earlier and slower prices. A cutoff left open receives
  no speedup credit. No full target test or device work.

## One test for every available order

Write \(z=(1+j)^{53}(a+bj)\) as in the
[quartic calculation](gfn_gaussian_sparse.md#a-triangular-minor-for-any-selected-list).
A strike requires \(z^m=-j\). For every divisor t
of u it follows that \(z^{(q-1)/t}=(-j)^{u/t}\).
In the cyclic group of order u the ratio \(z^m/(-j)\)
must have order dividing \(u/t\). Imposing this for
several t is equivalent to imposing it for their lcm.
Taking all available prime powers up to the specified
prime cutoff therefore gives the single order g test.
Here the cutoff restricts the underlying prime, with
no bound on its exponent. These are necessary tests
for one projection. Only verified proper factors
constitute composite labels.

In the independent odd-generator model each single
tag passes with probability \(1/g\). For a pair of
labels in the same leading group put
\(d=\gcd(g,\Delta_1,\ldots,\Delta_\ell)\) using all
odd cofactor exponent differences. Their joint
probability is at most \(d/g^2\) by conditioning on
the leading generator. Since
\(d=\sum_{t\mid d}\varphi(t)\), the [same second
moment](gfn_gaussian_sparse.md#bounding-character-coincidences)
gives activation at least \(n/(n+K_i(g))\), with
\[
 K_i(g)=g-1+
 \sum_{\substack{t\mid g\\2\le t\le7}}\varphi(t)(M_t(i)-1).
\]
The diagonal accounts for \(g-1\). For distinct
cofactors \(M_t=1\) suffices beyond seven by the
norm bound. Local maxima over all explicit groups
for t=1 through 7 were 21,184, 49, 10, 4, 2, 3, 2.
For the tail they were 53, 4, 3, 1, 1, 1, 1.

## Simultaneous lower prices

For each cutoff and order through 512 with at least
\(2^{38}\) primes, fix any nonempty subset of any
one group. Its mean activation is at least \(1/512\)
because one member suffices. Independent q allow
a multiplicative Chernoff lower bound with .005
relative error even with varying fixed shifts. The
log risk over all subsets, orders and cutoffs is at most
\[
 \log(18\cdot128\cdot9676776)+5101\log 2
 -2^{38}/(2\cdot200^2\cdot512)<-3151.31.
\]
The independent review identified the factor 18 for
cutoffs with different strata at the same g. It is
included in the [checked bound](gfn_gaussian_smooth_gate.py).
For each cutoff all omitted small strata together
cost at most \(128\cdot2^{38}/Q\le .008029422\)
of the largest price. Larger orders have zero charge
from the outset.

Use one event on the sum of squared [row
deviations](gfn_gaussian_sparse.md#inventory-and-price)
at 36 bits, with \(V=1098758.1063932\). For each
risk \(\eta=.49,.09\) the norm is at most
\(\sqrt{V/\eta}\) except with probability at most
\(\eta\). For each order use the largest integer d
where \(B_d+\sqrt{dV/\eta}<J\), substituting its
own K in the payments. The adjacent integer fails
the strict inequality. Thus every qualifying selection
needs more than d weight on this event. Price the
gate bound at rank .995d, rounded down. The same
norm event covers every stratum. The two risk
levels are separate tests.

The sample had 4,096 distinct indices in 116,210
proposals. The SHA-256 of accepted k in little-endian
unsigned 64-bit draw order was

~~~text
cc1848750e39f67a5ae4082ef90a1e8a71cdb44a35fa48e8713daa0c6b6e402d
~~~

For B=2 the counts at orders 4, 8, 16, 32, 64, 128,
256, 512 and above 512 were 2,067, 955, 541, 280,
124, 59, 36, 15 and 19. The largest order-specific
price was always at g=4, with floors 55,754 / 44,018
for the two risks. On this scale a .04 lower
deviation for all 36 means costs at most
\(36\exp(-2\cdot4096\cdot.04^2)<.000073101\).
Deduct both the sampling and rare-order allowances,
then round down. Adding the earlier harmonic and
prime-count allowances and the subset bound leaves
total risks below .50 and .10 respectively.

| B | Draws above 512 | Sample mean gates at .49 | Lower mean gates at .49 / .09 |
| ---: | ---: | ---: | ---: |
| 2 | 19 | 52,630.838 | 49,953 / 39,905 |
| 3 | 129 | 46,163.159 | 43,485 / 35,442 |
| 5 | 286 | 42,219.298 | 39,541 / 32,502 |
| 7 | 454 | 39,157.368 | 36,479 / 30,143 |
| 11 | 571 | 37,201.453 | 34,523 / 28,623 |
| 13 | 700 | 35,210.861 | 32,533 / 27,052 |
| 17 | 814 | 33,617.543 | 30,939 / 25,778 |
| 23 | 1,001 | 31,369.228 | 28,691 / 23,952 |
| 31 | 1,147 | 29,600.045 | 26,922 / 22,509 |
| 47 | 1,364 | 27,162.486 | 24,484 / 20,510 |
| 61 | 1,476 | 25,886.837 | 23,209 / 19,462 |
| 97 | 1,681 | 23,683.844 | 21,006 / 17,645 |
| 127 | 1,824 | 22,157.418 | 19,479 / 16,382 |
| 251 | 2,067 | 19,802.917 | 17,125 / 14,415 |
| 509 | 2,310 | 17,361.455 | 14,683 / 12,387 |
| 1,021 | 2,480 | 15,714.881 | 13,037 / 11,011 |
| 4,093 | 2,765 | 12,921.349 | 10,243 / 8,681 |
| 65,521 | 3,088 | 9,767.412 | 7,089 / 6,044 |

## Full cost comparison

At .49 the floor exceeds the 17,689 / 15,827
limits through B=127 / 251, respectively, on the
tested grid. At .09 these cutoffs are 61 / 127.
For B=127 the .49 floor gives **112,617.766 /
126,446.657 T4-years**, losses of .235100% /
.427837% (.997655× / .995740×). Break-even requires
9.194023% / 18.749864% lower time per gate. B=31
already costs 113,715.546 / 127,544.437 T4-years,
losses of 1.212176% / 1.299728% (.988023× /
.987169×). These use the [full proportional
transfer](gfn_gaussian_pivots.md#inverse-price-test)
including proof, retries and independent replay.

The open cutoffs have a large fraction of uncharged
positions. The floor alone cannot establish affordable
supply or any increase in the chance of discovering a
prime. The independent-image model also overlooks
known relations. For example, when an odd rational
p divides u, \(q\equiv1\bmod p\) and reciprocity
forces \((p/q)=1\). The two Gaussian factors of a
split p have equal quadratic characters in that case.
A useful next test is to preserve rational character
constraints and average activation over all q with
the same selected inventory.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_smooth_gate.py
~~~

The controls tested 1,024 divisor identities, 1,152
shifted probabilities and 15,168 finite-field comparisons.
The first 64 indices also passed direct prime stripping
at every cutoff. The multiplicity pilot, main replay
and corrected confidence check used 5.01 M4 CPU /
5.59 wall seconds combined, peak RSS 135,118,848 bytes.
All work was local with one low-priority process.
