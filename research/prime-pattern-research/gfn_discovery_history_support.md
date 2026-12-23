# Does base-neighbor information transfer to million-digit prime reports?

## Protocol before fitting or intersecting the lists · December 23, 2026

The [small-power study](gfn_discovery_support.md) found that scoring
small divisors of a base and three nearby values lost to direct
screening. The identities at the training exponent need not hold at
larger exponents. Test one specified transfer on [archived PrimeGrid
reports](gfn_discovery_history.md#reported-primes-and-coverage).
These historical reports have been used for other rules. This is
a retrospective falsification test. Keep the n=18 reserve, deeper
target screens and any unpublished prime labels sealed.

* Use $B^{2^n}+1$. Fit only on n=16, $2^{28}\le B<9\cdot2^{26}$.
  Transfer once to n=17, $2^{26}\le B<2^{28}$. Require B congruent
  to 2 modulo 4, coprime to three, with odd part greater than one
  and not a perfect power. The odd parts lie in disjoint ranges,
  above the maximum odd part of the n=18 reserve. Apply the exact
  factor screen through 30 bits to both. Count reported positives
  by base. Unreported survivors remain unresolved.
* For every odd prime r through 47 let the code be 1 through 4
  when r divides $B,B-1,B+1,B^2+1$ respectively, adding 4 for
  divisibility by $r^2$. Use zero when none applies. Omit the
  constant valuation column. Use all 91 unordered pairs. If the
  training totals are M bases and H reports, use the integer weight
  $\lfloor 2^{30}(M h +128H)/(M(m+128))\rfloor$ in a pair cell
  with m bases and h reports. Sum without tuning and prefer larger
  scores. No training on survival of the extension band.
* In each of the 48 consecutive blocks of width $2^{22}$ in B
  on n=17, let S be the common survivors and D those also surviving
  through 31 bits. Take $K=S-\lfloor S/5\rfloor$ from each of
  S and D. Require D at least K. Use the [existing deterministic
  priority](gfn_discovery_history_gaps.py) for ties and two
  priority-only controls. Freeze all four lists before intersecting
  with the n=17 reports. Record a digest that covers every selected
  base, plus counts retained with and without the extension.
* Primary statistic is reports retained by score on S divided by
  the exact conditional uniform expectation $\sum_i H_i K_i/S_i$,
  with $H_i$ the reports in block i. Require lift at least 1.10,
  one-sided p below .025 under the [within-block shuffle](gfn_discovery_history.py)
  and a two-sided 95% whole-block bootstrap lower limit above one.
  Use 16,383 PCG64 resamples with seed 20261224170 and ratio of
  totals. Also require this list to beat the expected report count
  under direct extension at equal quota and pass the same lift,
  tail and interval gates when reranked within D (denominator D).
  The gates are conjunctive. Quantify both missed positives and
  how much of the lift is predicted merely by surviving to 31 bits.
  Compare both realized priority controls. Verify counts in a
  separate C++ implementation and check progression moduli directly
  for reports. Do not promote a failure to a new subgroup test.
* The most an 80% selection can give at uniform exposure is 1.25×
  yield before overhead. Measure feature and screen cost separately.
  Check the consequences for test count, proof, retries and actual
  stock under an assumed gain. Any proposed transfer to the
  [fourth-power grid](gfn_family_four_even.md) needs a mechanism,
  independent replication and matched costs at that scale. Do not
  change the campaign estimate on historical counts alone. Use
  low-priority, single-thread runs and no cloud or accelerator.

### Frozen before the n=17 intersection

The 91 × 81 training table on 33,808,658 survivors and 960
reports has little-endian signed 64-bit SHA-256
`1b2c46130dcf55e6af82c64ff1e0f3d53111addb6c953c11efd03d0774ac3838`.
The 30-bit and 31-bit pools have 19,938,265 and 19,284,396
members. Each policy takes 15,950,633. The [four policies](gfn_discovery_history_support.py)
packed with both eligibility bits in increasing B order have
SHA-256 `5be68c1a0029184d72db4f0619bfe288291670ac039a8568324818fded8a0c4e`.

Also check whether a score trained on general bases has common
feature support with the actual target family. Tabulate reachable
codes over every residue modulo each r² for B = 4z⁴, excluding
multiples of three in the coordinate at three. Count joint and
pairwise coverage on all physical 40-bit survivors versus the
domain of general bases. This is a label-free diagnostic. It
cannot rescue a failed ranking.

## Historical result

**Retire the score.** Among 309 reported primes of 1,025,872 to
1,104,785 digits, the original ranking kept 250. A uniform draw
after the direct extension would keep 255.58 in expectation. After
that extension the ranking kept 254, below the uniform expectation.

| Policy | Kept | Missed | Recall | Lift vs own pool | 95% block interval | Upper p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Priority at 30 bits | 260 | 49 | 84.14% | 1.05178 | 1.00334–1.09681 | .03735 |
| Score at 30 bits | 250 | 59 | 80.91% | 1.01133 | .94444–1.07495 | .37669 |
| Priority at 31 bits | 265 | 44 | 85.76% | 1.03686 | .99073–1.07987 | .08743 |
| Score at 31 bits | 254 | 55 | 82.20% | .99382 | .93044–1.05325 | .62841 |

The two null means are 247.200329 and 255.580140. The initial
ranking lost 15 reports relative to direct extension with the
fixed priority. The paired 95% interval for this difference is
−36 to +5 reports. Of the score's first list, 15,427,744 survived
to 31 bits. Conditioning on exactly those counts by block changes
its null expectation from 247.200329 to 247.196727, with p .37649.
The extension removed 653,869 bases outright. Its extra 389
progression primes took .320 CPU seconds to apply, versus 3.374
to score all survivors and 9.892 to fit the model. The 30-bit
screens used 822 and 422 progression primes respectively.

The [independent implementation](gfn_discovery_history_support_check.cpp)
used packed sieve words, opposite root pairs, 128-bit training
arithmetic and separate order statistics. It matched all six bits
of eligibility and selection at all 50,331,648 possible positions
and all 48 report summaries. The ten integers per block with
single spaces and LF endings have SHA-256
`a4576f2f0bd299b08645c63252c5af23ff6f93547415ed9ac4139dc7a841e855`.
Modular checks rejected zero reports. Neither check establishes
primality for every report. Reporting bias and repeated use of
these panels limit extrapolation. The bootstrap measures variation
among blocks. The p-values condition on the actual counts within
blocks and assume exchangeability under the null.

## Why fourth powers have different features

Take $B=4z^4$ in the [fourth-power study](gfn_family_four_even_census.md)
with $3\nmid z$. For odd prime r dividing B, the code must be 5.
All other nonzero roots of the three neighbor polynomials are
simple, so each lifts uniquely to $r^2$. The number of roots
modulo r is determined as follows.

* $B-1=(2z^2-1)(2z^2+1)$. The signs of $2$ and $-2$ give
  4, 2, 0, 2 roots for r congruent to 1, 3, 5, 7 modulo 8.
* $B+1=(2z^2-2z+1)(2z^2+2z+1)$. Each discriminant is −4.
  There are four roots exactly when r is 1 modulo 4.
* $B^2+1=(2z^2)^4+1$. A root requires $2z^2$ of order 8.
  Then r is 1 modulo 8 and 2 is square. Such order-eight
  elements are squares exactly when 16 divides $r-1$, giving
  eight roots. Only 17 in the feature list qualifies.

[Enumeration](gfn_discovery_history_support_domain.py) checked
10,462 local residues against those counts. The Chinese remainder
theorem gives 58 supported single codes, 1,553 supported pair
cells and 264,241,152 possible fourteen-code tuples for the
family before imposing the axes and other restrictions. For a
general B uniform modulo the product of the fourteen squared
primes, conditional on $3\nmid B$, just **0.610048%** of the
mass has a tuple possible for a fourth power. The fractions at
3, 5 and 17 alone are 1/2, 6/25 and 69/289. For any fixed set
of additional distinct prime moduli above 47, restricting a
tuple or union of tuples leaves z uniform at these new moduli
over a complete joint period. This observation also allows
separate sieve restrictions at other coprime moduli. The
finite product grid has no such uniformity guarantee.

| 30-bit pool | Rows locally compatible | Fraction of compatible pair observations | Distinct tuples shared with physical list | Physical rows covered |
| --- | ---: | ---: | ---: | ---: |
| n=16 | 205,895 of 33,808,658 | 56.6796% | 6,383 | 496,517 |
| n=17 | 121,265 of 19,938,265 | 56.6815% | 5,002 | 416,828 |

The 4,093,353 physical 40-bit survivors occupy all 1,553 pair
cells but just 763,709 whole tuples, with a maximum of 5,725
rows per tuple. Only 559,554 physical rows (13.6698%) share
their entire tuple with any eligible historical row in either
pool. Those are matches to **inputs**, including unresolved rows.
The pairwise fit can score unseen combinations. This count
describes the difference in the joint distributions and imposes
no accuracy ceiling by itself.

## A campaign bound for a future ranker

The [sensitivity calculation](gfn_discovery_history_support_price.py)
uses the [incumbent grid and prices](gfn_family_intervals.md) at
82.6875 bits, independently of the fourth-power diagnostic. The
campaign needs a large part of the surviving population. A ranking
that concentrates discoveries in its best 80% must account for the
remaining candidates if the first group cannot supply enough tests.

### Sufficient calibration with random order inside each group

Let C be the available count and $H=\lfloor4C/5\rfloor$. Commit to
a score before outcomes, independently shuffle each group, and
try the H highest first. Use the conditional independent discovery
model, allowing unequal probabilities within either group. Given
the realized pool and scores, suppose the whole-pool mean success
probability is at least p and the high group's mean at least Lp,
where $1\le L\le1.25$. The second constraint is vacuous for H=0.
A historical report lift does not establish these assumptions.

For a prefix using $m=\min(k,C)>0$ candidates let
$t=\min(m,H)$ and $w=(m-t)/(C-H)$. Its expected probability
sum is at least $pU$, where $U=(1-w)Lt+wC$. For m above H,
this follows by taking fraction w of the whole sum and
fraction $1-w$ of the high sum. Below H it follows by uniform
sampling. We have $U\ge m$ and
$U\ge Lt+(5-4L)(m-t)$ since $H/(C-H)\le4$.

Apply the [within-group permutation argument](gfn_wave_prefix_law.md)
after the full screen. In each group a uniform sample's mean product
of failure probabilities is at most the corresponding power of their mean
by the elementary symmetric mean inequality. Combining the two
group means by weighted AM–GM bounds the full failure probability by
$(1-pU/m)^m\le(1-p)^U$. The last step uses Bernoulli's inequality
with $U/m\ge1$. Thus putting $h=-\log(1-p)$ and $F(x)=1-e^{-hx}$,
the chance of a discovery through that prefix is at least
$F(Lt+(5-4L)(m-t))$. This also follows directly for the simpler
model with two constant log hazards Lh and $(5-4L)h$. The mean
probability argument requires no separate lower bound on the
weaker group's rate. Direct enumeration checked 22,129 heterogeneous
prefixes, including 4,980 with a weaker-group rate below
$(5-4L)p$. Dependence between outcomes could invalidate the
failure-product argument.

### Use the observed survivor count

Use just [one of the sampled prefixes](gfn_discovery_prefix42.md#survival-calculation),
rank 3,591,155 of 3,603,715 distinct shallow candidates. The
[83-bit extension](gfn_discovery_fingerprint.md#an-83-bit-quota-with-the-original-candidate-pool)
gives conditional mean at least $\mu=1{,}723{,}754$ using .48.
Let M be the [fourth centered moment cap](gfn_discovery_height_blocks.md#which-candidates-fit)
for that prefix. Given an actual C, rank all C survivors.
For analysis only take $X=C\mu/E[C]$. Then $X\le C$, $E[X]=\mu$,
and $E[(X-\mu)^4]\le M$. Put $a=4(L-1)$ and $b=5k/4$ for
a planned prefix $k\le\mu$. Its effective exposure is at least

$$
g(X)-a,\qquad g(x)=(1-a)\min(k,x)+a\min(b,x).
$$

Indeed $g(C)$ uses a fractional high count, and flooring that
count loses at most $(4/5)(5L-5)=a$. The function is increasing.
Define $J(d)=\min(M^{1/4}/2,27M/(256d^3))$ for positive d and
$J(0)=M^{1/4}/2$. Either centered one-sided excess beyond d has
mean at most J. Use equal positive and negative first moments at
zero and maximize $(x-d)_+/x^4$ for the tail.

If $\mu\le b$, set $A(x)=(1-a)k+ax$. Subtracting $g(X)$ from
$A(X)$ leaves $(1-a)(k-X)_++a(X-b)_+$. Taylor's theorem gives
$E[F(A(X))]\ge F(A(\mu))-h^2a^2\sqrt M/2$ since $|F''|\le h^2$
on nonnegative arguments. For $\mu>b$ take $A=Lk$ constant.
The two excesses then use $(k-X)_+$ and $(b-X)_+$, and the
curvature charge is zero. In either case subtract

$$
 h\big[a+(1-a)J(\mu-k)+aJ(|b-\mu|)\big]
$$

from the applicable bound, using the slope cap h. Clip below
at zero. Apply this bound at every [recovery prefix](gfn_prefix_recovery.py)
with the original nonnegative differences in risk as weights.
Keep the grid debit and remaining tail allowance. The direct
probability check covered 2,268 small random-stock examples.

For comparison, cap C at S before ranking and use the same
calibration assumption on that capped pool. For S divisible by
five, a shortfall of j deletes exactly j entries split between
the two groups. Every prefix loses at most Lj in exposure.
Subtract $hL\cdot27M/[256(\mu-S)^3]$ from the full-stock delivery
bound. Direct enumeration checked 30,555 small prefixes.

### Matched delivery and prices

The calculation uses 442,688,211,600 screening windows and
$h=4.420036713635514\cdot10^{-7}$. Keep proof, independent replay,
all retries at the reserved tariff, both screening margins and
one extra day for ranking. Bound variable charges by the lower
and upper length endpoints of each of the twelve [price classes](gfn_family_distinct.py),
respecting all capacities and using distinct primaries. Charge
the maximum possible list for the sufficient price. The original
target is .5000891267650605254 including recovery and debits.

| Assumed L | Jobs with flexible pool | Retry grants | Upper T4-years | Reduction vs reference |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,311 | 3,152,033 | 93,576.272 | −0.0915% |
| 1.05 | 1,546,950 | 3,081,761 | 91,527.260 | 2.1002% |
| 1.10 | 1,488,015 | 2,964,638 | 88,112.239 | 5.7529% |
| 1.25 | 1,265,849 | 2,523,099 | 75,238.086 | 19.5235% |

At L=1.10 the modeled delivery bound goes from .500089004891 to
.500089136665 on the last job. A cap of 1,673,750 would require
1,521,349 jobs and 90,043.796 T4-years at the checked crossing.
A cap of 1,718,750 gives 1,491,768 jobs and 88,329.709 T4-years.
Using the random stock bound saves 33,334 planned tests against
the first fixed cap **if** the ranker has the assumed yield.
The rich group alone at the first cap gives only .475470 delivery.
In the constant log-hazard model even granting every job the
maximum 1.25 rate and dropping all delivery losses still takes
at least 1,254,878 jobs. This floor applies only to that model.

| Desired modeled saving | Funded jobs | Sufficient L at cap 1,673,750 | Sufficient L with flexible pool |
| ---: | ---: | ---: | ---: |
| 1% | 1,564,700 | 1.040372 | 1.027680 |
| 5% | 1,500,163 | 1.118307 | 1.091851 |
| 10% | 1,419,491 | 1.160091 | 1.133783 |

These are sufficient modeled crossings at one part per million
resolution. Prices and adjacent integer counts were checked. A
protocol that changes C can change the calibration itself. No
improvement in hardware speed or actual prime yield follows.

For scale, with independent reports, null retention .8 and
one-sided size below .025, 309 reports have 96.24% power for
1.10× retention lift and **13.27%** for 1.02768×. At that
smaller effect, 2,500 and 3,500 reports give 79.71% and 91.41%
power. This binomial illustration concerns rejection of a uniform
null alone. It excludes the other promotion gates. The present
study can miss small improvements. Retain the current estimate
of **93,490.705158 conditional T4-years**.

## Reproduction

Use Python 3.12 with NumPy 2.5.5, python-flint 0.9.0 and
gmpy2 2.3.2. Run in the research directory, one low-priority
thread, with assertions enabled. Use a new scratch directory
and the [40-bit census](gfn_family_four_even_census.md#replay)
for the domain check. In the published project the census file
is at `../experiments/even-census/live.bin`.

~~~sh
scratch=$(mktemp -d)
python -B gfn_discovery_history_support.py freeze "$scratch/lists.bin"
clang++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic gfn_discovery_history_support_check.cpp -o "$scratch/replay"
"$scratch/replay" "$scratch/lists.bin" > "$scratch/verified.txt"
python -B gfn_discovery_history_support.py evaluate "$scratch/lists.bin" --replay "$scratch/verified.txt"
python -B gfn_discovery_history_support_domain.py "$scratch/lists.bin" ../experiments/even-census/live.bin
python -B gfn_discovery_history_support_price.py
~~~

The [original scoring helper](gfn_discovery_support.py) and its
refactor gave identical codes on 61,440 admissible small cores.
Final M4 CPU seconds were 17.70 to fit and freeze, 2.64 for the
independent replay, 1.25 for intersection, 5.12 for the domain
check and 2.31 for the price sensitivity. Peak resident memory
was 510,181,376 bytes. Development and control runs are additional.
No GPU, paid runtime, full-size primality tests or reserved outcomes.
