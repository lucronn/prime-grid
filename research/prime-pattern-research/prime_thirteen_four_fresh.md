# Can the top tenth of reflected patterns predict new primes?

The [fresh list](#fresh-power-4-result) had 4,379 primes
in the first tenth against 4,354 expected, a .56% lift.
Both proof methods agreed on all 973,880 outcomes.
Even giving the selector every prime label, the best
[mixture of bands](#measured-ceiling-on-the-new-panel)
at the search model's recall saves at most .545% of
expected tests on this panel.

A [counterexample](#why-correct-individual-probabilities-can-save-zero-tests)
shows why the individual prime probabilities alone cannot
establish a saving for the first discovery. Under independent
labels the [cost model](#how-much-enrichment-would-move-the-total-cost)
requires about 35% more primes per preferred product to
save 1% overall when the preferred set is a tenth of the
stock.

## Protocol before building the validation list · December 24, 2026

The [four-direction ranking](prime_thirteen_four_bins.md#predicting-with-excess-prime-counts)
found 5,087 primes versus 4,941.28 expected across three
exploratory lists. The local adjusted tail was .0944. Test
that specific rule on previously unclassified numbers.
One ranking, one quota and one direction of effect.

* Use the same public [40-bit grid](gfn_family_four_even_census.md)
  of 4,093,353 distinct products. Keep the 36-bit reflected
  features, training labels, assignment types and matching
  rules fixed. Use $P_n(z)=(4z^4)^n+1$.
  Fit on odd zero-based indices at n = 2 after the 16-bit
  screen, seed 20261224963 for the shuffle control. Replay
  the earlier selection digest on the separate 74,415
  products before applying the score. Require the same
  training count and confirm its positives against the full
  power-2 proof digest.
* At n = 4 exclude **every** index divisible by eight, the
  previous power-4 panel. Also exclude every product passing
  the 14-bit power-2 screen. Require disjoint products and
  odd parts from previous training and comparison lists.
  The prior [joint screen](gfn_family_four_transfer_model.py)
  examined aggregate divisibility on this grid. The new
  information is the power-4 prime classification conditional
  on these exclusions and survival to 16 bits at power 4.
  Keep later target screens and confirmation families sealed.
* For each axis take the sum of centered training prime
  indicators conditional on the axis's six-bit pattern,
  divided by the square root of one plus the summed Bernoulli
  variances. Center and compute variances at each training
  stratum's own rate. Sum four scores and round to millionths.
  For edges all scores tie. Within height block, power of
  two dividing z and code assignment type, take the highest
  tenth rounded down. Use PCG64 seed 20261225017 to break
  ties and as the uniform ranking. Include the same ranking
  with shuffled training labels.
* Check the validation list and the selection by independent
  arithmetic and sorting and freeze the ordered hashes before
  calculating new prime flags. Use the [full predecessor
  certificate](gfn_family_four_yield.py) and separately the
  [Pocklington program](gfn_family_four_yield_check.py) at
  every retained product. Require the same sorted list of
  proved primes and stop on any unresolved label. Use one
  low-priority M4 thread offline for each serial run.
* Against matched sampling without replacement at identical
  quotas, report the exact expected hits, hypergeometric
  standard deviation, 19,999 conditional draws and 9,999
  height-block resamples at seed 20261225018. Estimate the
  relative lift needed for 80% power before looking at
  the results, using a normal approximation, two-sided 5%
  critical value and the nominal rate $e^\gamma 16/(4\log_2(4z^4))$.
  Require an upper tail below .025, a 95% lower block limit
  above one, more hits than both controls, and at least 1%
  fewer tests per prime to pursue this rule at another power.
  Hold the model fixed when resampling. List changes to
  excess hits on removing any one height block. Shared grid
  coordinates can correlate blocks.
* Compare actual CPU spent on each mask by timing the
  primary proof routine separately for the eight membership
  patterns. Charge the common setup and screen. Quote both
  cached and fresh ranking, including training. One measured
  pass per product gives an accounting comparison on small
  numbers. A campaign saving requires an independently
  verified reduction including ordering, proofs and
  verification at the target size.
* As a separate sensitivity, grant the exploratory lift to
  the entire first tenth of a deep inventory with uniform
  survival, holding total expected primes fixed. Compare
  full-test counts and prices at matched delivery, allowing
  both the displaced tests and the cost of changing order.
  The 40-bit census and a model of deeper survival do not
  by themselves measure deep enrichment.

## Frozen selection before proving the new outcomes

Of 2,551,970 eligible products, 1,415,737, 1,300,728,
1,111,112 and 973,880 survived to 11, 12, 14 and 16 bits.
Independent screening and sorting agreed on the 973,880
products in 984 strata and 96,962 selected products.
The nominal model gives 43,735.09 positives overall,
4,354.38 in the selection and a standard deviation of
61.19 under matched random choice. The normal estimate
for 80% power is a 3.94% relative lift, above the earlier
2.95% combined lift. A failure to clear the threshold
still leaves room for smaller effects.

* Eligible at 16 bits `3c6da104f39c79920bc654a530e5117e6213fe0e7228ee9cfa86a75a15b72a4e`
* Four directions `42ab0f7277bd530072e1fc6ba1ae6e8b0a8e0eb9021ed635401ee8b7f5957a82`
* Shuffled labels `4e3408003136e398d24fd093fcf88798dd6badbf3e1fa176140239e8553852a4`
* Uniform `6784a4cfa371217209126c25e4ad6336157715caff923fedb9e01994c5c94d5e`
* Combined `79d0a0d1f01c31e68bbef1040a87cf86baac2a9a5d4a7d2fb2e9c7ab8003a459`

## Price and dependence comparison specified before scoring

Use a fixed illustrative 84.5-bit stock in the independent
[pricing program](gfn_family_four_even_margin_check.py).
Scale every cumulative class size by 40/84.5, round down
and take successive differences. Place a tenth of this
stock in the high tier by the same cumulative convention.
Use the earlier 13 recovery checkpoints, charges and
delivery target, no shortage for this deterministic stock,
and a further full day for the new ranking on top of the
existing sorting fee. Use the primary rates including the
static all-step premium. Compare cheapest first to all high
rows first and then the rest, charging in increasing price
order inside each tier. Check the benefit of having the
cheapest rows first at the same reduced job count.

Grant the retrospective 2.949% and 4.570% enrichments in
separate scenarios. Hold total expected primes fixed. Check
also a 10% lift. Compare independent labels to a distribution
with the same individual rates and the original binomial
prime count. For the latter, vary how often the high tier
receives a prime when the stock has one, two or three of
them. Attempt to force every ordering to require the full
baseline quota under the same delivery formula. Check by
finite enumeration and by reconstructing the contribution
of each count at all 13 checkpoints. The premise concerns
what one can infer from mean enrichment alone.

## Fresh power-4 result

Across the 973,880 products the full classification gave
43,744 primes. The four-direction list found **4,379**
against a matched 4,354.41, an excess of 24.59 or .40
standard deviations. This is a .565% enrichment on the
test set. The ranking failed the advance criterion.

| Ranking | Primes | Missed | Recall | Lift | 95% block interval | Upper p | Tests per prime saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Four directions | 4,379 | 39,365 | 10.011% | 1.00565 | .98399–1.02773 | .34685 | .562% |
| Shuffled training | 4,253 | 39,491 | 9.722% | .97671 | .94745–1.00616 | .95290 | −2.384% |
| Uniform | 4,352 | 39,392 | 9.949% | .99945 | .97706–1.02172 | .52190 | −.055% |

Within a stratum of size s with h primes and k slots the
matched mean is $kh/s$ and the variance is
$kh(s-h)(s-k)/(s^2(s-1))$ for s above one, zero for a
singleton. The total standard deviation was 61.19.
The simulated mean and standard deviation were 4,354.60
and 61.10. Leaving out one of 49 height blocks at a time
put the excess between −.87 and 41.60. The empirical
difference at this power is too small to justify applying
the rule to the large search. The prior three comparisons
helped select the rule, so they do not enter this p-value.

### CPU cost of each list

A single [classification](prime_thirteen_four_fresh.py)
split the test set into the eight possible membership
patterns. The primary pass charged 2.1345 CPU seconds of
common preparation and 11.0241 seconds for re-creating
features and training. Cached figures include applying
the saved model to precomputed features. Fresh figures
also include the reflective grid build, code assignment
and fit for both the real and shuffled model together.
The shared setup includes construction of the study split,
a cost that would depend on the application. Checks of
the old digests, independent verification and statistical
reporting are counted in the overall run times below.

| Ranking | Selection CPU s | Certificate pass CPU s | Cached total s | Fresh total s |
| --- | ---: | ---: | ---: | ---: |
| Four directions | .0434 | 6.2535 | 8.4314 | 19.4554 |
| Shuffled training | .0431 | 6.3362 | 8.5138 | 19.5378 |
| Uniform | .0017 | 6.2247 | 8.3609 | 8.3609 |

Including the 27 extra hits over the uniform draw, CPU
seconds per prime increased .22% with cached features
and 131.26% with full training. The cached difference
comes from a single timing and can include run order noise.
It gives no evidence for faster small-number classification.

## Why correct individual probabilities can save zero tests

In the sensitivity below even a 10% relative lift in the
top tenth can coexist with **zero guaranteed reduction**
in the number of jobs. The construction keeps both the
individual prime probabilities and a binomial law for
the total count. It is a distributional counterexample,
with no claim that the actual integers behave this way.

Let M be the fixed inventory size, m the size of the
preferred tier, $\alpha=m/M$, p the original probability
and L the lift. Give every preferred product probability
$p_+=pL$. To keep total expected primes fixed, give the
rest probability $p_-=p-m(p_+-p)/(M-m)$. Write
$\Delta=m(p_+-p)$. With independent labels the best
k-list uses $j=\min(k,m)$ preferred products and has
success probability

$$
 C_{\rm ind}(k)=1-(1-p_+)^j(1-p_-)^{k-j}.
$$

In particular the gain shrinks as the test budget approaches
the whole inventory. Most of the excess in the preferred
tier comes from the remainder that would also be tested.

### Moving probability between counts

Start with independent Bernoulli(p) indicators. Write H
for the total number of primes, T for the preferred count
and $P_h=\Pr(H=h)$. Given $H=h$ the h-subset is uniform
and $V_h=\operatorname{Var}(T\mid H=h)=h\alpha(1-\alpha)(M-h)/(M-1)$.
Change the conditional probability of each h-subset for
h = 1, 2, 3 by **multiplying** by

$$
 1+\frac{\zeta_h}{P_h V_h}(T-h\alpha).
$$

The multiplier averages to one. Checking both endpoints
T = 0 and T = h suffices to prove nonnegativity. The
contribution to $E[T]$ increases by exactly $\zeta_h$.
Thus $\sum_h\zeta_h=\Delta$ gives the required individual
rates by symmetry within each tier.

Consider any fixed k-list with j preferred entries. For
$1\le k<M$, conditional on missing all h primes in the
original law, the mean of T is $h(m-j)/(M-k)$. Multiply
the change in mean by the original miss probability
$\binom{M-k}h/\binom Mh$ and the slope of the multiplier.
Taking the negative gives the change in hit probability,
summed over h,

$$
 \left(\frac jm-\frac{k-j}{M-m}\right)
 \sum_{h=1}^3 \zeta_h
 \frac{\binom{M-k-1}{h-1}}{\binom{M-2}{h-1}} .
$$

An impossible miss contributes zero. At k = M success
depends only on H. The first factor vanishes there.

### A distribution fixed for all lists and budgets

Let b be the original first passing job count, fixed
before considering any other budgets. Put $c=M-b-1$ and
$u=\Delta/(b-1)^2$. Use

$$
 (\zeta_1,\zeta_2,\zeta_3)=
 u\big(c^2,\ (1-2c)(M-2),\ (M-2)(M-3)\big).
$$

Expanding the binomial coefficients makes the sum in
the last display $\Delta((b-k)/(b-1))^2$. Evaluating
at k = 1 gives the required sum of shifts. At k = b the
chance is exactly the original for **every** b-list.
For other k this quadratic is nonnegative, so taking the
preferred tier first maximizes every prefix at once. Its
best chance is the original $1-(1-p)^k$ plus the displayed
change with $j=\min(k,m)$. This also handles randomized
or sequential choices receiving only a binary prime answer
per test. Up to the first success the sequence is the one
chosen on all negative replies, conditional on the internal
random seed. Extra arithmetic feedback lies outside this
model.

The total count law and the tier probabilities therefore
permit a case where extra preferred hits cluster in lists
with several actual primes. The value of a hit for finding
the **first** prime depends on whether another would have
been found anyway.

### Matching the delivery calculation

Use the [existing risk charges](gfn_prefix_recovery.py)
at quota n. At each of the 13 gaps g from 0 through
800,000 let $r_g$ be the recovery risk bound at $n-g$
using the retry grants purchased for n. Set $w_g$ to the
previous risk minus $r_g$, starting with previous risk one.
The scoring formula is
$\sum_g w_g C(n-g)-d$ for fixed debit d. Keep precisely
the same risk assumptions in each case. The weights are
nonnegative. A preferred-first list is therefore optimal
under either label model at every n. The improvement in
the correlated model is zero at the full checkpoint when
n = b, and at each earlier checkpoint is at most
$\Delta(g/(b-1))^2$ there.

The [price calculation](prime_thirteen_four_fresh_cost.py)
checks the weights two ways. A lower bound on every
risk charge is the first-incident term
[used for earlier quota exclusions](gfn_family_join_height.py).
One minus that bound times the full CDF, less d, bounds
the score above. Binary search this increasing upper bound
and check every subsequent integer with the exact scoring
formula through the first pass. This handles any jumps
when the retry grants increase. First passing quota refers
to this specified certificate model.

Exact arithmetic checks every nonempty list on two
inventories of sizes 7 and 8, enumerating every possible
hidden subset. The 382 comparisons include the tilted
probability mass, marginals and success for arbitrary
preferred counts. On the large model, at both adjacent
quotas and every checkpoint the program recovers the
correction independently by counting subsets entirely
inside the lower-tier remainder. The explicit quadratic
and that calculation agree to $10^{-52}$.

### How much enrichment would move the total cost?

The illustrative stock has 1,937,681 products including
193,768 preferred ones. Use 388,736,063,997 late windows,
$p\approx4.516922386\times10^{-7}$ per job and expected
count .87523547. Use the [previous screen and recovery
fees](gfn_family_four_even_margin.md), including the early
screen, proof, restarts and independent verification. The
panel multiplier is 1.1120471, the arithmetic premium
1.967854% and the fixed probability debit .0030142203
plus the small window term. Keep the delivery target at
.500089126765061. All price results here condition on
these rates and a fixed, proportionately thinned inventory.
The actual survival and the allocation by price and score
after the later screen are unknown.

The matched homogeneous control funds 1,548,370 primary
tests and 3,084,583 retry grants for 93,309.6757 T4-years.
It already uses 79.91% of the stock. Under independence
place the preferred products first and order each tier
by cost. The order charge column includes the additional
day and the difference from using the cheapest products
at the reduced test count. That latter schedule supplies
a price floor even if it misses the required yield.

| Assumed relative lift | Fewer jobs | Retry grants | Order charge, years | Ranked T4-years | Years saved | Saving | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .5648% fresh | 244 | 3,084,098 | 1.1944 | 93,296.4321 | 13.2436 | .01419% | 1.000142× |
| 2.949% retrospective | 1,280 | 3,082,039 | 1.1990 | 93,235.1349 | 74.5407 | .07989% | 1.000799× |
| 4.570% retrospective high | 1,987 | 3,080,634 | 1.2018 | 93,193.3038 | 116.3718 | .12472% | 1.001249× |
| 10% sensitivity | 4,374 | 3,075,890 | 1.2114 | 93,052.0720 | 257.6037 | .27607% | 1.002768× |

The fresh row was added after observing the test and
uses its rounded point estimate. These numbers assume
transfer to the full power, fixed total expected yield and
a uniform survival fraction within each price class.

For each desired saving find the largest affordable
preferred-first quota by binary search. At any k the
independent hit probability increases with L in the
range tested. For $k\ge m$ the logarithm of the miss
probability has derivative

$$
 mp\left(\frac{k-m}{(M-m)(1-p_-)}-\frac{1}{1-p_+}\right)\le0.
$$

Check the first passing quota for each of two adjacent
lifts one millionth apart. Even allowing changes in the
number of retries, the **1%** saving budget of 1,532,579
jobs requires at least **35.0809%** enrichment to this
resolution. For 5% the budget is 1,469,492 jobs and the
corresponding enrichment is **151.6248%**. These thresholds
apply to this ordering and price model.

For the alternative count-preserving distribution the
minimum probability multiplier over all four lifts and
all counts is above .6549. Each scenario still requires
1,548,370 jobs for the same modeled delivery. Even at a
10% lift the incremental score at one fewer job is only
$2.352\times10^{-10}$ rounded up, versus a deficit over
$1.33\times10^{-7}$. This counterexample applies to every
ordering using only the tier information. In particular
a favorable marginal yield measured in a high-density
pilot alone cannot demonstrate earlier first discoveries.

## Follow-up specified after classification and initial pricing

The planned top tenth missed the threshold. Could another
range of scores still give a material saving on these very
data? Keep all 973,880 products, their actual frozen
four-direction rankings and 43,744 known primes. Extend the
[threshold comparison](prime_thirteen_four_thresholds.md)
to every **contiguous band** of quantiles, including
interior bands, prefixes and suffixes. Give the choice of
bands all labels and allow arbitrary random mixtures of
single bands. Each action uses the same endpoints across
strata, sampling partial endpoint pixels in expectation.
Charge one equal test per selected item and give away every
feature cost. Exclude wraparound and a union of separated
bands in any one action. This tests the maximum achievable
on these labels even after fitting.

Compare at expected recall 10%, 50%, 90%, and
1,548,370 / 1,937,681, the uniform fraction from the
illustrative 84.5-bit stock. Record the exact optimum and
the mixture attaining it. Require an upper support line at
every possible band and a direct sum at both attaining
points. Verify small synthetic distributions by exhaustive
search. Treat any fitted result as exploratory. A ceiling
below 1% at the price comparison fraction retires single
bands for this ranking at that scale.

### Optimizing all bands in a scan of the endpoints

Let x be a fraction of each stratum. For prime i at
zero-based rank $r_i$ in size $s_i$ the inclusion probability
in the prefix is $\min(1,\max(0,s_i x-r_i))$. Define H(x)
as the sum over primes. For a band $[x,y]$ the pair of
expected test fraction and expected hits is

$$
 (y-x,\ H(y)-H(x)).
$$

The [optimizer](prime_thirteen_four_fresh_bands.py) uses
the [existing prefix vertices](prime_thirteen_four_thresholds.py).
The curve changes slope only at a prime's start or end,
so include those endpoints and 0 and 1. For a price t
per unit fraction write $G(x)=H(x)-tx$. Maximize
$G(y)-G(x)$ by scanning y in order and maintaining the
smallest G seen so far. A maximum occurs at two vertices
or an empty band since G is piecewise linear. This finds
a supporting line over all continuously variable bands
with one pass through the sorted vertices.

Start with the empty and full bands. Use their chord slope
as t and ask for the maximum. If any point is above the
chord, replace the point on the same side of the target
hit count with that maximizing band. The cost at
the target falls strictly unless the old right endpoint
already has the target count and is kept. In that tie the
chord slope falls strictly. Only finitely many pairs of
vertices are available. When the inequality holds
everywhere, the chord is an upper bound
on expected hits for every mixture. Interpolation of its
two touching bands attains it.

Integer cross products compare the fractions. A second
scan runs backwards, comparing every start to its best
future end. Direct summation of individual inclusion
probabilities checks the touching bands. Exhaustive tests
of all 31 nonempty prime arrangements on two strata of
sizes 2 and 3 and four target recalls agreed with all
124 optimized mixtures.

### Measured ceiling on the new panel

The 81,917 distinct endpoints define 3,355,156,486
nonempty intervals. With this ranking, access to all
labels and free scoring, the most that any mixture of
these bands can save at the comparison recall is
**.54423% of expected tests**. The optimization took
.287 CPU seconds once the data were available.

| Expected recall | Minimum fraction tested | Best saving with prefixes or suffixes | Best saving with any single bands |
| ---: | ---: | ---: | ---: |
| 10.0000% | 9.6167% | 1.932601% | 3.832710% |
| 50.0000% | 49.3928% | 0.871258% | 1.214375% |
| 79.9084% | 79.4735% | 0.411782% | 0.544227% |
| 90.0000% | 89.6802% | 0.249142% | 0.355325% |

The attaining policy chooses band B with the weight below,
otherwise A. Fractions increase from the highest score.
The program prints the exact rational weights and costs.

| Expected recall | Band A | Band B | Weight of B |
| ---: | --- | --- | ---: |
| 10.0000% | 888/2321 to 929/2227 | 4741/6092 to 3426/3647 | 48.6599% |
| 50.0000% | 225/341 to 926/977 | 1835/5766 to 926/977 | 60.2943% |
| 79.9084% | 1419/4696 to 2731/2867 | 191/6689 to 2731/2867 | 52.7538% |
| 90.0000% | 1419/4696 to 2731/2867 | 191/6689 to 2731/2867 | 90.0565% |

For the comparison row the exact minimum fraction tested is
$7928466052342102908/9976235767849363067$. The choice of
band depends on the observed prime locations. These savings
bound an in-sample optimization only. A fractional 10%
recall constraint also differs from taking the first 10%
of products rounded down within each stratum in the
original prediction test.

## Decision

Retire this trained four-direction ranking and further
single-band tuning at the comparison recall. At the
modeled depth a predictor needs to change which products
can be skipped near the end of a long search. Test future
signals directly for fewer primes in the fraction they
would leave untested, controlling for existing screens and
job prices. A model for joint discovery also needs evidence
about how hits are distributed across lists with one or
multiple primes.

Keep the [campaign estimate](gfn_family_join_warm.md)
of **93,490.705158 conditional T4-years** for modeled
delivery .500089126765061. The smaller-power experiment
found no validated reduction at target size.

## Reproduction and resources

Use the [two independently generated inventories and rank streams](gfn_family_four_even_census.md#replay)
and the [single-thread environment](prime_thirteen_four_bins.md#reproduction-and-resources).
The [validation script](prime_thirteen_four_fresh.py) prints
the prediction digests before scoring. The
[second implementation](prime_thirteen_four_fresh_check.py)
generates the forbidden residues from primitive roots,
screens in a different order, checks the selection by a
global sort and runs the alternate proof. Both proofs
agreed on the full ordered list of 43,744 primes. Its
SHA-256 digest for ascending little-endian unsigned 64-bit
z is `25d6f56da399270d47e7ce3372947a6cd50b14af2de354f83d434a79c51fc8ac`.
The band sweep recovers this list using the Euler condition
and checks the digest before looking at ranks.

~~~sh
nice -n 19 python -B prime_thirteen_four_fresh.py live.bin
nice -n 19 python -B prime_thirteen_four_fresh.py live.bin --prove lucas
nice -n 19 python -B prime_thirteen_four_fresh.py check-live.bin --prove pocklington
nice -n 19 python -B prime_thirteen_four_fresh_cost.py live.bin ranks.bin check-ranks.bin
nice -n 19 python -B prime_thirteen_four_fresh_bands.py live.bin
~~~

| Run on one low-priority M4 thread | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Freeze | 24.03 | 24.56 | 710,082,560 |
| Full predecessor | 88.62 | 89.59 | 772,816,896 |
| Independent Pocklington | 79.15 | 80.16 | 783,302,656 |
| Price and dependence | 1.44 | 1.69 | 155,877,376 |
| Band sweep and digest recovery | 79.29 | 81.15 | 774,930,432 |

These runs used one CPU thread at a time and zero GPU hours.
