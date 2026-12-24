# How accurately would a pattern have to locate one prime?

Ranking by reflected pixels along four directions put
more primes than expected in the top tenth at two smaller
powers. On a separate set, the rule and a random draw each
found 652 primes in 7,085 tests.
The [measurements](#predicting-with-excess-prime-counts)
give no validated saving for the 100-million-digit search.

On the full 4,093,353-product grid, 859 overlapping groups
would be enough to locate a rare prime under [specific assumptions about noisy measurements](#overlapping-reports-can-tolerate-much-more-noise).
The unresolved step is how to measure whether a group
contains a target prime. Every group contained smaller
primes, so that proxy eliminated zero candidates.

## Protocol before counting the classes · December 24, 2026

The [reflected-pair experiment](prime_thirteen_four_mirrors.md)
used about 90% of each reduced panel and found little benefit
from counting the matches. For a much larger shortcut, consider
the opposite extreme. Can even a perfect report about the
**entire pattern** on the actual grid get the choice down to
a few full tests? Could sharing that report across similar
candidates improve tolerance of false alarms?

* Use the [public 40-bit inventory](gfn_family_four_even_census.md)
of 4,093,353 distinct products. Take only the first address in
row-major order. As before, all copies of the product must lie
in the interior to score it. Give every edge exception its own
singleton class for free. Measure the 24 bits of reflected
pairs from the 36-bit screen. Check counts by a second
implementation using 2D slices. Verify equal totals for all
15 partitions, including every class size and multiplicity.
Work on one low-priority M4 thread. Use only the public census,
known smaller examples and synthetic outcomes.
* Compare total count, four counts by direction, six counts
by radius and all bits up to radius R from 1 to 6. At each R
also identify patterns related by square rotations and
reflections. Compare 1, 12, 14 and 18 tests, and the first
passing integer for half probability. Give the searcher a
perfect binary report for every class containing any prime,
then allow exact counts as well. Compare these ceilings to
a fixed grouping into sets of k, and to one report per row.
The statistical model is conditional on the observed grid.
* Use gross .5 as a necessary condition, granting all data,
ranking, recovery and proof for free. The optimistic 18-job
scale comes from the [earlier price bound](gfn_family_four_profile.md#what-if-the-joint-order-has-millions-of-bits).
The other quotas illustrate possible headroom. Also check
.503103347065061, the delivery target plus the existing
fixed deduction, still waiving all other risks. A passing
calculation cannot by itself certify a funded search.
* Use independent identically distributed labels with success
probability $p=1.781072417990198\cdot40/332192639$ at the
shorter end of the cost model, and $.99$ times the analogous
rate with denominator 333190935 as a stress. These models
extrapolate the density to the already available 40-bit cut.
They assume no new information from the unexamined tail.
Bound the effect of exact counts beyond occupancy and derive
a separate cap using only marginal upper bounds with uniform
ties. Validate on small populations.
* For a hypothetical simultaneous report per class allow
independent false alarms on empty classes at a common rate f,
with no missed positives. Allow multiple classes, adaptive
choices on negative full tests and arbitrary partitions
decided before receiving any reports. Derive and test the
optimal policy, integrate its probability at one false alarm
per million and bracket the largest f reaching .5. Include a
single-row control and k-row blocks. Seek a partition-free
bound via the number of empty-row false alerts before the
first hit. Verify the formula independently by enumerating
small flag and label vectors and optimizing over all paid
choices. Compare with the [one-class analysis](gfn_noisy_classes.md).
A shortcut requires a practical source of the information
and a savings after all costs. No real target labels are used.

## Overlapping groups after the census

The full oriented word gave 3,274,835 classes with largest
size 15, while removing orientation gave 2,154,048 classes
with largest size 41. Try overlapping groups to share reports
and to tolerate errors. This is a conditional **decoding**
experiment. The hard part of computing evidence about primes
within a group is an open dependency.

* Add a unique identifier to distinguish copies of a word.
Keep the first interior product at each original 24-bit word,
then use the lowest unused words for the remaining copies
and every border product. Code all 4,093,353 products.
Read the four base-64 digits as evaluations of a cubic
over the integers modulo 67 at 0 through 3. Complete the
evaluation table through 12. A pool is the set of words with
one specified value at one specified evaluation point.
Compare forward differences with an independent interpolation
of every entry. Verify each assignment is reversible.
* For independent reports about whether each pool contains
one or more primes, count the positive reports containing
each word. Try at most k accepted words in decreasing score
order, breaking ties by increasing code. Start with 11 or
more positive reports out of 13, 95% sensitivity and 5%
false positives per pool. Use the two priors, caps and
gross targets above. Prove bounds conditional on one, two
or three genuine winners by counting the possible spurious
matches on four coordinates. Include arbitrary placements
and label-count stresses. Give zero credit for more than
three. Check rational bounds independently. Then optimize
integer thresholds from 1 to 13 and bracket tolerated false
rates with sensitivity held at 95%. Include a common-error
stress. Compare with the maximum accuracy of disjoint
reports at the same false rate, granting perfect sensitivity
on the disjoint side.
* Test the actual decoder over the full inventory with
synthetic sparse marks, including zero, one, two and three
marked positions under independently generated 5% errors
(seed 20261224827). For every positive count include both
the first consecutive codes and uniform distinct positions.
Also run noiseless controls and a common error. Test
the deliberately adverse case where enough messages about
a real winner are suppressed. Account for building, steering,
decoding, primary and verification time separately. Require
a repeat with the second inventory. A successful decoder
earns no prime-search credit until the pool question can
be answered cheaply and independently with the stated accuracy.

## Tests of the missing input after the decoder run

At the 95% / 5% operating point the calculation gives a
nominal probability floor above .557 even with one final
test. Determine how much of that result could be reproduced
by existing techniques. Freeze the following checks before
running them.

* On the two disjoint preexisting 16-bit reduced panels of
the [axis experiment](gfn_family_four_axis.md) record whether
each of the 859 nonempty queries contains any known prime at
power 2 or 4. Check the archived positive digests and count
the fraction of codes admitted by those reports on the
large grid. Compare the first four code rows with the nine
interpolated rows. Check the exact occupancy of the 12 empty
symbols separately. No further training is justified from
a feature which is constant across all candidates.
* Test the price of obtaining the 13 reports by querying
individual primality flags. Compare the full joint report
law of no marks to one hidden mark. Compute the transcript
distance, the expected number of required distinct queries
under the empty input, and an independent finite check. Also
consider reports obtained by aggregating noisy individual
alarms with a shared set of false positives.
* Reprice a short list under the [stop-on-dispute policy](gfn_class_screen.md#charging-an-independent-verification)
using the current largest primary and retry prices. Give
one winner four generic replays and one wide independent
path. Include setup, sorting and protection. Reuse the
published 40-bit screen and quote the remaining budget
for obtaining the reports if at most a year were available.
Keep the full reserve campaign as the reference. These
sensitivities can reject an approach or set a target for
an invention. They cannot establish an actual speedup.

## Distribution check after the power-4 replay

Both reduced panels lit every nonempty pool. The conditional
decoder bound instead demands a sparse number of positives.
Test how much of the independent-prime assumption is needed
for that calculation. Keep the conditional pool-error law,
the 11-vote cutoff and one final job. Use only the first
four expected binomial coefficients of the unknown count H.
Interpolate the three proved conditional hit floors at
H = 1, 2, 3 with zero at 0 and 4. Check all signs of the
forward differences at four. If it minorizes the score for
all H, invert the moment constraints on support 0 through
4 and test whether the worst case is attained. Disturb
all four moments by the same relative tolerance in whichever
directions reduce the bound most. Test the first failure at
the fixed-debit target. Try a count supported on 0, 1, 2
and 64 to check whether even exact three-way independence
suffices. These are distributional stress tests for the
proposed decoder. No assumptions are inferred from the
observed number of small primes.

## Transfer test specified after the saturated reports

A pool containing 41 known primes and a pool containing 614
give the same binary answer. Test whether **excess counts**
can predict primes in separate products. Use the released
[axis split](gfn_family_four_axis.md) with the 16-bit
direct screen on all three lists. Train on the odd indices
of the 40-bit census at power 2. Evaluate at power 2 on
indices 2, 4 or 6 modulo 8 and power 4 on multiples of 8.
These are previously examined data. Only the training
labels enter the rankings.

* Match by height block $\lfloor z/2^{30}\rfloor$, power of
two dividing z and assignment type (original, reassigned
interior, edge). Within training stratum let p be the prime
fraction. Score each pool by $\sum(I-p)/\sqrt{1+\sum p(1-p)}$
for prime indicator I, checking the sums against a table of
stratum counts. Rank by descending sum of the 13 pool scores
rounded to millionths. As a diagnostic, use just the four
original directions, including the true reflected pattern
of every tied interior product. Give edge products identical
scores in this diagnostic.
* Shuffle the training labels within strata as a control
using PCG64 seed 20261224963. Use the same seed plus power
for evaluation priorities within strata, shared across ties
and uniform selection. Take 90% per stratum rounded down as
the primary comparison and 10% as a diagnostic. Freeze all
selected products with a digest before joining outcomes.
Require agreement with both complete prime lists as well
as the power-2 evaluation digest.
* Compare hits with matched expectation at equal test counts.
Use 19,999 conditional random selections and 9,999 height
block resamples at seed 20261224963 plus 100 times power
plus percentage. Require at least 1% fewer tests per
expected prime, more hits than the uniform and shuffled
controls, a lower 95% lift endpoint above one and upper
tail below .025 on **both** primary panels to take the
13-pool score to independent validation. Keep the other
comparisons descriptive. Charge training and setup before
any campaign credit.

## Check on separate products planned after ranking

In the exploratory top tenth, the four original directions
found 3,542 versus 3,446.95 expected at power 2 and 893
versus 853.97 at power 4. Test this particular rule once
more, keeping the model and tie convention fixed. From the
existing power-2 archive, take multiples of eight in the
zero-based census indices. Remove every product in the
power-4 14-bit survivor list, then impose the power-2 16-bit
screen. This gives products and odd parts disjoint from
training and both test lists. These outcomes already
contributed to the full archival digest. Reranking this
subset is a retrospective check.

Use only the top tenth rounded down in the same strata.
Verify the list independently by global sorting. Include a
uniform control and a shuffled fit of these same four
directions. Use seed 20261224963 plus 8 for tie priorities
and plus 810 for random selections and block resampling.
Freeze before scoring. Require the same 1% saving,
superiority to both controls, one-sided tail below .025
and lower 95% lift limit above one for further testing of
this exploratory rule. Check supply at the higher of the
two original exploratory lifts under the nominal model.

## Combined diagnostic after the separate check

The extra products gave 652 hits under both the direction
rule and uniform selection. To quantify the cumulative
evidence, sum the hits on the top tenth by direction,
first over the two original panels, then over all three.
Add the corresponding random draws by index across the
separate seeds. Check the simulated mean and standard
deviation against the exact matched mean and the variance
of independent draws without replacement within strata.
Report upper tails with the observed draw added and a
Bonferroni sensitivity for eight comparisons (two rules,
two quotas and two choices of panel count). These are
post hoc diagnostics conditional on the randomization
model and the partition. This adjustment covers only this
local menu. The project has examined other features and
ranking rules on the same historical labels.

## What the grid can distinguish

The actual 24-bit pattern has enough resolution to isolate
a very small set. It says little about **which** pattern to
choose. Even if every class containing a prime were marked,
a ranking by total count alone would reach only .956% modeled
discovery in 18 tries. Keeping the axes distinct and recording
all 24 bits brings the idealized result to 58.433%. At that
point knowing which class to choose would already reveal
almost the entire answer.

Rows here are distinct products $z=xy$ in
$P_z=(4z^4)^{2^{21}}+1$. A bright cell passed the 36-bit
screen. For each direction and radius count a pair only if
the two bright neighbors and center represent three different
products. The [census](prime_thirteen_four_bins.py) has
4,048,925 interior and 44,428 edge products. The latter
receive unique labels in every row below. The first oriented
word at radius R uses the first R distances in all four
directions. Square symmetries can independently swap the
horizontal and vertical words and the two diagonal words.
They preserve the distinction between an axis and a diagonal.
The [second implementation](prime_thirteen_four_bins_check.py)
recovers the same histograms by sorting the two pairs of
words, with a row-by-row choice of addresses.

Use the two endpoint step-length scales in the original
protocol as synthetic denominators for p. They bound
the shortened powers used by the [price model](gfn_family_four_even_census.md),
and differ slightly from the integers' actual bit lengths.
Nominal p is $2.144625990\,10^{-7}$, stressed p is
$2.116818327\,10^{-7}$. Expected counts are .87787 and
.86649. Under independent labels the chance of any prime
is .58433317 and .57957474 respectively. The deterministic
set of actual prime labels is unknown.

| Group rule | Classes | Largest | Perfect report, 1 test | 18 tests | First k for .5 | First k, stress |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Total matches | 44,450 | 660,148 | .009487 | .009556 | 411,674 | 418,906 |
| Four axis counts | 46,727 | 36,278 | .009936 | .016622 | 9,775 | 10,131 |
| Six radius counts | 59,186 | 7,438 | .012362 | .050233 | 1,515 | 1,604 |
| Oriented R=4 | 109,963 | 948 | .020513 | .199352 | 83 | 86 |
| Square R=4 | 62,924 | 1,788 | .012613 | .065581 | 300 | 310 |
| Oriented R=5 | 947,980 | 105 | .163532 | .575611 | 7 | 7 |
| Square R=5 | 318,354 | 243 | .056663 | .465483 | 23 | 24 |
| Oriented R=6 | 3,274,835 | 15 | .499922 | .584333 | 2 | 2 |
| Square R=6 | 2,154,048 | 41 | .353272 | .584214 | 3 | 3 |

One test with a perfect binary report on the oriented words
misses .5 by .00007768 under the nominal prior. Even exact
counts cannot make up the difference under uniform ties.

For class size m, let $c_m$ be the number of classes,
$q=1-p$, $S_m=\sum_{b<m}bc_b$ and $u_m=\min(1,k/m)$.
If occupancy is known, exhaust the smallest nonempty class
first as proved below. Its success probability averaged over
reports is

$$
 \sum_m q^{S_m}(1-q^{mc_m})
       \frac{1-q^{\min(k,m)}}{1-q^m}.
$$

For a fixed range of k between class sizes this is affine in
$q^k$. The replay inverts it and checks the adjacent integer
quotas. For the exact-count comparison, let $H_i$ be the
prime count of class i. Conditional on all counts, assume
independent uniform placements within classes. With only
pass/fail feedback the [all-miss argument](prime_thirteen_first.md#what-could-perfect-knowledge-of-the-classes-buy)
bounds the optimum by the best single-class k-list. Its
success is at most $\min(1,H_i u_{m_i})$. Perfect occupancy
gives at least the expected largest $u_{m_i}$ over occupied
classes. The increment for exact counts is therefore at most

$$
 \sum_{i:m_i>k}u_{m_i}E\binom{H_i}2
 =\frac{kp^2}{2}\sum_{m>k}(m-1)c_m.
$$

At k=1 this is under $9.42\,10^{-8}$ for any partition.
At k=18 none of the 15 decisions change. With only marginal
upper bounds p and independent uniform tie orders, charge
the first k positions in every class at once. This gives
$p\sum_m c_m\min(k,m)$ without any independence between prime
labels. It is sharp when $Mp\le1$, by placing one prime at
each possible position with probability p and leaving the
remaining probability to the empty outcome. At 18 tests
this ceiling is .25372 for oriented radius four.

## A limit on every disjoint grouping

Assume all reports arrive before testing, one per class.
A class with any prime always reports positive. An empty
one independently reports positive with probability f. The
locations are independent Bernoulli(p) before the reports.
After s misses in a positive size-m class the next test
succeeds with probability

$$
 \frac{p}{1-(1-f)q^{m-s}}.
$$

Exhaust flagged classes in increasing size order up to the
budget. To see optimality, the conditional probability of
s misses is $G(m-s)/G(m)$ with $G(n)=q^{-n}-(1-f)$.
For $0<f\le1$, $\log G(n)$ is concave. For a fixed number of
tests the vector of remaining sizes that fills the largest
capacities first majorizes every other choice. Thus it
minimizes the product of miss probabilities. For $f=0$
the result follows by continuity. Binary feedback allows
one to follow the all-miss list to the first success.

**Splitting classes can only help under this error model.**
Lay out the items in that order. On the hypothetical empty
input mark every member of a class with its common false
coin. The first real prime at ordered position j is reached
when the cost of preceding marked classes plus its position
inside its class is at most k. Its own false coin is independent
of this event. For $f>0$, averaging gives

$$
 \Pr(\text{hit})=\frac{p}{f}\,
 E\sum_{\text{first k marked positions }j} q^{j-1}.
$$

Within each prefix, the number marked in one original block
of length b has support at 0 and b, mean bf. Independent
marks on its subblocks give the same mean and values in
$[0,b]$. Conditioning on all other marks, concavity of
$\min(k,x)$ makes the expected number of usable marks
in each prefix at least as large after refinement. Summing
by parts against decreasing $q^{j-1}$ proves the claim even
in the old order. Reordering can only improve it. Singletons
are therefore optimal at equal f and free reporting. The
argument permits any fixed disjoint partition and leaves
overlapping reports open.

The [calculation](prime_thirteen_four_alerts.py) integrates
over every possible sequence of false alarms. If V gives
the remaining success probability at j slots after a class
of size m, the new value is

$$
 1-q^{\min(j,m)}+q^m[(1-f)V(j)+fV((j-m)_+)].
$$

For c identical sizes, power the transition polynomial
$T=q^m(1-f+fx^m)$ and apply $1+T+\cdots+T^{c-1}$ to the
first term. A power of x subtracts one slot. Drop terms at
degree k since $V(0)=0$. Direct exact enumeration of
the labels, report patterns and every feasible all-miss
list agrees in 224 small comparisons.

| Grouping at k=18 | Nominal hit at f=1 ppm | Last passing f, ppm | Stress limit, ppm |
| --- | ---: | ---: | ---: |
| Singletons | .584333 | 5.345721 | 5.259521 |
| Blocks of 18 plus remainder | .531261 | 1.660343 | 1.566667 |
| Oriented R=5 | .561090 | 3.355172 | 3.211919 |
| Square R=5 | .439165 | Fails at zero | Fails at zero |
| Oriented R=6 | .584320 | 5.221772 | 5.127085 |
| Square R=6 | .583021 | 4.804402 | 4.692266 |

The next trillionth of absolute f fails at each boundary.
Increasing f can be simulated by randomly flipping some
negative reports, so the optimum cannot improve. With f=.05,
even infinitely many independent singletons give at most
$1-[qf/(p+qf)]^{18}=.000077204$ at the nominal rate. A
direct cap on false alarms ignores the cost of obtaining
prime information. The calculation grants that information
to the selector.

## Overlapping reports can tolerate much more noise

A [group testing decoder](prime_thirteen_four_pools.py)
uses 859 nonempty pools. If each pool could answer "does it
contain any target prime?" with independent 95% sensitivity
and 5% false positives, **one final pick** would suffice
for a modeled gross chance above 55% at either rate. This
is a requirement on the missing measurement. We have a
procedure to interpret such reports. The measured proxies
below fail to provide them.

Use 3,230,407 original interior words and assign 862,946
free words to the remaining products. Within each tied word
keep the smallest product on its old code, then assign
unused codes to unplaced products in ascending order. A code
gives four values in 0 through 63. Over the field of 67
elements take the polynomial of degree at most three with
those values at 0 through 3. Read its value at every point
from 0 through 12. This is a standard polynomial construction
for nonadaptive group testing, with one pool per point and
value. Any four readings recover the code. The first four
rows give 256 pools and the later rows 603. The first four
rows leave 12 unused symbols. Loads range from 24,325 to
262,144 candidates.

The density in the original picture plays no role in the
error guarantee. Any injective assignment to 24 bits works.
Using 13 rows is a design choice. The 13 primes that
motivated the experiment need no special arithmetic property
for this construction to work.

### A lower bound for decoding

Let h be the number of actual prime candidates. Fix their
identities arbitrarily. Give zero success credit for h=0 or
$h>3$. A false word shares at most three positions with any
true word, so at most $3h$ of its 13 pools contain primes.
For a false word with j such positions, give it all j votes.
Its probability of reaching score t is now

$$
 B_j(t)=\Pr\{\mathrm{Bin}(13-j,f)\ge t-j\}.
$$

For $1\le d\le\min(j,4)$ a choice of d positions permits
at most $h^d$ tuples of active symbols. Complete each tuple
to four readings using $4-d$ of the first four positions
outside the chosen d. Each completion position has at most
64 values. Subtract the h true words for each choice of
positions and double count. For $j\le3h$, the number of
false words with **at least** j active positions is at most

$$
 N_j=\min\left(M-h,\min_d
 \left\lfloor\frac{\binom{13}d(h^d64^{4-d}-h)}
 {\binom jd}\right\rfloor\right),
 \qquad N_0=M-h .
$$

Since $B_j$ increases with j, the expected number of
false words reaching t is bounded by

$$
 U_t=N_0B_0(t)+\sum_{j=1}^{3h}N_j[B_j(t)-B_{j-1}(t)] .
$$

Write $W_t=\max(0,1-U_t/k)$. Markov's inequality gives at
least this probability of fewer than k such false words.
No independence across different words is needed. Forcing
active symbols to one in this calculation makes its event
depend only on errors at the empty pools.

For the true words let $T_t$ be the upper binomial tail
at t with 13 trials and sensitivity r. The joint chance
that two true scores reach t is at most

$$
 J_t=E\!\left[\Pr\{\mathrm{Bin}(10,r)\ge t-Y\mid Y\}^2\right],
 \qquad Y\sim\mathrm{Bin}(3,r)
$$

where the ten fresh trials are independent of Y. Any true
pair shares at most three reports. Replacing two independent
trials with a shared one changes the joint chance only
when both other totals equal $t-1$, then increases it by
$r(1-r)$. Thus three shared trials give an upper bound.
A single word, two-term inclusion-exclusion and the second
moment of the number passing give a lower bound for the
chance that the highest true score reaches t,

$$
 L_t=\max\left(T_t,\ hT_t-\binom h2J_t,\
              \frac{hT_t^2}{T_t+(h-1)J_t}\right).
$$

Try up to k words of score at least s, highest first.
If the best true score is t and fewer than k false words
score t or more, a true word is selected even with adverse
ties. The true scores depend only on the occupied reports.
Independence between the two sets of errors, followed by
summation by parts, gives the following conditional floor,

$$
 a_h=W_s L_s+\sum_{t=s+1}^{13}(W_t-W_{t-1})L_t .
$$

| h | Chance of a true score ≥11, lower | Expected false scores ≥11, upper | One pick, lower |
| ---: | ---: | ---: | ---: |
| 1 | .975492 | .00007683 | .975483 |
| 2 | .997609 | .005107 | .997420 |
| 3 | .990463 | 6.693009 | .881685 |

Decoding in decreasing score order matters most for three
winners. An [independent check](prime_thirteen_four_pools_check.py)
reconstructed all 53,213,589 symbols by Lagrange interpolation.
Using only the weaker fourth-coordinate count
$\binom{13}4 h^4/\binom j4$ for $j\ge4$, filling the largest
overlaps first and convolving integer masses agreed with the
corresponding original bound at all 156 check points. Even
discarding every outcome with three or more winners, requiring
one designated winner to pass and every false word to fall
below 11 gives .507990 nominal and .505145 under stress with
this weaker bound.

### Sensitivity and full-size replay

The first two probability columns use r=.95, f=.05 and
s=11. The last two allow s=1 and give the largest integer
ppm of false alarms certified by this bound for the fixed
debit target, at r=.95. Lowering the threshold can only
append fallback choices after higher scores. The reader
checks every threshold and the next ppm above each crossing.
These figures give sufficient operating points for this
decoder. Outside these bounds actual performance is open.

| Maximum final tests | Nominal | Stress | Nominal f, ppm | Stress f, ppm |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .557035 | .552975 | 137,121 | 135,646 |
| 8 | .559736 | .555603 | 173,768 | 171,978 |
| 12 | .560546 | .556391 | 181,702 | 179,840 |
| 14 | .560778 | .556616 | 184,797 | 182,906 |
| 18 | .561087 | .556917 | 190,063 | 188,359 |

On the actual 4,093,353 codes all seven noiseless and seven
seeded noisy simulations returned exactly the marked items,
including no admissions for the empty example. A common
flip admitted 3,994,451 false words. Removing three whole
rows dropped every planted winner. The simulation checks
implementation. The probability calculation above accounts
for draws that miss.

Shared errors can defeat the guarantee. With probability
$13(.05)/3$ erase three uniformly chosen rows of occupied
symbols, otherwise report all occupied symbols correctly.
Let empty symbols independently give 5% false alarms.
Each occupied symbol still has 95% sensitivity. On erasure,
every winner scores at most ten. Thus the s=11 nominal
chance is at most .457728, and under stress at most .454001.

## How much independence between primes is needed?

The [moment calculation](prime_thirteen_four_pool_moments.py)
keeps the independent *report* law. Let H be the number
of primes, $S_j=E\binom Hj$, $B_j=\binom Mj p^j$.
Interpolate the one-pick floors $0,a_1,a_2,a_3,0$ at
0 through 4 by a polynomial Q of degree at most four.
Its forward differences at 4 from orders 0 through 4
are approximately 0, −3.72007, −6.35498, −4.96075 and
−1.44416. Newton expansion about 4 proves $Q(h)\le0$
for every integer $h\ge4$. Thus the expected gross
chance is at least $\sum_{j=1}^4 c_j S_j$ where
$c_j=\Delta^j Q(0)$.

For $|S_j/B_j-1|\le\delta$ use the adverse endpoint
$S_j=B_j(1+(-1)^j\delta)$ for $1\le j\le4$, since
the coefficients alternate starting positive. The resulting
linear bound is sharp for the stated conditional **floors**.
With $S_0=1$ the inverse distribution on 0 through 4 is

$$
 \Pr(H=n)=\sum_{j=n}^4(-1)^{j-n}\binom jn S_j .
$$

Exact rational checks confirm nonnegative masses, all
moments and objective equality at zero, 1%, the crossing
and one ppm past it. Interpolation gives feasibility between
these points. Equality is for the moment relaxation.
The actual success on a specified true set can be higher.

| Model | Exact first four moments | Up to 1% variation | Largest variation meeting fixed debit |
| --- | ---: | ---: | ---: |
| Nominal | .545177 | .531662 | 3.11310% |
| Stress | .541826 | .528570 | 2.92114% |

Even exact three-way independence does not suffice. Give
64 winners probability $B_3/\binom{64}3$, then solve for
the probabilities at 2, 1 and 0 using the remaining moments.
Draw a uniform subset of the resulting size. Inclusion of
any j specific candidates for j up to three has probability
$p^j$, hence the labels are three-wise independent. The
probability of any prime is only .497828 nominal or .496170
under stress. This is a mathematical counterexample to a
weaker assumption. The true prime count distribution on
this family has yet to be established.

## Where the proposed shortcut fails on current data

The [input test](prime_thirteen_four_pool_inputs.py) recovered
the archived prime lists for both smaller powers. All 859
nonempty pools contained primes at both powers. Using
those binary reports for the large grid gives every product
13 votes, hence **zero eliminations**.

| Power | Tested | Known primes | First 256 pools, primes per pool | Remaining 603 pools |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 387,571 | 34,848 | 186–2,283 | 460–583 |
| 4 | 193,823 | 8,713 | 41–614 | 88–168 |

Another way to answer the pool questions would be to
query individual prime flags. Its cost can be bounded even
when all reports share every intermediate result. Assume
the algorithm only learns about the hidden labels by
reading individual ones, and must reproduce the independent
95% / 5% response law for every hidden vector. Couple the
empty input with the input containing just one marked
product i, using the same internal coins. Until the procedure
reads i the two runs are identical. The chance of reading i
on the empty input is therefore at least the total variation
distance between the two report laws.

Exactly 13 marginal laws change. Their likelihoods cross
at seven positives, so the distance is

$$
 \Pr(\mathrm{Bin}(13,.95)\ge7)-\Pr(\mathrm{Bin}(13,.05)\ge7)
 =\frac{10239978996839799}{10240000000000000}.
$$

Direct enumeration of all 8,192 vectors gives the same
value. Summing over i requires **4,093,344.60 expected
distinct reads** on the empty input, leaving fewer than
8.40 unread on average. Charging each read just 332,192,594
steps at 5.269 ms gives 227,035 T4-years on that input.
This bound concerns the specified report simulator with
individual queries. A cheap mathematical measurement of a
whole pool would change the premise.

A second control starts with independent noisy item labels
with perfect true recall and takes their OR within each
pool. To keep the largest empty pool below or at 5% false
positives requires item error at most
$1-.95^{1/262144}\approx1.95668\,10^{-7}$. With direct access
to all those alarms at that boundary, optimal one-pick success
is approximately .425339 nominally and .421580 under stress.
A single false label votes for itself through all 13 rows.
The independent-pool calculation cannot be applied to these
shared errors.

## Predicting with excess prime counts

The [count experiment](prime_thirteen_four_pool_counts.py)
trained on 514,950 screened products with 46,041 proved
primes at power 2. At a 90% quota the 13-pool ranking found
**26 fewer primes** than the seeded uniform list at power 2
and **four fewer** at power 4. The shuffled fit also did
better on both panels. Matched expectations give a loss of .114% and
a saving of .308% in tests per prime before any setup cost.
Both primary comparisons failed.

The two main panels contained 387,571 and 193,823 products
in 964 and 927 strata across 49 height blocks. The separate
power-2 check used 74,415 products, 881 strata and 48 blocks.
The two control columns are hits at the same quotas. The
shuffle uses all 13 pools on the main panels and the four
directions on the separate check.

| Power / quota | Slots | Available primes | Matched hits | Random SD | Shuffled | Uniform |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 / 90% | 348,354 | 34,848 | 31,321.73 | 53.77 | 31,295 | 31,312 |
| 2 / 10% | 38,335 | 34,848 | 3,446.95 | 53.36 | 3,408 | 3,493 |
| 4 / 90% | 173,995 | 8,713 | 7,824.82 | 27.78 | 7,866 | 7,853 |
| 4 / 10% | 18,969 | 8,713 | 853.97 | 26.83 | 862 | 885 |
| 2 extra / 10% | 7,085 | 6,727 | 640.35 | 22.87 | 641 | 652 |

Lift is hits divided by the exact matched expectation.
Savings in tests per prime equal one minus the inverse lift.
The intervals resample height blocks. The upper tails
assume exchangeable labels within each stratum and
independence across strata. Shared grid inputs can induce
dependence across blocks.

| Power / quota | Rule | Hits | Missed | Recall | Lift | 95% lift interval | Upper p | Saving |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 / 90% | 13 pools | 31,286 | 3,562 | 89.78% | 0.99886 | 0.99564–1.00197 | 0.75035 | -0.114% |
| 2 / 90% | 4 directions | 31,373 | 3,475 | 90.03% | 1.00164 | 0.99870–1.00453 | 0.17550 | 0.163% |
| 2 / 10% | 13 pools | 3,531 | 31,317 | 10.13% | 1.02438 | 0.99842–1.04999 | 0.06130 | 2.380% |
| 2 / 10% | 4 directions | 3,542 | 31,306 | 10.16% | 1.02757 | 1.00078–1.05421 | 0.04060 | 2.683% |
| 4 / 90% | 13 pools | 7,849 | 864 | 90.08% | 1.00309 | 0.99479–1.01123 | 0.19285 | 0.308% |
| 4 / 90% | 4 directions | 7,824 | 889 | 89.80% | 0.99989 | 0.99461–1.00513 | 0.51860 | -0.011% |
| 4 / 10% | 13 pools | 881 | 7,832 | 10.11% | 1.03165 | 0.97772–1.08589 | 0.15800 | 3.068% |
| 4 / 10% | 4 directions | 893 | 7,820 | 10.25% | 1.04570 | 0.97346–1.12088 | 0.07395 | 4.370% |
| 2 extra / 10% | 4 directions | 652 | 6,075 | 9.69% | 1.01819 | 0.94841–1.08894 | 0.30895 | 1.786% |

The best exploratory choice at both powers used the original
four directions with a 10% quota. These 6-bit direction
patterns came directly from the reflected neighbors,
including for the 818,518 interior products given new codes.
In the separate check the excess was only 11.65 primes,
about half a random standard deviation. The uniform control
also found 652 primes in 7,085 slots. The check lacks the
precision to resolve a small enrichment.

### Combined evidence and size of the top tenth

Across all three lists the rule found 5,087 primes in
64,389 tests. The seeded uniform lists found 5,030. Under
independent randomization within strata of size m, with
h primes and k slots, the variance sums contributions
$kh(m-h)(m-k)/(m^2(m-1))$ for $m>1$. Singleton strata
contribute zero.

| Panels | Hits | Expected | SD | Simulated mean | Simulated SD | Lift | Upper p | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First two | 4,435 | 4,300.93 | 59.67 | 4,300.96 | 60.07 | 1.03117 | .01295 | .1036 |
| All three | 5,087 | 4,941.28 | 63.93 | 4,941.18 | 64.10 | 1.02949 | .01180 | .0944 |

The combined tail exceeds .05 after the local adjustment.
Replaying the same data can check the arithmetic. A claim
of predictive value would need different data.

The top tenth supplies at most 409,335 distinct products
of the 40-bit inventory. Even granting the higher exploratory
lift 1.045699 to every one of those products, the nominal
independent model gives $1-(1-1.045699p)^{409335}$, or
**8.77%** gross odds compared with **8.40%** without the
lift. Reaching half with that many slots alone takes a lift
of $(1-2^{-1/409335})/p$, about **7.90 times**. This
comparison precedes any additional screen, proof or
verification cost. It grants transfer across a very large
change in power. The small panels provide no measurement of
the target-size yield.

## Cost if a genuine measurement becomes available

The full [campaign price](gfn_family_join_warm.md) at zero
jobs and before any late screening already reserves 197.709
T4-years including the early screen and 100-year audit.
As a separate sensitivity, start with the existing 40-bit
list and stop on a dispute. Reprice the most expensive of
the 337 classes with the static premium, charged boundaries,
three terminal copies and warmed setup overrun. Charge
1,825,846.1574 seconds per primary, 10,862.3203 per retry
including the full terminal allowance, and 7,200 seconds
plus a day for preparation and ordering. For a single
winner allow four independent generic replays of
2,916,162.3858 seconds each and a wide check at
3,046,000.6443 seconds. The
[deterministic order and side conditions](gfn_order_remainders.md#a-deterministic-order-bound)
and independent verification remain necessary. A predicted
hit cannot serve as a certificate.

Use the [short-list retry model](gfn_class_screen.md#charging-an-independent-verification)
with zero dispute slots. For 1 through 18 jobs, the two
conditional risk tests for retry exhaustion and overload
are each below .0005. At one job they are .00032865 and
.00001317. This relies on the earlier incident assumptions.
No rate, reserve or publication deadline is established
for a real winning proof here.

| Primary cap | Grants | T4-years before reports | Seconds remaining per nonempty report in one T4-year |
| ---: | ---: | ---: | ---: |
| 1 | 10 | .530418 | 17,251.32 |
| 8 | 34 | .943682 | 2,068.99 |
| 9 | 37 | 1.002572 | Over budget |
| 12 | 45 | 1.178899 | Over budget |
| 18 | 61 | 1.531551 | Over budget |

The first row leaves 14,818,880 seconds for all report
generation and any other overruns. That is an average of
4.79 T4-hours per question with an average of 61,948
candidate memberships. The unknown cost of the answers
prevents a speedup claim. The existing estimate remains
**93,490.705158 conditional T4-years** at modeled delivery
.500089126765061. Retire the smaller-power presence proxy
and individual exact reads as routes to these signals. The
next test for any proposed pooled observable is to change
one hidden winner while keeping the other words fixed,
then measure how strongly the observable responds and
whether one error contaminates the remaining reports.

## Reproduction and resources

Use the [pinned environment](gfn_direct_sass.md#reproduction),
one numerical thread and the [three released files](gfn_family_four_even_census.md#replay).
The replay reads no reserved later outcomes. All runs were
offline on one low-priority M4 thread.

~~~sh
nice -n 19 python -B prime_thirteen_four_bins.py live.bin --check
nice -n 19 python -B prime_thirteen_four_alerts.py live.bin
nice -n 19 python -B prime_thirteen_four_pools.py live.bin
nice -n 19 python -B prime_thirteen_four_pool_moments.py
nice -n 19 python -B prime_thirteen_four_pool_inputs.py live.bin ranks.bin check-ranks.bin
nice -n 19 python -B prime_thirteen_four_pool_counts.py live.bin
nice -n 19 python -B prime_thirteen_four_pool_counts.py live.bin --labels
~~~

| Run | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Both class counts and exact quota crossings | 8.15 | 8.42 | 682,147,840 |
| Disjoint alerts | 4.77 | 4.88 | 646,217,728 |
| Overlap, two encodings and decoding | 6.68 | 6.82 | 535,396,352 |
| Moment and independent hit bounds | .96 | .97 | 87,425,024 |
| Public labels, costs and individual-query limit | 22.91 | 23.19 | 562,610,176 |
| Freeze including separate products | 14.95 | 15.27 | 569,442,304 |
| Count ranking, all three panels and combined check | 37.11 | 37.94 | 569,311,232 |

The last run used 6.36 CPU seconds for setup and screens,
6.83 for training labels, .166 for fitting and checking,
.228 for ranking the two main panels, 18.66 for recovering
the other labels and 3.06 for comparisons. The original
two-panel freeze took 14.25 CPU seconds. The two scoring
runs preceding the combined check took 35.85 and 36.68.
All original choices and comparison rows matched.

The overlap run used 3.387 CPU seconds to build the table
including the census, .225 seconds to check it, .00052 to
construct the synthetic steering inputs and .9134 for 16
decodes. Simulating reports from planted answers is free of
actual primality work. The first price replay omitted the
two required rank streams and stopped at a census assertion.
The corrected reader checks both original digests. The
table excludes development runs and additional replays.

* Classes SHA-256 `fe797204aad3be97d8511040e30db04b0383f4e431bed3fce3bc57b49b07dadc`
* Product-to-code map SHA-256 `5c3d5b8016b2b3a79cc573d91396087c952370a2ebf6d41beb5821a46da7cc23`
* Pool table SHA-256 `86c40217b8aa724f5b85ac1a5c0e283c67821dda3d4678df32f893eb80a9a10e`
* Two-panel selections SHA-256 `75999952d1981a8bb36776d6aaee562e9d070399dd4d1b9712b0f41bd29e695e`
* Separate selections SHA-256 `c51c301e7bd5d92b5c348ae83cba574ef28e1bb38380b46ef27133d9e66df7a2`

The public checkout repeated the six scored runs in sequence
with the independently generated 40-bit inventory
`check-live.bin`. All 198 lines of results matched after
removing CPU times, including the histogram, code assignments,
prime digests, rankings and simulated draws. This replay
took 81.13 CPU seconds and 82.44 elapsed seconds. Peak
resident memory was 678,592,512 bytes. Both inventories
describe the same products.
