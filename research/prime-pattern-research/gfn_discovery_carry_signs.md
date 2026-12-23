# Can intermediate quotients end a generalized Fermat test early?

## Protocol before inspecting the new features · December 22, 2026

The [two isolated signs](LEDGER.md#two-prime-preserving-exit-proposals)
admit all four pairs at primes. Test the full sequence at a fixed
cost and position. A bias in the canonical reductions could survive
even when changes of representatives can force any sign. Use
archived populations on which the new features have yet to be
evaluated. Their label totals and earlier experiments are public.

* Use [shifted power four](gfn_tail_grid.py) for training, then
  [odd-core power eight](gfn_core_rank.py) and shifted power sixteen
  as two transfer tests. Keep their published splits, groups,
  certificates, uniform screen below 2,048 and comparison below
  4,096. Confirm disjoint odd parts. Leave all reserved powers,
  five-set splits and target screening outcomes for other tests.
* Put P=Cⁿ+1, W=odd(C)², E=(P−1)/(2W), L=bitlength(E)−1.
  This is a reduced analogue of the [physical proof](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
  Starting from 3 append the next t=ceil(L/4) binary digits after
  the leading one of E. For each of the last eleven updates
  3ᵇx²=QP+y with 0≤y<P, define U=Q/y mod P. Subtract the previous
  U with the same bit b, skipping the first occurrence of each bit.
  In time order retain the last nine differences D, then the seven
  determinants Hᵢ=DᵢDᵢ₊₂−Dᵢ₊₁². Pack negative Jacobi signs as ones,
  first D at bit zero. Use code −2 if a nonzero residue has Jacobi
  zero, otherwise −1 if a zero residue occurs. A nonzero nonunit
  proves compositeness. An actual zero stays unresolved.
* Fit one score on regular training words. For each parity of
  one, two or three bits multiply its ±1 sign by its centered
  correlation with the prime label and sum. Retain these unscaled
  integer scores. Compare a separate fit on labels shuffled within
  groups with PCG64 seed 202612220711. Check a planted three-bit
  parity (bits 0, 7, 15) for at least 99% accuracy. Rank −2 last
  and −1 first. Drop floor(group size/20) lowest scores per group,
  using PCG64 seed 202612220720+n for shared ascending random tie
  priorities in ascending D from the archived rectangles. Freeze
  both selections before recomputing either validation label set.
* Compare with uniform choice and the extra screen, allowing vacant
  positions at the same completion cap in each group. Report missed
  primes, lift, recall and primary work per retained prime. For
  fraction b of jobs omitted and fraction a of primes lost, grant
  the predictor zero overhead and charge one quarter of a test for
  omissions. Require saving 1−(1−.75b)/(1−a) of at least 1% on
  both tests, a one-sided permutation tail below .025, an upper
  95% group bootstrap interval on relative prime loss below one,
  and at least the deeper screen's yield at its completion cap.
  Use 4,095 within-group hypergeometric draws then 4,095 group
  bootstrap draws with PCG64 seed 202612220730+n. These tests
  assume within-group exchangeability or representative groups.
  Charge actual training and feature times separately. Preserve
  all uncertain candidates for any lossless decision. A pass needs
  replication on fresh inputs and hardware with actual recovery,
  supply and proof prices before changing the search budget.
* Give an oracle all the test labels and the choice of any eight
  of the sixteen signs and any table of omission probabilities on
  those eight signs. Grant it free omission of the irregular
  composites at the quarter point and full retention of irregular
  primes. Test whether even one common table could save 1% on both
  panels. Weight the two per-panel inequalities 3:1. Also report
  each panel separately and check every projected code for a prime.
  Cross-check the Walsh projection and cost bound by direct counts.
  This is a finite-panel ceiling on rules that depend only on their
  chosen signs, excluding group-specific thresholds and extra data.
  Test the independent random-lift control mathematically. Keep its
  assumptions separate from the canonical arithmetic observations.

### Feature freeze before the two label replays

Independent denominator clearing and one backward inversion agreed
on all words. SHA-256 over LE signed int32 codes in order, then
over sorted LE uint64 retained D values for the two test panels.

~~~text
f51eaebba336b22deedd66cdf255002679a91c888d29cd56a1e43f7e7bfa4c81
84d4abf4c4fc32b42a748ed2390e7e7e0891d1cf9a3c8af0da14c086b06466d4
a248e88538c21abdbcfb31dc3d23041157ffe42dca415a5babe87891e2662ba1
fb34b8b6af24a4b39ab8cccc7c30fe31345a0f0a28e040f35be63e9af8085990
fc305827329a03245d978ebd106fa8b91925cb6f09d95a91ff23b8166ee6d84f
~~~

There were 35, 173 and 103 nonzero nonunit observations and no
actual zeros. The planted three-sign parity reached 100% accuracy.
For the oracle comparison, also permit any **adaptive** choice
of up to eight signs by a decision tree. Evaluate the same
3:1 weighted inequality by backward optimization from each depth.
If the eight-query upper bound exceeds 1%, report every tested
depth separately. As a separate check, allow the parity of any
subset of the sixteen signs per query. Test whether the sum of
the largest seven nonconstant absolute Walsh coefficients still
leaves every leaf of three such queries unprofitable. These are
upper bounds using the validation labels, outside the fixed
classifier comparison.

## Adaptive transfer protocol before the next two feature sets

The regular-word score ceiling at adaptive depth eight exceeded
the 1% threshold. An independent optimization using the same
two panels found an in-sample rule saving 1.010% and 1.222%
at roughly 4.4% omission. Treat these two panels as training
for this follow-up. The 42,377 original training examples stay
out. Use **all** common survivors in the archived odd-core
power four and shifted power eight splits for a fresh feature
comparison. These panels are disjoint from the other three by
odd part. Their label totals are already public.

* Optimize the 3:1 weighted sum of 55b−99a at depth eight on
  regular words. The 20b penalty relative to 75b−99a discourages
  omissions that exceed available search supply. Break query ties
  by smallest bit index and keep zero-gain leaves. Drop −2,
  keep −1. Require the sorted regular omitted words to match
  SHA-256 bacb650e6bba0b2660cedfb4d7c7377dac87c5bfa59350e3e436945c9dd2ec4a
  in LE uint16. Also test the unpenalized tree as a diagnostic.
  Freeze both rules before any new feature computation.
* Apply the two tables directly with no further training or
  threshold changes. Match each omission count within each group
  by uniform selection. Compare also to all survivors of the extra
  4,096 screen, charging their full job count. For the primary tree
  require at most 5% of jobs omitted, at least 1% ideal saving,
  relative loss bootstrap upper endpoint below one and shuffle
  p below .025 on each panel. Use 4,095 draws each as before,
  seeds 202612220750+n for the shuffle then bootstrap, 202612220760+n
  for uniform selection ties. Report any failed gate. Compare
  to the direct screen and require independent replication and
  measured full savings before promotion. A uniform reference
  may complete more primes at the same count by chance. Report
  both expected and observed uniform losses.

## Result on canonical representatives

Retire both predictors. On the first two tests the quarter-power
classifier increased idealized work per prime by 1.20% and 1.65%.
Fitting an adaptive tree directly to those labels reversed the
sign in sample. On the next two panels it raised work per prime
by 1.03% and .61%. The [replay](gfn_discovery_carry_signs.py)
uses the actual canonical reductions. All five archived panels
together supply 716,664 screened inputs and 57,776 proved primes.
The power-four training panel contributes 42,377 and 5,235 of these.

### First prediction

For regular-word counts Nₓ, prime counts Kₓ and sum totals N,K,
let χₘ(x)=(−1)^popcount(m AND x). The score is the sum of
χₘ(x) times Σᵧ χₘ(y)(NKᵧ−KNᵧ) over the 696 nonconstant masks
of weight at most three. The [two proof paths](gfn_core_rank.md#reduced-powers-with-exact-labels)
use a failed Euler condition for negatives and a full predecessor
certificate with independent integer replay for positives.
Every input received a decision. The 173 and 103 nonunits in
the test panels were composites. The counts below include them.

| Statistic | Odd-core power 8 | Shifted power 16 |
| --- | ---: | ---: |
| Screened | 202,126 | 140,316 |
| Proved primes | 12,649 | 4,399 |
| Completions after ranking | 192,255 | 133,422 |
| Missed primes | 608 | 231 |
| Recall | 95.1933% | 94.7488% |
| Lift per completion | 1.000808× | .996445× |
| Expected uniform misses | 617.798 | 216.234 |
| Observed uniform misses | 624 | 225 |
| Shuffled fit misses | 593 | 204 |
| One-sided permutation p | .36304 | .86328 |
| 95% group interval for loss / uniform | .9100–1.0576 | .9417–1.1954 |
| Direct extra screen with group caps, jobs | 185,809 | 129,037 |
| Direct extra screen with group caps, missed primes | 0 | 0 |

The extra screen left 185,815 and 129,048 before applying the
caps. Every prime happened to survive the final subsampling too.
The 4,096 screen has a different relative depth from the proposed
82.232-bit target screen. These percentages apply to these finite
panels. They supply no estimate of the value of one more bit at
the target.

### Best possible rules within the measured feature set

Let b and a be omitted fractions of all jobs and of all primes.
For equal primary prices, a quarter of a test on every omission
and zero other overhead, a one-percent saving requires
**75b−99a ≥ 1**. Indeed the ideal percentage saving is
(75b−100a)/(1−a). Its value is at least 1 exactly when this
inequality holds for a<1. The quota and execution allowances
can further constrain a target search. In particular at 95%
retention even breaking even requires over 96.25% recall.
The [current 17-block supply policy](gfn_discovery_headroom42.py)
would need about 93.59% recall at 50% retention even if powers
were cheap. That calculation uses the original delivery assumptions
with recall multiplying each independent rate and 1.7 million
starts. It presumes a suitable supply, incidence and error model.

The test inequality is linear in each cell's omission probability.
On regular cells give an oracle an objective equal to the
corresponding 75b−99a contribution, weighted 3:1 across the two
test panels, divided by four. If a common rule clears 1 on each,
it clears 1 on that average. A table on a fixed set of bits should
omit exactly the positive cells. The Walsh transform on a projection
is the full transform restricted to masks supported on the chosen
bits. Invert it to recover all projected counts. Each eight-bit
projection has all 256 codes represented at primes. The smallest
cell across all 3,294,720 entries contains 18 primes in one panel
and one prime in the other. Thus any lossless rule depending on
those eight regular signs alone must keep all codes here.

For adaptive queries, label each depth-d cell with the positive
part of its objective. At every parent take the maximum, over
the remaining bits, of the sum of the two child values. A stop
before d queries is always possible by ignoring later answers.
The resulting root covers all common trees to depth d, including
randomized choices by averaging. Grant every irregular composite
a free identification at the quarter point. For the upper bounds
round contributions upward to a millionth of a percentage point
before optimizing. The direct integer optimization for the two
fitted trees uses an exact denominator.

| Queries | Joint fixed upper | Joint adaptive upper |
| ---: | ---: | ---: |
| 1–5 | .061909 | .061909 |
| 6 | .123187 | .139499 |
| 7 | .159898 | .817797 |
| 8 | .349355 | 2.713161 |

All entries include the irregular allowance. The fixed eight-bit
maxima with separate tables per panel are bounded by .517024 and
2.831659 respectively. The table concerns a common rule with
no group, exponent, or other metadata input. The original model
uses more than eight signs plus group thresholds.

For adaptive parity questions the answers on one path specify
an affine subspace of the sign cube. An empty subspace earns zero.
For rank r the indicator is the signed sum of the 2ʳ Walsh
characters in the row space divided by 2ʳ. On the weighted
regular-word objective the constant term is −24.06190805.
Adding the largest 2ʳ−1 absolute nonconstant coefficients and
dividing by 2ʳ gives upper bounds −10.25253, −3.61038 and
−.35778 for r=1,2,3. Every such regular leaf should keep its
jobs. The same argument at rank four gives +1.20124, leaving
that case open.

### Fitting the successful-looking trees and testing transfer

With 55 or 75 as the job coefficient, maximize the same 3:1
weighted expression on the regular cells of the original two test
panels. The exact common multiplier on the weighted average is
4 × 789059106131804508. The two exact regular numerators at
the root are 445506863691460692 and 8367885110027976957.
The resulting tables omit 2,816 and 15,104 of 65,536 words.
A direct projection and a separate integer recursion reproduced
both sorted sets exactly. The 75 table's SHA-256 is
47908246a319d0a852b39860913586bc77cbaa18f14582199944bde8dee36414.
The savings below give each omitted test a three-quarter refund.

| Coefficient | Population | Omitted jobs | Lost primes | Ideal saving |
| ---: | --- | ---: | ---: | ---: |
| 55 | Fitted odd-core 8 | 8,881 | 292 | +1.0102% |
| 55 | Fitted shifted 16 | 6,067 | 90 | +1.2219% |
| 55 | Separate odd-core 4 | 10,664 | 1,278 | −1.0280% |
| 55 | Separate shifted 8 | 3,824 | 212 | −.6081% |
| 75 | Fitted odd-core 8 | 46,493 | 1,858 | +3.0038% |
| 75 | Fitted shifted 16 | 32,338 | 647 | +3.0214% |
| 75 | Separate odd-core 4 | 56,279 | 6,878 | −7.3171% |
| 75 | Separate shifted 8 | 20,450 | 1,245 | −6.6506% |

For the primary 55 tree, even waiving **all** work on the dropped
jobs would save only .1133% and .5239% at the observed recall.
Its transfer results were as follows.

| Statistic | Odd-core 4 | Shifted 8 |
| --- | ---: | ---: |
| Screened | 244,004 | 87,841 |
| Proved primes | 29,986 | 5,507 |
| Recall | 95.7380% | 96.1504% |
| Expected uniform misses | 1,311.338 | 239.373 |
| Observed uniform misses | 1,275 | 212 |
| One-sided permutation p | .15869 | .03320 |
| 95% group interval for loss / uniform | .9310–1.0195 | .7766–.9966 |
| All jobs after extra screen | 223,339 | 80,615 |
| Extra screen prime losses | 0 | 0 |

The shifted test has some evidence of a lower loss than uniform.
Its p exceeds the prespecified .025 and the lift comes too late
to pay for the first quarter. Both cost tests fail. The extra
screen removes 27,891 composites while preserving all 35,493
primes across these two populations.

## Which part of a sign pattern could carry information?

Fix the entire canonical sequence of residues. Replace xᵢ by
xᵢ(1+P wᵢ) modulo P². Keep the two endpoints fixed at w₀=w₁₁=0.
Expanding each transition changes the quotient divided by its
output to Uᵢ+2wᵢ−wᵢ₊₁ mod P. Changing the lift of the common
multiplier three also adds a fixed multiple of bᵢ, removed by the
same-bit differences. These identities hold because the states
are units. They require no primality assumption.

For independent uniform interior w values the new U vector is
uniform on an affine hyperplane. Indeed its increments determine
each successive w by the triangular recurrence. Its single endpoint
constraint weights the changes by 2¹⁰,2⁹,…,1. The map from eleven
U values to nine D values is onto before this constraint. With
both bits present choose one starting value for each and integrate
the differences. With a constant bit choose the first two values
and integrate the retained differences. A common shift preserves
D and changes the endpoint sum by 2¹¹−1=2,047 times that shift.
This is invertible because 23 and 89 are covered by the common
screen. Thus each D tuple has exactly P preimages among P¹⁰
interior lifts. All nine D values are jointly uniform.

On regular tuples D₀ and D₁ are units. Write
aᵢ=Hᵢ/Dᵢ₊₁², so Dᵢ₊₂=(1+aᵢ)Dᵢ₊₁²/Dᵢ. This gives a bijection
between regular tuples and the two initial units followed by
seven independent choices with a and 1+a units. For each distinct
prime divisor q of P there are q−1 choices of each initial residue
and q−2 per later choice modulo q. Regularity has probability

    ∏ (1−1/q)²(1−2/q)⁷.

For P=Cⁿ+1 each q is 1 mod 2n. On residues excluding 0 and −1,
the three quadratic characters of a, 1+a and their product each
sum to −1. The last identity follows by substituting a/(1+a),
whose nonzero values omit just 1. With χ the Jacobi symbol,
the conditional probabilities of χ(a)=e, χ(1+a)=f are
(1+β(e+f+ef))/4, where β is the product of −1/(q−2) over q
occurring to odd multiplicity. P lies strictly between adjacent
squares, so the product includes at least one term. The two
initial Jacobi signs are fair and the mapping onto the remaining
fourteen signs is invertible. In particular all words are
attainable by changes of representatives at these screen depths.

For fewer than 333,192,839 bits and all q>2⁸² there are at most
4,063,327 distinct q. A union bound on irregularity gives less
than 1.344443 × 10⁻¹⁷. The seven pairs contribute at most
21|β|/4 < 1.086 × 10⁻²⁴ in total variation. Together the distance
from a uniform regular word is below ε = 1.345 × 10⁻¹⁷.
For any fixed decision table applied only to such a randomized
word, b and a differ by at most 2ε. Thus the ideal fractional
saving (.75b−a)/(1−a) is at most 1.5ε. This bound concerns the
randomized representation. The canonical representatives tested
above are fixed integers. The expansion identifies the information
that a purported law must exploit beyond the modular recurrence.

An independent check prescribed nine differences with both
endpoints fixed for each 11-bit word on 17, 10,001, 65,537 and
2⁶⁴+1, passing 8,192 paths. Enumeration at 17 gave sign-pair
counts 3,4,4,4 per unit starting pair. At 10,001=73·137 they
were 2,397 and three lots of 2,396. At 11,849=17²·41 they
were 2,295 and three lots of 2,550. The repeated prime verifies
the odd multiplicity condition.

## Timing and independent checks

Use the [pinned single-thread environment](gfn_discovery_prefix42.md#reproduction)
and run `python -B gfn_discovery_carry_signs.py --labels`.
The clean replay used 54.90 M4 CPU seconds in 54.92 seconds elapsed
with peak RSS 455,442,432 bytes. The staged development run used
56.74 CPU seconds. All five features and all certificate replays
are included. The model's first two test panels give a direct
timing check even granting free completion after the checkpoint.

| M4 CPU charge | Seconds |
| --- | ---: |
| Training features, proofs, replay and fit | 1.307 |
| Features and prediction on both tests | 13.638 |
| Independent proof replay for selected positives | 8.910 |
| Sum with remaining arithmetic and certificate construction free | 23.856 |
| Full comparison powers, certificates and replays on both panels | 22.248 |

These are one-thread component times after common preparation.
The lower estimate for the predictor drops all remaining power
and certificate costs, even on retained composites and primes.
Full tests and replay consumed 7.287 and 14.961 seconds on the
two panels separately. With the group-capped deeper screen they
consumed 7.070 and 14.347 seconds plus screening. The first
staged extra screens took .0200 and .0083 seconds. For the
follow-up tables the final feature and lookup times alone were
3.336 and 2.352 seconds. The deeper controls used 223,339 and
80,615 jobs, 4.386 and 2.864 seconds for the power and replay
components. The tree fit itself took .756 seconds after supplying
the labeled training histograms.

Independent implementations cleared denominators with a common
product of outputs, correcting the D signs by its Jacobi symbol,
and computed the 696 correlations directly. They matched all
five word hashes, both primary ranked selections and the two
trees' transfer omissions including positive IDs. These replays
took 17.08 and 9.67 M4 CPU seconds. The main histogram hash
over LE int64 counts is checked in the script. A separate
direct marginalization, parity matrix and integer tree replay
agreed with the upper roundings and both exact masks. The direct
projection comparison and exact recursion used .57 and .70
CPU seconds plus development checks. The script compares 3,640
small projected cells and 30 adaptive optima with enumeration.
The independent random-lift controls used under .3 CPU second.
All work used offline arithmetic with zero GPU or Colab usage.

Keep the [conditional budget](gfn_discovery_prefix42.md) at
95,750.485438 T4-years. These experiments give zero target-time
credit. The next useful comparison is a cheap quantity computed
before the long power, or an exact reduction in the power's
per-step work. Further fitting to these five panels would reuse
the tested labels.
