# Does prime spacing around the base predict a prime output?

**The densest lines led to 65 actual prize-sized candidates.**
Small divisors ruled out 21. The other 44 passed the 42-bit
screen, against 40.37 expected under matched random selection.
A result at least this high occurs 21.30% of the time in that
comparison. The remaining candidates have unknown primality.
[Candidate list](prime_thirteen_geometry_candidates.csv)
· [Inventory results](#the-prize-sized-inventory)

After learning the spacing patterns separately at two smaller
powers, the rankings found 1,829 primes where 1,827.88 were
expected. Direct screening found 2,185 in the same 35,323 slots.
[Fresh samples](#results-on-fresh-samples)
· [Conditional bound](#can-the-pattern-replace-deep-screening)
· [Reproduction](#reproduction)

## Protocol before training · December 23, 2026

Move the line from the [output](prime_thirteen_survival.md)
to the input x in F = (2x)ᴸ + 1. Use the actual primality of
each x + rD with D = 30,030 and r from −6 to +6 except zero.
The proposed signal is the arrangement of these neighbors after
matching their number. To avoid choosing a pattern after seeing
successes, use the full 12-bit mask with reflection. At a fixed
odd modulus the map x → −x reflects the line while preserving F.
Positive integers in a bounded interval need not share this symmetry.

* Take x prime. For L = 8 start training at 60 million and
  testing at 110 million. For L = 16 use 160 and 210 million
  respectively. For each start s take 96 disjoint stripes,
  using all primes x in [s+(13j+6)D, s+(13j+7)D) for j from
  0 to 95. Every queried site belongs to only one center because
  the 13 intervals tile each stripe. All four panels are disjoint
  and above the [previous small examples](prime_thirteen_survival.md#measured-results).
  Keep the L = 32 follow-up and the campaign data beyond 42 bits
  unopened. No historical reports enter training or evaluation.
* Screen F through 719. Assign mask bits from low to high in
  increasing r order. Use the smaller of the mask and its bit
  reversal in 12 places. For each L learn a table on the first
  panel only. If a canonical mask has a primes among b survivors
  use (a+1)/(b+20). This gives unseen masks the same 5% prior.
  Give every input a proved outcome, using the previous
  predecessor certificates. Recheck independently with a scalar
  screen, prime enumeration and partial predecessor proofs.
* In the test panel take a quarter of the survivors in each
  stripe rounded down. Within each stripe order groups by the
  number of prime neighbors. For n rows following b rows of
  smaller counts take floor((b+n)/4) − floor(b/4) slots.
  Use highest learned scores in each group. Break ties by
  increasing PCG64 priority, one NumPy Generator.random per raw
  prime x in ascending order, seed 202612232000 + L. Freeze both
  panels' choices before determining test primalities.
* Use the same priority order alone in the matched groups, then
  without count matching within the stripe, then after screening
  F through 4,096 without count matching. Leave any unfilled
  slots idle. Charge the geometry policy for generation, the
  screen, neighboring sites, training including labels, ranking,
  selected decisions and proof replay. Also report its price
  after amortizing all training. Charge plain arms only for the
  center sites and their own work.
* Primary outcome for each power is proved primes in the chosen
  slots divided by the sum of the uniform means within matched
  groups. Test with 19,999 independent within-group hypergeometric
  shuffles and 19,999 whole-stripe bootstrap resamples in order
  using PCG64 seed 202612232100 + L. Require at least 1.05×,
  upper tail below .025 and lower 95% limit above one for both
  powers. Scheduling also requires matching the deeper arm's
  prime count and a lower cost per prime than both unrestricted
  controls. Report misses, occupied slots, yield and uncertainty.
  A failure retires this ranking. Positive evidence would still
  require confirmation on a fresh power and inventory.
* Independently bound the information in actual prime neighbors
  of S and dS/2 in the prize inventory. Use the square-root cutoff
  for ordinary primality on the list. Analyze what is available
  **before** the expensive deep screen as well. Test small exact
  periods and price the possible gain at the 42-bit cut. Separate
  conclusions about the physical inventory from those requiring
  uniform residue or late-coordinate assumptions. Use low-priority
  single-thread CPU work and no GPU or cloud.

### Physical comparison chosen after measuring the maxima

Two enumerations give a maximum of six actual prime neighbors
for each base convention. Before looking at divisibility of
their generalized Fermat outputs, take every distinct base with
either maximum. Count the candidates that pass the public 32,
40, 41 and 42-bit screens. Report supply and exact small-divisor
exclusions. Compare descriptively with the whole list at 42 bits.
Both the comparison and any independent-rate projection are
exploratory. Use the published progression only through 42 bits.
For each convention verify all leaders, then check for overlaps.

### Matched comparison after seeing the aggregate

The 65 distinct candidates include 44 unresolved at 42 bits.
The six winning products S contribute 51 candidates in groups
of 3, 4, 8, 11, 11 and 14, which makes a cellwise random sample
an imperfect comparison. Rebuild the full published inventory.
Randomize the six core flags uniformly among products of identical
multiplicity without replacement. Independently randomize the
14 half-base flags among candidates with the same d, also without
replacement within d. Count the two arms separately, allowing a
random cell selected in both arms to contribute twice. Compute the
exact reference distribution of the sum and check both arms at
each public depth. This is a descriptive comparison performed
after seeing the aggregate.

## Results on fresh samples

The [two-pass ranking](prime_thirteen_geometry.py) and
[scalar verifier](prime_thirteen_geometry_check.py) classified
613,563 inputs with 15,038 primes, including 7,339 on the test
panels. Every positive has a predecessor certificate and a
separate check using the xᴸ part alone. The [proof and replay
argument](prime_thirteen_survival.md#proofs-and-checks) applies
here since x is prime and x > 2. A necessary congruence failure
or a proper divisor settles each negative.

| L | Sample | Output bits | Prime inputs x | Passed 719 | Passed 4,096 | Observed classes | Proved outputs |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | Training | 215–221 | 158,118 | 51,681 | 41,902 | 1,783 | 4,086 |
| 8 | Test | 222–226 | 154,074 | 50,296 | 40,796 | 1,740 | 3,962 |
| 16 | Training | 453–457 | 151,674 | 92,755 | 75,185 | 1,835 | 3,613 |
| 16 | Test | 459–463 | 149,697 | 91,284 | 73,908 | 1,825 | 3,377 |

Of 4,096 masks, 64 are fixed by reflection. The table can
distinguish 2,080 classes. A full group is a stripe and a
neighbor count. The matched mean sums over groups the number
of actual prime outputs times the group's sampling fraction.
Matched random and unrestricted random are single draws. All
four policies filled every slot with hits in all 96 stripes.

| L | Slots | Matched mean | Matched random | Unrestricted random | Learned spacing | Deeper screen |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 12,538 | 985.79 | 966 | 952 | 956 | 1,172 |
| 16 | 22,785 | 842.09 | 809 | 809 | 873 | 1,013 |

| L | Ratio to matched mean | Stripe bootstrap 95% interval | Upper tail | Recall | Missed primes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.96978 | 0.92139–1.01804 | .87645 | 24.13% | 3,006 |
| 16 | 1.03671 | 0.97958–1.09597 | .11220 | 25.85% | 2,504 |

The 873 hits at the larger power exceed the single matched draw
by 64 but exceed the matched expectation by only 30.91. Both
powers failed the decision criteria. The sum across powers is
descriptive. The table addresses reflection-pooled spacing at
fixed count on prime inputs. The inventory below uses composite
inputs and a much higher power. Retire the trained ranking.

The verifier used FLINT on the actual neighbors, GMP gcds for
both screens and exact rational scores. It reproduced both
frozen selections. SHA-256 covers x in ascending order as
unsigned little-endian 64-bit integers.

* L = 8, `08cba38176348a77682385118af45c24be4b496cdb3e4e458cc83462646befcd`
* L = 16, `ab5b60205b47af1c3ada5f277ff2fbe923eea373accc98fd8115956194e48dcd`

### CPU cost per proved output

Times in milliseconds on one low-priority M4 thread. The
geometry arm pays for sieving the 12 flanking rows. The
unrestricted controls generate the middle row only. Each
price includes selected decisions and independent integer
replay of their certificates. The second full implementation
and unselected outcomes are research costs.

| L | Uniform | Deeper | Matched | Spacing, fit amortized away | Spacing, fit charged |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | .2552 | .2324 | .4078 | .4150 | 1.2478 |
| 16 | 1.2840 | 1.1157 | 1.4262 | 1.3547 | 6.2257 |

Training cost 796.16 and 4,252.37 ms. Holdout spacing setup,
decisions and proof replay cost 238.22, 99.78 and 58.77 ms
at L = 8 and 184.06, 684.43 and 314.14 ms at L = 16.
Unselected decisions and proof replays cost a further 485.90
and 2,954.65 ms. These prices measure the small cases only.

## The prize-sized inventory

Use C = dS and F = Cᴸ + 1, L = 2²¹. S is the product of five
different field primes in the [existing inventory](gfn_discovery_parity_grid.md#census-and-candidate-supply).
C varies over 5,801,814 distinct bases with 100,000,000 to
100,190,385 output digits. The two centers are S and C/2.
Both are composite. The score counts all twelve off-center
sites x + rD, with the same D = 30,030.

**Six is the exact maximum for both choices of x.** At x = C/2,
43 of the 61 possible d have gcd(d/2,D) > 1. That common divisor
rules out every neighboring prime on 4,157,085 bases. In the
other 1,644,729 cases the maximum occurs 14 times. For S there
are 868,875 distinct centers before any output screening, and
six achieve the maximum. Each has its own signed arrangement
within its center convention.

| Center | Possible ≥6 after trial division through 1,201 | Possible ≥7 | Possible 12 | Actual sixes |
| --- | ---: | ---: | ---: | ---: |
| S | 291,738 | 126,738 | 2 | 6 |
| C/2 | 570,749 | 252,512 | 4 | 14 |

The [first enumeration](prime_thirteen_geometry_menu.py) used
inverse residues to mark columns, then bounded the remaining
count by testing the base-two Fermat condition. The
[independent enumeration](prime_thirteen_geometry_replay.py)
identified five-sets by bit signatures, marked direct products
modulo each small prime, and used the base-three strong probable
prime condition in reverse row order. Both checks used FLINT
primality decisions on possible leaders. A failed necessary
condition can only lower the upper count. Stopping below six in
the second pass retains every tie. The first pass was sufficient
to verify a maximum and a witness for each convention.

Two witnesses, with row offsets in units of D, are

~~~text
S   = 929897393722312316621249734781808643778019329
      −4 −2 +3 +4 +5 +6
C/2 = 250530593715410447935059222298633020936686665967
      −4 −3 −1 +2 +5 +6
~~~

### A prime pixel cannot itself divide the output

Every prime in S is 1 modulo 2¹⁹. Write x = hS with h = 1 or
d/2. For any offset t = rD+c in the full square, |r|, |c| ≤ 6,
we have |h−1+t| < 2¹⁹. Equality h−1+t = 0 occurs only at h = 1,
r = c = 0, where x is composite. Thus every prime site fails
the congruence 1 modulo 2¹⁹. In contrast a prime divisor q
of F gives C multiplicative order 2²² modulo q and hence
q ≡ 1 modulo 2²². This rules out using a prime site directly as
a divisor. A factor of a composite site needs its own analysis.

### Tracing the actual candidates

The [65 candidates](prime_thirteen_geometry_candidates.csv) are
sorted by base C with the candidate represented as C^2097152+1.
Each offset refers to the center in that row. Grid coordinates
are zero-based. All 65 digit counts were enclosed using Arb.
The smallest divisor column gives an explicit composite witness
where available. An empty entry means unresolved at 42 bits.

| Center | Bases | Passed 32 bits | 40 | 41 | 42 | Matched mean at 42 | Upper tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| S | 51 | 45 | 38 | 37 | 36 | 31.681 | .13423 |
| C/2 | 14 | 9 | 9 | 8 | 8 | 8.693 | .74787 |
| Union | 65 | 54 | 47 | 45 | 44 | 40.373 | .21302 |

The two selections have no common base. Direct powers checked
all 74,910 possible progression primes through 42 bits up to
the first hit per candidate. The [independent inventory replay](prime_thirteen_geometry_supply.py)
agreed at all four depths and reproduced the full 42-bit mask
with 3,603,715 survivors. The matched reference uses the count
of survivors for each S as a single observation. For the two
draws at multiplicity eleven, convolve the histogram with itself
and subtract each self-pair. Convolve this with the other four
histograms and the hypergeometric counts for each half-base d.
This retains siblings together. The unrestricted comparison
expects 65 × 3,603,715 / 5,801,814 = 40.374 survivors.

The apparent excess of 3.63 early survivors is too uncertain
to use. Under the illustrative independent rate of
2.2450975171 × 10⁻⁷ at 42 bits, the 44 give **0.000988%**
chance of at least one prime. A common increase of about
69,618× would be needed for 50%. The 44 have yet to pass the
planned deeper screen. No full prize-sized primality tests
were run.

## Can the pattern replace deep screening?

In the following model, even seeing the entire 13 × 13 square
around **both centers for every base** for free would still
require at least 2,223,643 tests for a 50% chance when starting
from the 42-bit screen. The bound allows arbitrary ranking and
machine learning using every menu. It is specific to the
residue and success assumptions below. It cannot give a lower
bound for other algorithms or for a physical list whose prime
density differs from the calibration.

### Which part is arithmetic?

Every site in the two physical squares lies between 2⁸⁰ and
2¹⁶⁰. Trial division through 2⁸⁰ therefore determines every prime
pixel. A complete-period surrogate for a prime pixel is survival
of these same divisions. Over full joint periods with the early
residues fixed, CRT gives independence from any finite set of
later divisibility tests at distinct primes above 2⁸⁰. The
surrogate equals actual primality on the bounded list. Outside
that range it can count a composite as a survivor or reject a
prime equal to a tested divisor. The finite list does not sample
an entire period.

Thus the [planned 82.6875-bit screen](gfn_family_intervals.md)
already extends past all columns that decide these pixels.
Under the search model with fresh later coordinates and a common
calibrated terminal rate there is no remaining predictive channel
through these divisions. The more interesting question concerns
an attempt to **skip** the deep screen.

### Model from 42 to 80 bits

Fix all earlier information. Put L = 2²¹, K = 2²⁰, J = 2⁵⁸.
Only q = 1 + 2Lk, K ≤ k < J, can affect both the shifted
trial divisions in this interval and the survival of F. Use
independent columns q. At each q fix the quadratic signs and
model the 58 field primes by independent uniform units having
the specified signs. A shared prime uses the same draw in
every row. Treat d as a constant. Observations outside these
columns are fixed or independent of them and of the remaining
win mechanism.

For each target i assume winning requires avoiding all its
central hits in these columns and a final acceptance independent
of these columns and probes. This last step can incorporate
survival at later primes. Dependence across rows is allowed.
Bound each final marginal by p and take N = 3,603,715 as the
maximum number of tested rows available. For the prices use
the nominal equal rate p = 1.781072417990198 × 42 / 333,192,839.
An upper bound on p needs this extra assumption. A lower
calibration alone would not establish the quoted ceiling.

Reveal the first small divisor of every site in the menus if
present. This gives at least the information of the prime flags.
Within each q stop probing sites already hit at earlier primes.
A menu may be processed in full by the observer. It contains no
new direct tests of the central F. The binary success or failure
of earlier full tests is allowed.

For a target i, call sites based on its same product S its own
sites. Call the sites around other products foreign. The caps m
per product and M total below allow the unscreened geometry,
even though fewer rows are available after 42 bits. The number
c bounds probes per inventory cell when each S is assigned to
one of its original cells. For a square each horizontal row
contains at most seven odd numbers. At the middle, if x is odd
exclude x itself, and if x is even every row contains just six
odd numbers. Thus at most 90 sites per center need probing.

| Menu | m | M | c |
| --- | ---: | ---: | ---: |
| Lines | 19 × 12 = 228 | 30,163,248 | 24 |
| Squares | 62 × 90 = 5,580 | 600,362,010 | 180 |

### Conditioning on a winner

At q each product S is uniform on its sign class of Lk units.
Any three distinct products are independent. Indeed the binary
incidence rows are distinct of odd weight five. No two or three
sum to zero modulo two, so some minor of order at most three
has odd determinant, necessarily ±1. In exponent coordinates
of the group of squares this gives uniform joint draws even
for composite Lk. A central hit has probability α ≤ 1/k,
and a shifted hit has probability at most 1/(Lk).

Fix i. At each q compare the actual transcript conditional on i
winning with this auxiliary experiment, given the past.

1. Draw the active own observations O conditional on i avoiding
   a hit at q.
2. Draw all active foreign observations given O under the
   original law, dropping the extra condition on the central hit.

#### Cost of the second step

Given O write α_O for the original conditional chance of a
central hit. The total variation error in the second step is
α_O times the distance between the foreign laws conditional
on a central hit and on a miss. The expectation of α_O in the
safe law is E[α_O(1−α_O)]/(1−α) ≤ α. Conditional cases with
zero safe probability have zero weight.

Under either conditioning the observations from each foreign
product have their ordinary marginal laws, and any two such
products remain independent by three-wise independence. For a
test f valued in [0,1], subtract its value on the blank record
and the increment from each single product with all others blank.
The expectations of these subtractions agree. With h nonempty
products the residual vanishes for h ≤ 1 and is at most h(h−1)
in absolute value otherwise. Summing pairs over both laws gives
an upper bound 2M²/(Lk)² on the distance.

Sharpen this using the [two-coordinate argument](prime_thirteen_survival.md#joint-bound-at-one-prime).
Choose two fields u,v from the triple of the target cell.
The joint observations missing either field remain independent
of S, since that omitted field has an independent uniform
coordinate. The same reasoning applies when conditioning on O
and the central outcome, both functions of S. Classify foreign
products by incidence 00, 01, 10 and 11 with u,v.

* Remove type 11, subtracting the separate increments for each
  removed product. With t nonempty 11 products and h total
  nonempty products, the error is zero if t = 0 or h = 1.
  Otherwise it is at most 1+t ≤ 2t(h−1).
* On what remains subtract the no-u and no-v versions and add
  the version missing both. These terms cancel in expectation.
  The mixed difference has magnitude at most two and requires
  both a type 10 and a type 01 hit.

Use the incidence counts n_ab on unscreened cells. Each type
has at most c n_ab sites, and M ≤ cN. After summing pairs over
both laws the distance is at most 4c² W/(Lk)², where the
[recomputed geometry](prime_thirteen_survival_joint.py) gives
W = max min (n₁₁ N + n₁₀ n₀₁) = 566,113,465,880. Minimize
over the three pairs of fields per triple and maximize over
triples. This avoids assuming independence of four products.

Take H = floor(K/40), θ = 4/log H. The [interval estimate](prime_thirteen_survival.md#summing-the-errors-and-pricing-a-test)
gives at most θ(h+H) eligible primes in the first h positions
starting at K. By partial summation,

    Σ 1/k³ ≤ Σ 1/[k²(k−1)] ≤ θ(1+2H/K)/(2(K−1)²) = T₃.

The expected total variation error of the auxiliary experiment
is bounded by ε = 4c² W T₃/L² after using E_safe α_O ≤ 1/k.
This holds uniformly at any previous history. Couple the two
experiments until their first disagreement to sum the errors.

#### How much can the own observations reveal?

The auxiliary law differs from the ordinary law only in the own
step. At a column with an own hit its likelihood ratio is at most
1/(1−α). With no own hit, writing β for the chance of any own
hit and ν for its joint probability with a central hit, the
ratio is

    (1−α−β+ν)/[(1−α)(1−β)] ≤ 1 + ν/[(1−α)(1−β)].

A collision at site hS+t implies q divides (dᵢ t)ᴸ+hᴸ.
Each possible q exceeds 2⁴². The number of distinct such q for
one site is at most floor(L b/42) with b the bit length of
638 |t|, since h ≤ 319 and the sum is below 2^(Lb).
For lines sum this over both signs of t = rD for r = 1…6 and
19 choices of h. For squares use b = 27 throughout. The total
counts B, including multiplicity across sites, are 299,792,754
and 7,522,783,020 respectively.

Let A(y) count these incidences with k ≤ y. At most m sites can
contribute at a prime. With U = H+1 to include the left endpoint,

    A(y) ≤ min(B, m θ(y−K+U)),    y ≥ K.
    T = K−U + B/(m θ).

Integrating A(y)/y² shows that their sum of reciprocals 1/k
is at most m θ[log(T/K)+U/K]. A site contributes at most 1/(Lk)
to ν. Also β ≤ m/(Lk). Thus the total log likelihood increase
on all blank columns is at most

    η = m θ[log(T/K)+U/K] / [L (1−1/K) (1−m/(LK))].

Write Zᵢ for the number of columns with an own hit and b₀ =
1/(K−1). The auxiliary likelihood ratio is at most
exp(η+b₀ Zᵢ). To control selection of rare records across the
list, under the ordinary law bound the conditional probability
of each hit column by m/(Lk), irrespective of history. The
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on (1, 1+2Lx] gives at most 4x/log x such primes up to x.
Partial summation bounds the sum of the conditional caps by

    λ = (m/L) [4/log J + 4 log(log J / log K)].

A union over j-element column subsets gives
P(Zᵢ ≥ j) ≤ λʲ/j!. Use N times this bound for the maximum
over i. Sum the exponential moment by tail differences,
bounding probabilities through j₀ by one. The remaining terms
are dominated by a geometric series with ratio
ρ = exp(b₀) λ/(j₀+2). With j₀ = 2 for lines and 4 for squares,

    E exp(b₀ maxᵢ Zᵢ)
      ≤ exp(b₀ j₀) [1 + N (exp(b₀)−1) λ^(j₀+1) / ((j₀+1)! (1−ρ))].

#### What this buys a scheduler

Call the preceding bound times exp(η) Λ. Fix external random
draws. For r tests follow the path of all misses. It selects
at most r distinct rows as a function of the observations.
A discovery requires winning at least one of these rows.
For each i, weight the event of selecting i on this path by the
conditional observation law given i wins. Apply the auxiliary
comparison, then sum over i. The maximum likelihood multiplier
applies to at most r terms on any record. The additive error
can affect all N terms, giving

    P(discovery in r full tests) ≤ p (r Λ + N ε).

This is an upper bound relative to the union estimate rp. The
ratio to rp does not itself give a speedup at fixed discovery
probability. The argument would fail if the final acceptance
step could read these same columns and concentrate all winners
on a rare mask.

| Observation | Λ upper | ε upper | Upper probability in 14 tests | Necessary tests for 50% |
| --- | ---: | ---: | ---: | ---: |
| Two lines | 1.0000640 | 5.568 × 10⁻¹¹ | 0.00031434% | 2,226,933 |
| Two full squares | 1.0015436 | 3.132 × 10⁻⁹ | 0.00031506% | 2,223,643 |

The [calculation](prime_thirteen_geometry_bound.py) uses
224-bit Arb intervals. A separate calculation reproduced the
bounds to the displayed precision. An exact toy check at
q = 29, 37, 41 used L = 2 and uniform sign classes. The fourth
product yz/x is determined by the first three. Two own probes
and three foreign probes generated 814 censored transcripts.
The foreign triple can reveal a central hit. Total variation
from the winner-conditioned law was 14,173/84,672 for ordinary
observations and 4,854,164,298,301/2,041,596,090,777,600 for the
auxiliary experiment, below the elementary pair bound
1,322,047/55,566,000.

## Reproduction

Use the [run13 shell function with pinned packages](prime_thirteen_survival.md#reproduction)
in this directory. The primary run fits and freezes both powers
before evaluating either. Use the geometry script without
`--test` to reproduce just training and the frozen choices.
The supply check also needs the C++17 compiler and GMP used by
the [public inventory](gfn_discovery_parity_inventory.md).

~~~sh
run13 prime_thirteen_geometry.py --test
run13 prime_thirteen_geometry_check.py
run13 prime_thirteen_geometry_menu.py
run13 prime_thirteen_geometry_replay.py
run13 prime_thirteen_geometry_supply.py --csv prime_thirteen_geometry_candidates.csv
run13 prime_thirteen_geometry_bound.py
~~~

| Final run on one M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Training and evaluation | 13.20 | 13.54 | 170,475,520 |
| Independent panel verifier | 9.14 | 9.46 | 110,182,400 |
| Inverse residue census | 4.17 | 4.40 | 146,341,888 |
| Direct census and public screen | 11.18 | 11.67 | 314,195,968 |
| Matched replay and CSV | 7.95 | 8.60 | 168,624,128 |
| Information bound | 1.05 | 1.08 | 175,456,256 |

The initial direct census, coordinate lookup and toy diagnostic
used an additional 11.60 CPU seconds. A final CSV, Decimal and
compatibility check used 2.35 CPU seconds. The CSV SHA-256 is
`19c605e886e9f5faca5316ad8babc8a91534904864e8169980bdfbc557e1f6b9`.
No GPU or cloud resources.
No reduction in the [end-to-end budget](gfn_family_intervals.md)
is supported. That plan uses a deeper initial screen than the
42-bit alternative priced here.
