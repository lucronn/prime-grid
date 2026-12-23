# Can the 13-prime pattern pick a 100-million-digit prime?

**The full square matched 20 of 34 prime neighbors at three
prize-sized exponents.** Two give proven composites. The other,
356,185,933, gives a 107,222,650-digit number with open primality
status on December 23. The highest quarter by pixel overlap
recovered 4.85 of 20 historical reports after averaging ties,
against five expected. Using the eight earlier discovery squares
to find the next twelve recovered three, exactly the uniform mean.
[Compare the top three](prime_thirteen_pixel_plot.png) ·
[Prediction tests and verified factors](prime_thirteen_pixel_forecast.md)

**The complete search replay covered 10,762,371 exponents.**
It included every range with zero discoveries in the historical
interval and checked the prize-sized predictions against a
PrimeNet inventory. Direct screening outperformed the learned
neighbor pattern in the evaluation range.
[Full comparison](prime_thirteen_coverage.md)

**The line-only ranking on perfect progressions gave a different
three-way tie.** The smallest yields a
100,029,873-digit composite. PrimeNet lists the other two as
untested for primality. On 1,537 exponents the top quarter
passed the early screen at 73.70% versus 73.72% overall.
The grid example 334,424,399 has a verified divisor at
k = 25,500, just 500 past the displayed cutoff.
[Nominations and divisor checks](#prize-sized-picks)

**The spacing of 30,030 protects a possible divisor.** On a
centered line of large prime exponents it rules out 21 small
prime factors of 2p+1. If 2p+1 itself is prime and p is
3 modulo 4, it divides 2^p−1. Later in the search, the same
21 tests pass the same fraction of positions over a full
period for every eligible exponent.
[Arithmetic explanation](#what-the-original-spacing-predicts-about-a-possible-divisor)

**After the same arithmetic screen, matching the multipliers
and five-prime products gave 2,385 proved primes against 2,369
expected.** Further screening found 2,722 with 2,301 fewer full
decisions. On 32,768 prize-sized candidates the rule picked
12,519 early survivors against 12,592.5 expected. These passes
have unknown primality.
[Matched test](prime_thirteen_balanced.md)
· [Conditional limit on choosing multipliers](gfn_family_oracle.md)

**Ranking by density alone found 444 primes in 8,223 slots on
two new small samples.** The random expectation was 414.68.
Direct screening found 528. Of the 444 primes, 367 had exactly
the same pattern of neighbors as a composite at the same power.
Neither sample met the threshold for using the ranking.
[Density test and examples](#can-a-dense-line-pick-a-prime-output)

**Testing the spacing around the base led to 65 prize-sized
generalized Fermat candidates.** The 42-bit screen left 44
unresolved against 40.37 expected under matched random selection.
On independent smaller inputs a model trained on the positions
of the neighbors found 1,829 primes against 1,827.88 expected.
[Spacing test and limits](prime_thirteen_geometry.md)
· [65 candidates with screen results](prime_thirteen_geometry_candidates.csv)

**The line showed no advantage in a direct screen of prize-sized
Mersenne candidates.** After the initial exclusion, 1,133 of
1,537 survived versus 1,143 matched controls. Of the original
1,584, the two stages proved 451 composite. One of the 1,133
passes has a [verified larger divisor](#prize-sized-picks).
[Matched screen](#matched-screen-results)

For a separate test of nearby values of generalized Fermat
numbers, the score picked 3,504 proved primes on fresh small
examples against 3,503.85 expected by chance. A deeper screen
picked 4,335 in the same number of slots.
[Replication](prime_thirteen_survival.md#measured-results) ·
[Conditional limit for the full list](prime_thirteen_survival.md#the-full-search-list)

**A perfect line can pick a composite with 106,071,716 digits.**
All 13 exponents are prime. The middle exponent is 352,362,611,
and 704,725,223 divides its Mersenne number. A second example
works at exactly the original spacing of 30,030.
[Counterexamples and remaining supply](#perfect-lines-with-composite-mersenne-centers)

**The 13-row line alone picked 8 of 21 Mersenne discoveries,
against 5.22 expected by chance.** The chance of at least eight
under the comparison model was 12.63%. Across two generalized
Fermat panels it picked 601 of 2,533 reports against 633.25.
[Center test and divisibility proof](#center-test-results)

**Adding the five side marks** gave weaker Mersenne results.
The prime-neighbor ranking retained six of 21 known Mersenne
discoveries versus 5.22 expected under uniform selection. The
divisibility ranking retained 617 of 2,533 historical generalized
Fermat reports versus 633.25 expected. The exact 18-prime pattern
has one occurrence in the saved grid. Every exponent in it is
too small for a 100-million-digit Mersenne prime.

[Explore the spacings](prime_thirteen_repeats.html#spacing) ·
[Why five neighbors suffice](prime_thirteen_steps.md)

## Mersenne exponents

For each known discovery in the test, put its prime exponent
at each position of the central line. Flip the picture through
a half-turn and repeat. Keep the largest number of primes at
the other 17 marks. Compare it with prime exponents in the same
8,192-number block with the same residue modulo four.

The highest quarter kept **6 of 21**, missing 15. Random selection
at the same quotas expects 5.2179. The one-sided tail is .4269
under independent random locations for the discoveries inside
the matched groups. Averaging all tie orders gives 6.2204.
The sample is small, and Mersenne search coverage can vary by
exponent. A factor of 1.15 in these counts has wide uncertainty.

The neighboring locations for 859,433 and 1,398,269 overlap.
Keeping either one of this pair gives 20 disjoint panels and
six hits against 4.9703 expected, upper tail .3768. A segmented
sieve and FLINT agreed on all queried primality labels. The
21 panels used 532,351 distinct exponent and neighbor sites.
The reference list is SymPy 1.14.0's 52 known Mersenne prime
exponents. These are reported discoveries, with no recomputation
of the large Mersenne proofs.

**334,424,399** scores five. Its best placement uses the half-turn
at original row 5, counting from 1. The five primes are 334,184,159,
334,364,339, 334,484,459, 334,514,489 and 334,544,521.
Among 211 matching prime exponents, 120 score higher and 50 tie
including this one. The highest 52 all score higher. A separate
[divisor check](#prize-sized-picks) proves this candidate composite.

### How many possible exponents does the grid supply?

The minimum exponent for 100 million digits is 332,192,807.
Count the saved [13-prime lines](prime_thirteen.csv) before any
Mersenne-specific screening, with each exponent counted once per set.
The earlier queue ceiling was 369,177,120. The separation row uses
only the spacing test, regardless of whether the five neighbors
themselves are prime there.

| Selection | Lines | Large enough | Large enough at middle | In earlier queue range |
| --- | ---: | ---: | ---: | ---: |
| All 13-prime lines | 596 | 1,584 | 122 | 440 |
| Spacing forces disjoint frames | 15 | 37 | 2 | 7 |
| All five neighboring primes present | 1 | 0 | 0 | 0 |

Even granting all 1,584 exponents survival through 84 bits, the
[earlier model](mersenne.py) gives about **0.0561%** for at least
one prime if the outcomes are independent and there is no enrichment.
For the 37 it gives **0.00124%**. These are hypothetical supply
calculations. The grid covers only through 536,838,145.
The [elementary check below](#perfect-lines-with-composite-mersenne-centers)
rules out 47 of the 1,584. The [extended screen](#matched-screen-results)
rules out another 404. Availability and deeper survival remain open.

## Placing the candidate itself in the picture

Let s = 30,030. In any configuration where the 18 marks are
large primes, the central value c must be 13 modulo 30, or
17 for the half-turn. This follows by testing the columns
−2, 0, 4, 6 at 2, 3 and 5. All 18 marks must therefore be in
{11, 13, 17, 19} modulo 30 across the two orientations.
For every odd p ≥ 3, 2^p − 1 is 1 or 7 modulo 30.
**A large Mersenne prime cannot occupy any of those 18 sites.**
An exponent p can still occupy a site.

For F = B^(2^n) + 1 with n ≥ 4, F is 1 or 2 modulo 17.
The [five marks](prime_thirteen_repeats.md) force c to be 4 or
13 modulo 17. **F cannot occupy the middle.** For even B coprime
to three, F is 2 modulo three, so only the half-turn is possible
on the central line. Write F = c − rs, −6 ≤ r ≤ 6. With c ≡ 13
and s ≡ 8 modulo 17, the only solution is r = −5 and F ≡ 2.

For each of n = 16, 17 and 21 that position passes every test
through 31 for exactly 207,360 / 56,179,409 ≈ **0.3691%** of even
bases coprime to three in a complete residue period. This counts
bases allowing all the other marks through the screen. It says
nothing about their actual primality.

For any odd prime q dividing F, B has order 2^(n+1) modulo q.
Thus q exceeds 31 at all three powers. The score uses B modulo
the product of the primes through 31. Every additional finite
screen of F uses distinct primes coprime to that product.
Consequently each score class has exactly the same survival
fraction over a complete joint period by the Chinese remainder
theorem. Restricted base inventories and finite ranges still
need empirical checks.

## Historical generalized Fermat comparison

Each reported prime competes against 31 matched 24-bit survivors.
Rank by the best number of additional marks clearing division
through 31. Keep eight. The reported numbers span 552,393 to
1,104,785 digits in two disjoint ranges. The controls have unknown
primality. This measures **recall of published reports** under a
fixed quota, assuming comparable historical coverage.

| n | Reports | Selected | Missed | Uniform mean | Ratio and 95% block interval | Upper tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 1,903 | 467 | 1,436 | 475.75 | 0.982 (0.910–1.053) | .687 |
| 17 | 630 | 150 | 480 | 157.50 | 0.952 (0.795–1.111) | .768 |

With the deeper 27-bit screen the pattern kept **518 and 172**,
versus **534.71 and 177.05** expected for uniform selection at
that depth. The full score of 17 occurred on six and one reports,
and on 209 and 81 control draws. Scores tied the corresponding
report on 11,459 and 3,925 control draws. Across the two panels
81,056 rows represented 81,019 distinct bases. The uncertainty
calculation resampled the 80 and 48 complete height blocks so
that recurring bases stayed together. Both ranking comparisons
failed the predeclared requirements.

### Reproduction and cost

Use Python 3.12, NumPy 2.5.5, python-flint 0.9.0, gmpy2 2.3.2,
SymPy 1.14.0 and C++17 from the project directory.
The [archived source](gfn_discovery_history.tsv) is the December
20 PrimeGrid history, with [provenance](gfn_discovery_history.md).
The independent C++ pass verified every score and both screens
on all 81,056 entries, checked all 3,783 raw reports for small
divisors and recovered all 2,533 eligible reports. Sorting and
comparison counts agreed on every ranking decision.

```sh
python -B prime_thirteen_predict.py --rows /tmp/prime-thirteen-sample.txt
clang++ -O2 -std=c++17 prime_thirteen_predict_check.cpp -o /tmp/check-pattern
/tmp/check-pattern /tmp/prime-thirteen-sample.txt gfn_discovery_history.tsv
python -B prime_thirteen_exponents.py
```

Final one-thread M4 runs used 0.97 CPU seconds for the GFN
analysis, 0.30 for the independent checker and 2.97 including
imports for the exponent test. Maximum resident size was
176,799,744 bytes. GFN scoring and ranking used 0.034 seconds,
versus 0.186 for the sampled deeper screens. Compilation, earlier
passes and data collection are additional. No new full-size
primality test or GPU allocation. The estimate remains 93,490.705158
conditional T4-years at probability 0.500089126765061.

## Protocol before matching the reports · December 23, 2026

Test the new [five-neighbor pattern](prime_thirteen_steps.md) three ways.

* Use prime exponents as the points on the map. Count exponents
  giving at least 100 million digits among all 596 recorded lines,
  among lines whose step passes the separation rule, and among
  those with all five actual neighboring primes. Also count eligible
  middle exponents and those fitting the existing Mersenne queue.
  Include the user's 334,424,399. Count distinct exponents once.
  Use the earlier TF84 probability formula as a scale assuming full
  survival, with no new divisor work or status claim.
* Use the candidate number itself at the middle. Check exact
  small-prime constraints for Mersenne and generalized Fermat
  candidates. For a relaxed test place the number on **any** of
  the 13 center positions, allowing both original orientation and
  half-turn. Score it by the largest number of the 17 remaining
  marks avoiding all prime divisors through 31 at the original
  step of 30,030. This is the last prime in the pair theorem.
  Compute from residues alone, without testing any neighbor for
  primality. More surviving neighbors is the single prediction.
* Use the two [archived PrimeGrid panels](gfn_discovery_history.md)
  for B^(2^n)+1, n = 16 and 17. Prior work used these reports.
  This is a retrospective comparison. Keep all 1,903 and 630
  previously eligible reports. For each draw 31 distinct controls
  uniformly from other 24-bit survivors in the same interval of
  2²² bases and same valuation of B at 2, pooling valuations ≥5.
  Keep even B coprime to three and use the same odd-part exclusions.
  Sample without using report status so a control can be another
  positive. Controls are population samples with unknown outcomes.
  Use PCG64 seed 202612231300+n. Break ties by an independent
  uniform permutation from seed 202612231400+n.
* Rank the reported base together with its 31 peers. Count it if
  it places in the top eight. Compare to 25% uniform recall, and
  to the expected hits of uniform choice of eight among survivors
  of the deeper 27-bit screen in each set. Also score the same
  eight-slot budget at 27 bits. Report lost positives, full-score
  counts, ties and score cost. For both levels require at least
  1.05× the 24-bit random expectation, more hits than the deeper
  control, and an upper-tail probability below .025 versus random
  in each panel. Use independent label shuffles within matched
  sets, equivalent to a binomial reference for the quota. Check
  uncertainty with 8,191 whole-block resamples, PCG64 seed
  202612231500+n. Require both lower 95% endpoints above one.
  If either level fails, retire this ranking for queue changes.
  Reporting differences or shared controls can affect the reference.
  Require independent verification of the score and both screens.
  Leave n=18, all later production outcomes and GPU time untouched.

Also calculate whether the maximum possible score is attainable
on even bases coprime to three for n = 16, 17, 21. Count by
Chinese remaindering, separately for each candidate position.
This is an arithmetic check on feature availability, with no
primality labels. Count the number of opportunities remaining
after allowing extra shifts before reading the historical ranking.

### Additional Mersenne check after the GFN comparison

As a distinct hypothesis, put p itself anywhere on the center
line of the same 18-site pattern. Now the neighboring integers
are small enough for full prime tests. Use all known Mersenne
prime exponents above 360,372 in SymPy 1.14.0, so every tested
position is positive. Compare to all prime exponents with the
same residue modulo four in the same aligned block of 8,192.
Check blocks for overlap. The primary score is the largest
number of other **actual primes** among the 17 marks across
the same 26 placements. Rank the highest quarter of each
block, rounding the quota down. Break ties with PCG64 seed
202612231600+p starting from ascending p values. Use the
actual quota fraction in each block for an independent
uniform-label convolution. Also report fractional inclusion
under averaging all boundary ties. Require ≥1.05× recall and
an upper tail below .025, with fractional inclusion also
exceeding random. Check all labels by two implementations.
Report the same diagnostics for 334,424,399 outside the study.
These small panels do not have matched Mersenne testing
histories. No conclusions about individual Mersenne numbers
or tests of them are planned.

The 21 exponent panels used disjoint exponent blocks, but 1,427
neighbor or exponent locations had appeared in another panel.
As a sensitivity check, connect panels sharing any queried site,
including through a third panel. Report the range of results over
every choice of one entire panel per component. Keep the same ranks,
reference law and original cutoff. For the historical GFN comparison
also check the ranks by sorting instead of counting comparisons.

## The original middle row without extra marks · December 23, 2026

### Protocol before scoring

Fix the step at 30,030 and the candidate in the middle. Use only
the six rows above and six below. First enumerate every center
residue compatible with thirteen large primes modulo 17. Compare
this with the two target families and check by direct enumeration.

Then test a weaker rule on the same historical panels as above.
Give higher priority to more surviving neighbors. For Mersenne
exponents count actual primes at the twelve positions around p.
For generalized Fermat values count positions around the output
clearing division through 719, the cutoff from the
[hidden-center comparison](prime_thirteen.md#can-twelve-primes-predict-the-hidden-middle).
Exclude the middle from both scores. Keep the previous candidate
sets, uniform top-quarter quotas rounded down, primary 24-bit base
screen and random tie seeds. Check scores independently. Report
the expected recall averaging over all tie orders too.

Treat this as a retrospective comparison using previously seen
reports. Require at least 1.05 times uniform selection, a one-sided
uniform-label tail below .025 per family and above-uniform recall
with ties averaged. Require both generalized Fermat levels to beat
uniform selection separately before pooling evidence for a gain.
Use the original block resampling for those levels. A positive
result would need confirmation on fresh data. The user's example
is a separate diagnostic outside the historical samples.

### Sensitivity checks after observing eight Mersenne hits

Compute the full hit-count distribution over independent uniform
tie orders and the smallest hit count that passes the .025 tail
cut. Drop each of the 21 discovery panels in turn and repeat the
original comparison. As checks, shuffle which prime exponent
carries the discovery label in each block 19,999 times and
bootstrap whole discovery panels 19,999 times, using PCG64
seed 202612231700. These are diagnostics on the same data.

### Center test results

**At the original step, every large Mersenne or generalized Fermat
candidate considered here has at least one composite neighbor in
the twelve rows.** The result holds even after removing all five
side marks. Write the center as N and take N > 180,197, so the
smallest entry exceeds 17. Since 30,030 ≡ 8 modulo 17, the entry
N + 30,030r is divisible by 17 exactly when r ≡ 2N modulo 17.
The only center residues that avoid 17 across all thirteen rows
are 4, 5, 12 and 13.

| Center | N modulo 17 | Row r forced composite, in the same order |
| --- | --- | --- |
| 2^p − 1 for p ≡ 1, 3, 5, 7 modulo 8 | 1, 7, 14, 8 | +2, −3, −6, −1 |
| B^(2^n) + 1 for n ≥ 4, with 17 dividing B or otherwise | 1, 2 | +2, +4 |

The first row follows from 2⁴ ≡ −1 modulo 17. For the second,
16 divides the exponent, and every nonzero residue has sixteenth
power 1. At p = 334,424,399, **the neighbor N − 30,030** is
divisible by 17. The center N is divisible by 17,055,644,349,001.
Changing the spacing or moving N to another row can remove the
obstruction.

The weaker ranking asks whether more surviving neighbors predict
a prime. For Mersennes the center is now **the exponent p**.
The generalized Fermat comparison uses the output itself, with
neighbors screened through 719. The following counts are recalls
of reported discoveries, conditional on the matched groups.

| Panel | Top quarter | Missed | Uniform mean | Mean over ties | Ratio to uniform (95% bootstrap interval) | Upper tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mersenne exponents | 8 / 21 | 13 | 5.218 | 8.091 | 1.533 (0.766–2.303) | .1263 |
| Generalized Fermat n = 16 | 451 / 1,903 | 1,452 | 475.75 | 443.427 | 0.948 (0.872–1.022) | .9099 |
| Generalized Fermat n = 17 | 150 / 630 | 480 | 157.50 | 157.898 | 0.952 (0.835–1.074) | .7681 |

The 21 exponent panels use 69,485 distinct sites, with no shared
sites between panels. Uniformly placing the discovery in each
block gave a simulated upper tail of .12335. Dropping one panel
at a time gave exact tails from .0987 to .2097. The original
threshold requires at least ten hits. Only 5.47% of independent
random tie orders get there. The bootstrap resamples discovery
panels for Mersennes and the 80 or 48 height blocks for generalized
Fermat reports. The intervals describe these historical samples.
Variation in search coverage and reuse of the same reports limit
any transfer claim.

The example p = 334,424,399 has three prime neighbors in the
centered column, at 334,364,339, 334,484,459 and 334,514,489.
Of the 211 eligible exponents, 79 score higher and 52 tie,
including p. The top 52 all score higher. Neither family meets
the decision rule. Keep both scores out of candidate scheduling.

### Reproduce the center test

[The replay](prime_thirteen_center.py) verifies the historical
snapshot digest, checks every exponent site by segmented sieve
and FLINT, and compares per-prime masks with GMP modular powers
and gcds against a separately generated product of primes through
719 on all 81,056 generalized Fermat entries. Rank comparisons
and sorted quotas agree. Run from this directory.

~~~sh
rtk /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with sympy==1.14.0 --python 3.12 python -B -u prime_thirteen_center.py
~~~

The final run used 4.47 CPU seconds, 4.69 elapsed seconds and
137,641,984 peak resident bytes on one low-priority M4 thread.
The earlier run before sensitivity checks used 4.57 CPU seconds.
The two generalized Fermat scoring and ranking passes together
took 0.034 CPU seconds in the final run. No GPU, Colab, or new
full-size primality tests.

## Perfect lines with composite Mersenne centers

Place a prime exponent p in the middle of a complete line. For
p ≡ 3 modulo 4, if q = 2p + 1 is prime, then q ≡ 7 modulo 8.
The supplementary law for 2 and Euler's criterion give
2^p ≡ 1 modulo q. For p > 3 this proves that the Mersenne number
is composite. The following two lines have 13 prime exponents each.

| First exponent | Step | Middle p | Digits of 2^p − 1 | Verified divisor 2p + 1 |
| ---: | ---: | ---: | ---: | ---: |
| 339,750,011 | 2,102,100 | 352,362,611 | 106,071,716 | 704,725,223 |
| 682,539,280,751 | 30,030 | 682,539,460,931 | 205,464,850,965 | 1,365,078,921,863 |

The first line is in the saved grid with a step of 70 × 30,030.
The second comes from the [fixed-step extension](prime_thirteen.md#the-first-fourteen-at-the-same-step).
On the original line, even the second exponent p = 14,963,653
gives a composite. Direct modular exponentiation gives 2^p ≡ 1
modulo 89,781,919 = 6p + 1. This last calculation uses a separate
divisor check. The two centered examples refute a guarantee.
The [matched comparisons](#center-test-results) address whether
counting neighbors can still improve a ranking.

### What transfers to a possible divisor

Write D = 30,030. For each nonzero row r from −6 through +6,
the identity 2p + 1 = 2(p + rD) − (2rD − 1) links the row
to q. If a prime divides 2rD − 1 and q, it divides p + rD.
When p − 6D > 12D + 1 and all twelve neighbors are prime, this
is impossible. The twelve constants together exclude exactly
21 distinct primes from q by this argument. For example, the
rows at −1 and +1 exclude 17 and 19 respectively. These are
restrictions on a possible divisor of the Mersenne number.
The second centered example satisfies every restriction and q
itself is prime.

### Supply after the elementary exclusion

The [replay](prime_thirteen_euler.py) expanded every overlapping
window in the [saved census](prime_thirteen.csv) and counted each
exponent once per selection. The q = 2p + 1 check alone excluded
47 of the 1,584 prize-sized exponents, including three of the
122 centers. Those centers were 352,362,611, 420,229,079 and
465,673,739. Ordinary Mersenne sieving already covers this check.

Assume every remaining exponent survives screening through 84 bits,
has the [earlier modeled rate](mersenne.py) and is independent.
The last column scales every rate by the same integer until one
minus the product of failure probabilities reaches one half.

| Positions | Remaining | Conditional chance of at least one prime | Multiplier needed for 50% |
| --- | ---: | ---: | ---: |
| Any of 13 | 1,537 | 0.05448% | 1,272× |
| Middle only | 119 | 0.004455% | 15,514× |

These figures describe the limited supply on the saved grid.
Actual 84-bit survival and any increase in prime yield are unknown.
The seven-base deterministic check and FLINT agreed on all reported
primality tests. The three example lines and their divisors passed
trial division through each square root. Python and FLINT modular
powers agreed. Decimal intervals fixed the digit counts. Run
`python -B prime_thirteen_euler.py` with the environment above.
The final low-priority M4 run used 0.28 CPU seconds, 0.30 elapsed
seconds and 55,099,392 bytes peak memory. No large integers of
prize size were materialized.

## Do exponents on perfect lines survive screening more often?

### Protocol before the extended screen · December 23, 2026

Use the 1,537 distinct prize-sized prime exponents left after the
known Euler exclusion. For each p in ascending order take the
nearest unused prime exponent in the same 8,192-number block
and the same class modulo four. Require the control to be in
the prize-sized part of the saved grid, off every saved line
and clear of the Euler exclusion. Break distance ties downward.
Freeze all pairs before extending the screen.

Check each Mersenne number for divisors q = 2kp + 1 at every
k from 2 through 4,096, stopping at the first divisor. This
range keeps q below 2⁴². Compare the fraction passing in each
arm. Report middle positions separately as descriptive counts.
Group all pairs from the same 13-term window together, joining
groups transitively on shared exponents or matching blocks.
Use 19,999 whole-group sign flips of paired differences and
19,999 whole-group bootstrap resamples, in order, with PCG64
seed 202612231912. The sign test assumes exchangeability within
groups under the null. Require at least 1.05× as many survivors,
an upper tail below .025 and a lower 95% bootstrap limit above
one to investigate further. Independently reproduce the controls
and first divisors. This measures early survival only. A prime
yield claim would need independent primality outcomes beyond
the screen.

### Matched screen results

| Exponents after first exclusion | Pairs | Both passed | Line only | Control only | Neither passed | Line pass rate | Control pass rate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Any position | 1,537 | 829 | 304 | 314 | 90 | 73.72% | 74.37% |
| Middle only | 119 | 62 | 21 | 26 | 10 | 69.75% | 73.95% |

The exponents on the lines had **10 fewer survivors** than the
controls, a difference of −0.65 percentage points. The survival
ratio was 0.99125, with a 95% group bootstrap interval of
0.95129–1.03610 and an upper tail of .67315. The 193 groups
included at most 128 matched pairs each. No control was more
than 164 away. The full census counts are exact for this sample.
The uncertainty estimates depend on the group assumptions.

Of 1,584 original exponents, 47 failed the Euler check and a
further 404 gave an explicit divisor here. This leaves 1,133
early passes, including 83 middles. The following scenario
predates the [larger divisor](#prize-sized-picks) found in the
public record. If all 1,133 had survived through 84 bits
and had independent outcomes at the earlier modeled
rates, their chance of at least one prime is **0.04013%**. A
common integer multiplier of at least 1,727× on those rates
would be needed for 50%. For the 83 middles the corresponding
figures are 0.003110% and 22,195×. Survival through 84 bits is
hypothetical. Passing a test for small divisors does not imply
primality. This comparison gives no reason to prioritize lines.

### Replaying the matched screen

For each prime p, any prime divisor q of the Mersenne number
has 2 of order p, so 2p divides q−1. Every q tested here is
less than (2p+1)². Thus any divisor found this way must itself
be prime, and the [first pass](prime_thirteen_line_screen.py)
can skip q with any prime divisor through 43. It uses Python
modular powers. The [independent pass](prime_thirteen_line_check.py)
uses FLINT to check primality, GMP modular powers and the
necessary condition q ≡ ±1 modulo 8. Both agreed on all pairs
and first witnesses. In ascending p order, hash ASCII rows
with a trailing line feed. The first digest uses p,c and the
second uses p,c,k_p,k_c, comma-separated with no spaces and
zero for a pass.

* Pair SHA-256 `3b265a08df74dd29cdcc2084d3ad45ac10027e028d80939c635809f2a8a001e1`
* Witness SHA-256 `99af3e6e2db20def21fe1e9d65b9a2aaa935885bed5a8150d0b739e28d683118`

Use [the pinned environment](prime_thirteen_survival.md#reproduction).
The pairing pass, primary screen and independent run used 0.33,
7.38 and 1.79 M4 CPU seconds respectively. Peak resident memory
was 61,440,000 bytes on one low-priority thread. The screen
uses public exponents only.

~~~sh
run13 prime_thirteen_line_screen.py
run13 prime_thirteen_line_screen.py --screen
run13 prime_thirteen_line_check.py
~~~

## Can a dense line pick a prime output?

### Protocol before any new labels · December 23, 2026

The [learned positions](prime_thirteen_geometry.md) comparison
held the number of prime neighbors fixed. Test **density itself**
without fitting. Choose at least six of the twelve neighbors
at distance 30,030 times r, r = ±1,…,±6. Six was the maximum
found in both versions of the prize inventory. Ask separately
how often the identical twelve bits lead to both outcomes.

* Use two new ranges for F = (2x)ᴸ + 1. In the previous
  [stripe construction](prime_thirteen_geometry.md#protocol-before-training--december-23-2026)
  take 96 stripes of width 13 × 30,030, starting at 250,000,000
  for L = 8 and 290,000,000 for L = 16. Use all primes x in
  the central row. The sites of different observations are
  disjoint. Screen F through 719 and take every survivor meeting
  the density threshold. Freeze both selections before labels.
  The prize centers are composite, so this tests transfer to a
  smaller analogue with known outcomes.
* Give each control the same number of choices within each
  stripe. Compare uniform selection and uniform selection after
  screening F through 4,096. Use the same ascending random
  priority in both arms, from PCG64 with seed 202612232000 + L
  and one draw per initial x. Require enough choices in each
  stripe. Charge feature computation and verification. Treat
  quotas as supplied to the controls.
* Primary endpoint per power is the number of proved primes
  divided by the sum of the stripe-specific uniform expectations.
  Use 19,999 stratified hypergeometric draws followed by 19,999
  whole-stripe bootstrap resamples with seed 202612232100 + L.
  Require both powers to reach 1.05×, with one-sided tail below
  .025 and lower 95% endpoint above one. For a scheduling change
  also require at least as many primes as deeper screening and
  lower cost per prime than both controls. No alternative threshold.
  Verify decisions and counts independently. Keep L = 32 reserved.
* Count identical oriented masks giving opposite proved outcomes
  among picks. At prize size group the public grid by the exact
  five-prime product S. Compare results at 42 bits within each S,
  including the six maximum-density S. These describe limits on
  sharing a decision and give no new prime labels. Keep deeper
  outcomes sealed. Use a single low-priority CPU thread.

### Results of the density test

The [segmented sieve](prime_thirteen_dense.py) and the
[independent scalar program](prime_thirteen_dense_check.py)
agreed on all 296,060 inputs, both sets of masks, every selection
and all 6,977 proved primes. The [predecessor proofs](prime_thirteen_survival.md#proofs-and-checks)
apply at both powers. Both controls filled every quota.

| L | Output bits | Raw inputs | Passed 719 | Passed 4,096 | Proved primes | Dense choices |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 232–233 | 148,826 | 48,738 | 39,501 | 3,637 | 2,906 |
| 16 | 466–469 | 147,234 | 89,731 | 72,863 | 3,340 | 5,317 |

| L | Random mean | Random draw | Dense line | Direct screen | Dense lift | Bootstrap 95% interval | Upper tail |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 217.44 | 219 | 238 | 264 | 1.0946 | 0.9587–1.2346 | .0750 |
| 16 | 197.24 | 213 | 206 | 264 | 1.0444 | 0.9038–1.1881 | .2644 |

The combined excess of 29.32 over a uniform draw's mean is
descriptive. Both intervals include one. On the same quotas
the expected direct-screen yields are 268.27 and 242.88.
Direct screening found 84 more primes than the density rule
across the two samples.

| L | Dense recall | Primes missed | Stripes with hits | Dense ms/prime | Uniform ms/prime | Direct ms/prime |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 6.54% | 3,399 | 88 | 1.004 | .527 | .494 |
| 16 | 6.17% | 3,134 | 86 | 2.118 | 1.502 | 1.344 |

The per-prime CPU times include preparing the inputs, computing
each feature, ranking, deciding the selected outputs and replaying
proofs. The dense arm spent 128.28 and 131.92 ms on the masks
alone. Its unselected decisions and proof checks cost another
648.07 and 3,855.86 ms as research work. These timings apply to
the small samples.

### Identical patterns with opposite answers

For x = 278,693,479 and x = 252,940,777 the seven consecutive
sites at r = −6,…,0 are prime. All six sites at r = 1,…,6 are
composite for both x. Yet (2x)⁸ + 1 is prime in the first case
and fails the base-two Fermat condition in the second. At L = 16
the same contrast occurs for x = 302,692,927 and x = 290,977,691
with prime offsets −6, −5, −4, −2, −1, 0 and 2. FLINT also
checked the four outputs directly.

| L | Different oriented patterns selected | Patterns with both outcomes | Proved primes in those patterns | Composites in those patterns |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 1,353 | 170 | 183 | 398 |
| 16 | 1,695 | 175 | 184 | 671 |

Consequently 367/444 or 82.7% of selected primes share all
twelve bits with a composite at their own power. This rules out
exact identification from those bits alone on these data. The
yield comparison tests the separate question of prioritization.

### Repeated patterns at 100 million digits

For the [prize inventory](prime_thirteen_geometry.md#the-prize-sized-inventory)
write C = dS and F = C^(2²¹) + 1. Fixing S preserves the entire
square around S. Changing d changes F. In the 5,801,814 cases,
783,665 of the 868,875 distinct S occur more than once.
**673,886 of those repeated S (86.0%) give both early exclusions
and passes** at 42 bits. The mixed groups contain 3,258,281
passes and 2,111,030 exclusions. A pass means unresolved.

Even if an oracle saw all early results and assigned the better
of the two answers separately to each S, it would make at least
1,871,288 mistakes (32.25%). Sum the smaller count in each group.
This is an exact bound for predicting **early survival** from S
alone, including any pattern computed solely around S. It leaves
open rules using d or predicting a different endpoint.

For the six densest S the passes by group were 2 of 3, 4 of 4,
6 of 8, 7 of 11 twice and 10 of 14. For instance at
S = 1014855187747891279534860752768370148107091969,
d = 500 gives a divisor 155,189,249 while d = 502 passes.
Both have exactly the same pattern around S. The [public grid
replay](prime_thirteen_geometry_supply.py) grouped by combinatorial
rank. An independent count grouped the unscreened inputs and
[ordered survivors](gfn_family_repartition.md) by 58-bit field
membership vectors. Both counts agree.

### Reproduce the density test

Use the [pinned run13 command](prime_thirteen_survival.md#reproduction).
The first invocation selects without reading labels. The
selection digests cover ascending x as little-endian uint64.

* L = 8, `0142e7e58c9eb2c1fdd2463509d98ec44a85c5221ead8f0ddec7317b15975e0d`
* L = 16, `964262f6f1ff7c16a641a36e4a74202349578a1478c7e370685d534b7c6974ca`

~~~sh
run13 prime_thirteen_dense.py
run13 prime_thirteen_dense.py --labels
run13 prime_thirteen_dense_check.py
run13 prime_thirteen_geometry_supply.py
~~~

In order these took 2.35, 7.22, 4.53 and 7.87 CPU seconds
on a single low-priority Apple M4 thread. Maximum resident
memory among the four runs was 175,800,320 bytes. The independent
group count and four direct checks used another 1.38 CPU seconds
and peaked at 321,273,856 bytes. No GPU, Colab or full-size
primality tests. Neither sample qualifies the density rule for
scheduling.

## What the original spacing predicts about a possible divisor

### Protocol for the arithmetic comparison · December 23, 2026

Take a centered line of 13 prime exponents with the original
step D = 30,030. For prime p at its center, possible prime
divisors of 2^p−1 have the form Q = 2kp+1 and Q ≡ ±1 mod 8.
For p ≡ 3 mod 4 and k = 1, primality of Q would actually
exclude the candidate. Measure two different effects.

* Compare the fraction of allowed residues of p that leave
  Q unobstructed at each odd prime for k = 1. Give both
  selections the condition that p itself avoids zero. In the
  line arm require all twelve neighboring rows to avoid zero
  too. Take the product of these relative fractions. Enclose
  its infinite tail. This product models local selection and
  has no primality labels.
* With actual fixed p, bound the maximum change in the number
  of k passing the 21 divisibility conditions implied by the
  line at k = 1, applied as a wheel to possible divisors at
  every k. Include the mod 8 requirement. Use all p from the
  grid above the 100-million-digit threshold. Bound a full
  doubling interval beyond the hypothetical 84-bit cut and
  the signed difference in reciprocal weights over any common
  tail of k. Check both complete periods on smaller wheels
  and short intervals on the full wheel by direct enumeration.
  Do not infer the probability of a prime from these counts.

### The first possible divisor

At the center of a perfect line at step 30,030 the local
ratio for **2p+1 to avoid divisibility** is between 1.125859
and 1.125898. This points in an adverse direction. If p is
3 modulo 4 and 2p+1 is prime, it divides 2^p−1. The ratio
measures a product of fractions of residue classes. Converting
it into a relative frequency of prime values of 2p+1 would
require a prime tuple conjecture. Multiplying a Mersenne
success probability by this ratio has no justification.

For each odd prime ℓ, sample residues of p uniformly. Given
that p avoids zero, 2p+1 avoids zero in (ℓ−2)/(ℓ−1) of these
choices. Conditioning instead on all 13 positions avoiding
zero gives the same answer through 13. For ℓ > 13 the line
forbids 13 different residues. The residue making 2p+1 vanish
is already forbidden exactly when ℓ divides 2rD−1 for a row
r from −6 through 6. This gives the [21 earlier exclusions](#what-transfers-to-a-possible-divisor).
Therefore the relative fraction, at each ℓ > 13, is

\[
\begin{cases}
(\ell-1)/(\ell-2) &\text{for the 21 primes},\\
1-12/((\ell-13)(\ell-2)) &\text{otherwise}.
\end{cases}
\]

For a finite set of primes the product is exact by the Chinese
remainder theorem. We can fix p modulo 4 independently. The
[replay](prime_thirteen_wheel.py) used directed integer rounding
through M = 360,361, verified the exceptional list by independent
factorizations and counted every residue for primes below 1,000.
All remaining factors are at most one. Their product is at least
one minus the sum of their deficits, hence at least 1−12/(M−13)
by comparison with the integral of 12/(x−13)².

### What remains at later steps

Fix **any** prime exponent p in the prize-sized portion of the
saved grid. Apply the same 21-prime wheel to Q = 2kp+1 at each k,
and require Q ≡ ±1 mod 8. For each ℓ the wheel removes exactly
one residue of k, since 2p is invertible. Modulo 4 there are two
permitted k. Thus over a complete period the fraction passing
is exactly \(\tfrac12\prod_\ell(1-1/\ell)\), about 38.6450%,
for every p. A line can change which positions pass.

For two exponents in the same class modulo 4 take any common
interval of L consecutive k. Inclusion and exclusion has the
same empty term. For a nonempty subset with product b, each
exponent uses two residue classes modulo 4b. The counts differ
by at most two, since counts for any two classes differ by at
most one. Consequently the whole discrepancy is at most
\(M_0=2(2^{21}-1)\). Summation by parts bounds the absolute
difference of the two sums of 1/k over passes from K through
any common endpoint by \(M_0/K\). At K = 2⁵⁴ this is less
than 2.33 × 10⁻¹⁰. Every possible divisor above 2⁸⁴ in the
saved grid has k ≥ K. Compare the same k interval in both
cases, since the exact threshold in k depends on p.

For L = 2⁵⁴ the fraction of k passing can differ by **less
than 4.60 × 10⁻¹¹**. To reproduce the stronger bound, let eⱼ
sum 1/b over all j-element subsets. Sandwich the two counts by
the adjacent Bonferroni sums through j−1 and j. Paired terms
differ by at most two and the unmatched jth sum is at most
\(L e_j/2+2\binom{21}{j}\). Minimize
\(2\sum_{i=1}^j\binom{21}{i}+L e_j/2\) and the complete
bound. At j = 8 the integer discrepancy is at most 828,332.
The bound on the fraction decreases with L, so it also holds
on every common interval at least this long. To compare after
both cutoffs, start at the larger of the two values of
\(\lceil 2^{83}/p\rceil\) and double that starting index.

This is a bound on the count of **possible** divisor positions
after a fixed small wheel. A true divisor still needs the order
condition, which can depend on the surviving positions.
The [matched experiment](#matched-screen-results) addresses
actual early divisors. The [replay](prime_thirteen_wheel.py)
checked 30 complete small-wheel periods and 20 short intervals
with all 21 primes, using direct gcd counts and a progression
sieve. Run `run13 prime_thirteen_wheel.py` in the
[pinned environment](prime_thirteen_survival.md#reproduction).
It used 0.27 CPU seconds and 33,341,440 bytes peak resident
memory on a single low-priority M4 thread. Large k inputs only
exercise small congruences.

## Which exponent would we try first?

### Retrospective protocol before reranking · December 23, 2026

The earlier top quarter included eight of the 21 historical
Mersenne discoveries. To test the actual order of work, reuse
the 21 panels and first remove cheap known composites. Each
panel is intentionally located at a reported discovery p, so
the question is how soon we would reach p given its neighborhood.
This design cannot estimate a discovery rate in an unknown block.

* Keep all prime x congruent to p modulo four in the same
  aligned block of width 8,192. Use the same 21 reports above
  360,372. Reject a candidate when 2kx+1 divides 2^x−1 for
  any k from 1 through 4,096. Keep unresolved controls in the
  ranking. Test the user's example separately for neighbor scores
  only, without a new screen.
* Primary ranking is decreasing count of primes at x±jD, j = 1
  through 6, D = 30,030. Compare with random order after the
  same screen and random order among survivors through k = 8,192.
  As a spacing control, double D. It has the same distinct prime
  factors. Also compare by the original score minus the doubled
  score. The six common sites cancel, leaving offsets ±1, ±3,
  ±5 versus ±8, ±10, ±12 in units of D.
* Measure the sum of 1-based positions of the reported discoveries,
  averaging all tie orders. Compute its lower tail by exact integer
  convolution of the doubled midranks under uniform independent
  report locations within the screened panels. For the original
  versus doubled spacing use the paired difference of the two
  midranks at each location. Report the number of discoveries
  tied for or alone in first, expected first picks and top-quarter
  hits with ties averaged. Check site overlap and repeat with the
  first panel retained per connected group for any overlapping
  comparisons. Check all scores and screens independently.
* Require at least 5% fewer positions than uniform, lower tail
  below .025 and better positions than both the deeper screen
  and doubled spacing to justify further study. Secondary
  rankings are descriptive. These positions count slots with
  equal weights. Search coverage, the choice of panels and the
  reuse of the reports limit interpretation. Even a pass would
  need fresh confirmation and a separate timing comparison.

### First-pick results

The screen took 5,345 prime exponents down to 3,646. Extending
it to k = 8,192 removed another 100. Here a position includes
the discovery itself. The first two columns use random ordering
within each tie. The last column is the chance of a position
sum this small or smaller under the uniform report model.

| Order after the first screen | Position sum | Top-quarter hits | Reports at maximum score | Lower tail |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 1,833.5 | 5.21 | All tied | |
| D = 30,030 | 1,456 | 8.17 | 0 | .04758 |
| 2D = 60,060 | 1,428.5 | 7.81 | 0 | .03641 |
| Original score less doubled score | 1,966.5 | 3.75 | 0 | .72079 |
| Uniform after the deeper screen | 1,783.5 | 5.36 | All survivors tied | |

The original spacing reduced the position sum by 20.59% on
these reports. It missed the .025 threshold and took 27.5
more slots than double spacing (paired lower tail .54724).
The closest any discovery got was second in its block even
with favorable ties. With random tie order the best mean rank
was eighth. None of the three neighbor rankings put a report
first. Uniform ranking expects only 0.122 first picks in total.
Zero alone is weak evidence.

The doubled spacing introduces a shared set of queried locations
for 859,433 and 1,398,269. Keeping the earlier panel gives
1,274 slots for the original spacing and 1,278.5 for double
spacing versus 1,732 uniform. Their tails are .01778 and .01863
and the paired tail is .49368. The original spacing alone had
no overlap, so the 21-panel result is primary.

The unscreened example 334,424,399 ranks 105.5 out of 211 with
three neighbors at D, 56.5 with four at 2D, and 159 by the
difference. These rankings give no primality decision.

### Follow-up protocol after the position results

Check transfer to the eight reports with over ten million
digits. Keep the same screened pools, score and midranks.
Compare D and 2D with every mD for 1 ≤ m ≤ 128 for which all
prime factors of m are at most 13. All these steps have the
same set of prime divisors and fit below the smallest of the
eight centers even at the most negative offset. Count how
many spacings do as well or better. The spacings share sites
and the reports were already used, so this is descriptive.

For a concrete prediction use the 1,537 exponents from the
[earlier matched screen](#matched-screen-results) after its
elementary exclusion. Count neighbors at D, using the same
rule irrespective of the step of the perfect line each came
from. Break ties in favor of smaller exponents. Report the
top pick, the first still unresolved through k = 4,096, and
the fraction of the highest quarter passing compared with
the whole pool. Replay only those published screen depths.
These data were already inspected as a group. The example
illustrates the rule and gives no fresh confirmation.

### The eight largest reports

The eight panels contained 1,322 screened exponents. Of the
73 spacings, three including D placed the reports at least as
early as D. The original spacing used 410.5 positions versus
665 under uniform ordering, 38.27% fewer. Double spacing
used 517, with 12 spacings doing at least as well. The
uniform-label tails are .02696 and .13523 respectively.
The spacing counts share 374 distinct offsets across the 73
rules. These eight reports are a subset of the 21, so the
38.27% is a retrospective result with no independent replication.

### Prize-sized picks

Rank the 1,537 distinct exponents by prime neighbors at spacing
30,030. Every exponent is already on a complete 13-prime line
at some spacing. Each top scorer has eight of twelve neighbors
prime at the fixed spacing. All three passed the earlier screen.
The first 384 selections produced 283 passes (73.70%) against
283.07 expected from 1,133 passes overall (73.72%).

After recording the first pick, consult the public PrimeNet
status for that exponent, the two tied scores and the original
grid example. Status retrieved December 23, 2026. The last
column links to the public records, which may change.

| Exponent p | Digits of 2^p − 1 | Prime neighbors | PrimeNet status |
| ---: | ---: | ---: | --- |
| 332,292,043 | 100,029,873 | 8 | [Composite, divisor 813,103,343,787,023](https://www.mersenne.org/M332292043) |
| 382,516,889 | 115,149,058 | 8 | [Clear below 2⁷⁶, primality untested](https://www.mersenne.org/M382516889) |
| 397,502,563 | 119,660,195 | 8 | [Clear below 2⁷⁶, primality untested](https://www.mersenne.org/M397502563) |
| 334,424,399 | 100,671,776 | 3 | [Composite, divisor 17,055,644,349,001](https://www.mersenne.org/M334424399) |

The first pick is row six of the progression starting at
213,973,843 with step 23,663,640. The eight prime neighbors
at the fixed spacing occupy rows −6 through −1, +2 and +5.
The divisor has the form q = 2kp+1 for k = 1,223,477.
For the user's example k = 25,500. A check through 25,000
cannot reach this divisor. In both cases Python and FLINT
give 2^p ≡ 1 modulo q and 1 < q < 2^p−1. Replacing q by q+2
breaks both congruences. These computations prove compositeness
independently of the database status.

For the unresolved pair, the [existing TF model](mersenne.py)
at b = 76 gives approximately one in 2.94 million and one
in 3.06 million respectively before any credit for other
screens. These are heuristic rates for generic screened
exponents. The comparison provides no basis for increasing
either rate because of the 13-prime pattern.

### Reproduce the nominations

Use the [pinned environment](prime_thirteen_survival.md#reproduction).

~~~sh
run13 prime_thirteen_nomination.py
run13 prime_thirteen_nomination_check.py
run13 prime_thirteen_nomination_scale.py
~~~

The [first program](prime_thirteen_nomination.py) uses a
segmented sieve, GMP powers for kx ≡ 0 or 3 modulo four
and exact integer polynomial convolution for rank tails.
The [independent program](prime_thirteen_nomination_check.py)
uses FLINT primality decisions, strikes k when 2kx+1 has
a small prime divisor, then uses Python modular powers.
Every tested divisor lies below (2x+1)². The order of 2
modulo any prime divisor of 2^x−1 is the prime x, so each
prime divisor is at least 2x+1. This justifies both screens.

The two implementations agreed on all reported position
sums, first-pick expectations and the digest of the 5,345
ordered ASCII rows p,x,s1,s2,pass4096,pass8192 with decimal
integer fields, commas, and a final newline on each row.
SHA-256 `9621372b913196ca91b1ff0a64a3bc9ee3409c5a7120a139f029a05fff4f114c`.
The [follow-up](prime_thirteen_nomination_scale.py) checks all
scale marks by sieve and FLINT, reproduces the published
matched-screen witness digest and verifies the PrimeNet
divisors offline. The open statuses are snapshots.

| One low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| First program | 4.59 | 4.71 | 105,791,488 |
| Independent replay | 8.27 | 8.54 | 88,719,360 |
| Follow-up with witness replay | 4.90 | 5.20 | 99,762,176 |

The earlier scale run took 4.64 CPU seconds before including
the public witnesses. A preliminary witness check hit the
seven-base checker's size limit. The final code uses FLINT
for primality of q. The modular remainder alone establishes
divisibility. All runs used local CPU, with no full-size
primality computation.
