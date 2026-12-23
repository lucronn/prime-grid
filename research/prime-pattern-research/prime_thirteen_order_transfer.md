# Can the thirteen rows predict which prime Q divides the Mersenne number?

**Ordinary screening beat every fixed ranking of the twelve
neighboring pixels at a quarter of the candidates.** Even
allowing the ranking to see all outcomes, its upper bound
was 621,443.53 expected passes through k = 128. Checking for
actual divisors through k = 64 first gave 624,708.37. Two
implementations agreed on all 118 group certificates.
The comparison concerns early survival on the evaluation set.
The number of Mersenne primes in those sets remains unknown.
[Ranking bound](#even-a-ranking-chosen-with-the-answers-has-a-ceiling)
· [Budget range](#how-wide-is-the-negative-result)
· [Actual order test](#exact-arithmetic-on-the-archived-exponents)

## Protocol before counting the prime Q and their orders · December 23, 2026

The [CRT calculation](prime_thirteen_mask_bound.md) stopped
at possible divisors free of small primes. Here require
\(Q=2kp+1\) to be prime with \(Q\equiv\pm1\bmod8\), and
test the actual equality \(2^p\equiv1\bmod Q\).
There are two ways a feature could lower the frequency of
divisors. It could reduce the number of eligible primes Q
or reduce the chance that 2 has order p at such a prime.

* Reuse the [verified streams](prime_thirteen_coverage.md#reproduction)
  of 5,107,068 prime exponents from 333 million to below 450
  million passing through k = 32. Include **every** eligible
  Q for k from 33 through 128, even after the first hit.
  Count first hits separately and match them to the archive.
  For later hits on already proved composites use no larger k.
  Verify Q using the known factor p of Q−1 and independently
  by a sieve of arithmetic progressions. Independently verify
  all positive order decisions and sample negative decisions.
* For fixed k the proposed conditional rate is 1/k. Prove
  the density among eligible primes Q for fixed residue tests.
  Check the scope for prime p and actual neighbor primality.
  Compare hits to the sum of 1/k across eligible Q, overall,
  by k, and for 33–64 and 65–128. As a control, compare the
  same prediction when stopping at the first factor.
* Freeze training at [333,390) million. Omit the intervening
  million before evaluation at [391,450) million. The gap is
  larger than the combined neighborhood radii. Archive first
  hits have been used before. Treat this as a retrospective
  mechanism test. Keep prior reserved outcomes sealed.
* Use all 4,096 twelve-pixel masks on the line at step
  30,030. The primary predictor learns a low rate of actual
  hits per expected hit, using **only** the mask and p modulo
  four at inference. Within each training million, p modulo
  four and k, let r be the observed fraction of eligible Q
  that divide. For a mask pool its hits H and matched expected
  hits E, summing these r over its eligible Q. Rank smaller
  (H+8)/(E+8) first. This shrinks sparse masks toward one.
  The second predictor ranks by more lit pixels. Hold p
  modulo four fixed within each evaluation million. Allocate a
  quarter of the exponents in each group with uniform ties.
* Primary measure is the ratio of selected actual hits to
  matched expected hits, using the evaluation group's own
  rates by k as a reference. Record separately the change in
  matched exposure versus random and total pass yield through
  128. Compare yield to random selection at the same quotas
  and direct screening through 64. A low hit rate conditional
  on eligible Q can help only if there is a net saving too.
  Include a negative control training on shuffled masks within
  each training stratum, PCG64 seed 20261223171. Also compare
  the two fixed k ranges separately.
* Estimate uncertainty by resampling consecutive blocks of
  three whole evaluation millions with replacement, keeping
  the last two together. Use 19,999 draws with PCG64 seed
  20261223172 and central 97.5% intervals for the two planned
  grid rules. Keep all k and both residue classes together.
  Require a hit ratio at most 0.95, upper endpoint below one,
  fewer hits in both bands relative to matched expectations
  and higher net pass yield than direct screening before
  spending resources on a new confirmation set. No evidence
  from this early screen alone earns a prime probability or
  timing upgrade.
* Use single-thread low-priority host runs with existing small
  factor data. No GPU, Colab or new full-size prime tests.

## Follow-up protocol after the transfer results

The single shuffled training table scored slightly better
than the trained ranking. Check whether an arbitrary ordering
of the 4,096 masks can also do this. Draw 4,095 random
permutations of these masks for each residue with a common
order across evaluation millions within a residue. Seed the
generator with 20261223173. Count rankings reaching the
trained and shuffled **pass yields** and reaching the direct
baseline. This is a sensitivity check with random priorities.
It does not simulate retraining or determine a p-value for the
learned rule.

Also try to bound the pass yield of **every fixed score of
the twelve pixels and p modulo four** with the same quotas
and uniform cutoff ties, even if the score sees the outcomes.
The sets above the cutoff are nested across millions. Take
the smallest inclusion vector and relax it to any fractional
quarter in its own million. Minimize all millions' combined
failure count on this fractional choice, and allow the most
favorable million as the source of the smallest vector.
Compare the resulting upper bound on passes with direct
screening through 64. Use integer or exact rational arithmetic
and a dual certificate. Test nesting and the bound on
exhaustive small cases. Verify the full bound by a second
implementation. Use the existing evaluation panel only.

## Which part of the 1/k rule is a theorem?

Fix any positive integer k, write \(n=2k\), and consider
primes \(Q\equiv1\pmod n\) with \(Q\equiv\pm1\pmod8\).
Put \(u=(Q-1)/n\), without imposing primality on u.
Let m be any fixed multiple of n and 8. In **every** compatible
reduced residue class of Q modulo m, the relative natural
density of primes satisfying \(2^u\equiv1\pmod Q\) is
\(1/k\). More generally, the order of \(2^u\bmod Q\) has
relative density \(\varphi(d)/k\) at every divisor d of k.

This includes every nonempty union of compatible reduced classes.
Any fixed set of congruence restrictions modulo b on u and
its translated rows can be expressed by taking m divisible by
nb and 8. A class that forces a factor of Q contributes at
most one prime. For odd u, k congruent to 2 modulo 4 is
impossible. Odd k requires \(u\equiv-k\bmod4\), while multiples
of four allow either odd u class.

### Proof

Take the positive real \(\alpha=2^{1/n}\), a primitive n-th
root of unity \(\zeta\) and \(L=\mathbb Q(\zeta,\alpha)\).
The Galois group acts on the roots \(\zeta^i\alpha\) by
\(i\mapsto ai+b\), where a is a unit modulo n. Since
\(X^n-2\) is Eisenstein at 2, some automorphism \(\sigma\)
has \(b=1\). Complex conjugation J acts as \(i\mapsto-i\).
Thus \(J\sigma J^{-1}\sigma^{-1}\) acts as translation by
−2. This generates all k even translations.

The field \(E=\mathbb Q(\zeta,\sqrt{2})\) is abelian over
the rationals. Its fixing group lies in the even translations,
since an element fixing \(\zeta\) is a translation and
\(\alpha^k=\sqrt{2}\) forces the translation to be even.
Every commutator fixes E. Therefore the commutator subgroup
is exactly the group of even translations, \([L:E]=k\),
and E is the maximal abelian subfield.

Let \(C=\mathbb Q(\zeta_m)\). Then \(L\cap C=E\) because
C contains E and C is abelian. The automorphism on C
specified by the chosen Q class fixes E. There are k lifts
to LC, with restrictions to L the translations \(2j\)
for \(j=0,\ldots,k-1\). Away from ramified primes, reduction
of the Frobenius action on \(\alpha\) at a prime above Q gives

\[
 2^u=\alpha^{Q-1}\equiv\zeta^{2j}.
\]

The right side has exact order \(k/\gcd(k,j)\). Conjugation
preserves this order and the restriction to C. Chebotarev's
density theorem therefore gives \(\varphi(d)\) of the k lifts
for order d, and exactly one lift for order 1. This use of
Chebotarev counts elements in conjugacy-stable sets. It does
not assume individual noncentral elements are conjugacy classes.

### Where the theorem stops

When u is prime, \(2^u\equiv1\pmod Q\) implies that 2 has
order u, since it cannot have order 1. But imposing primality
on u selects a density-zero subset of these Q. To see this,
sieve just one shifted value \(u+h\) by any finite collection
of primes \(\ell\nmid mn(nh-1)\). Each \(\ell\) excludes
one of the \(\ell-1\) reduced classes of Q through
\(Q\equiv1-nh\bmod\ell\). The finitely many cases
\(u+h=\ell\) disappear in the density. The density upper
bound \(\prod_\ell(1-1/(\ell-1))\) tends to zero as the
collection grows. This applies even with h = 0.

Thus the fixed-class theorem addresses local congruence
information exactly. It supplies no relative estimate on
prime u, on prime neighbors, after previous factor testing,
or with k or the filters growing with Q. In the following
finite experiment \(u=p\) is prime. The rule 1/k is a
prediction to check.

## Exact arithmetic on the archived exponents

For each of the 5,107,068 exponents, 48 of the 96 k values
meet the mod-eight condition. The [enumerator](prime_thirteen_order_transfer.cpp)
first rules out Q with a small divisor. It computes
\(y=2^p\bmod Q\) and checks \(y^k=1\bmod Q\) at 58,199,894
remaining pairs. This is necessary for prime Q by Euler's
criterion and the mod-eight screen.

In this range \(Q<(2p+1)^2\). If Q is composite, then
\(p\nmid\varphi(Q)\). Indeed \(p\nmid Q\), and a prime
divisor \(r\equiv1\bmod p\) would satisfy \(r\ge2p+1\).
The complementary factor would be odd, greater than one
and also 1 modulo p, hence at least \(2p+1\). This contradicts
the size bound. Consequently a composite Q satisfying
\(2^{pk}=1\bmod Q\) must satisfy \(2^k=1\bmod Q\), because
the order divides both pk and \(\varphi(Q)\). The enumerator
checks this exception by reducing \(2^k-1\) exactly and
uses trial division if necessary. Zero exceptions occurred.
The test \(y=1\) then identifies the actual hits.

The [independent checker](prime_thirteen_order_check.cpp)
sieved each progression \(Q=2k(p_0+4i)+1\) through its
square root. All eligibility bits agreed. It recomputed
every positive modular power and 18,994 sampled negatives
by right-to-left squaring with ordinary division. The first
hit in each row agreed with the earlier archive.

| k | Eligible prime Q | Actual hits | Sum of 1/k | Observed / predicted |
| --- | ---: | ---: | ---: | ---: |
| 33–64 | 6,917,056 | 147,495 | 147,721.68 | 0.998466 |
| 65–128 | 12,773,057 | 137,144 | 137,090.40 | 1.000391 |
| All | 19,690,113 | 284,639 | 284,812.08 | 0.999392 |
| 33–64 to first hit | 6,819,847 | 145,702 | 145,889.14 | 0.998717 |
| 65–128 to first hit | 12,242,903 | 131,672 | 131,606.56 | 1.000497 |
| All to first hit | 19,062,750 | 277,374 | 277,495.70 | 0.999561 |

The total fell 0.0608% below the 1/k prediction. There were
7,265 hits beyond first hits. For the 72 k with opportunities,
the largest absolute deviation divided by the nominal
binomial standard deviation was 2.41 at k = 48. This is
descriptive. The same exponent contributes to multiple k.

## Does the pattern improve on those rates?

The [analysis](prime_thirteen_order_transfer.py) trained on
2,497,091 exponents, omitted 43,342 between panels and
evaluated 2,566,635. Within each evaluation million, residue
and k the empirical reference rate was the number of actual
hits divided by the number of prime Q opportunities. Applying
these rates to just the selected opportunities adjusts for
differences in exposure. The reference rates only score the
result. They never enter the trained scores at prediction time.

| Rule | Hits / matched expected | 97.5% block interval | k = 33–64 | k = 65–128 | Exposure / uniform |
| --- | ---: | ---: | ---: | ---: | ---: |
| Trained pattern | 0.993989 | 0.983848–1.003835 | 1.004935 | 0.982203 | 1.000512 |
| More lit pixels | 0.998836 | 0.992539–1.004531 | 1.004423 | 0.992787 | 1.000959 |
| Shuffled training | 0.990781 | 0.983487–0.997837 | 0.991377 | 0.990140 | 0.999836 |

The trained selection gave 35,420.01 actual hits against
35,634.22 matched expected hits. Both grid rules changed
direction between k ranges. Both intervals include one.
The shuffled control did better by this measure. These
intervals resample the evaluation blocks holding the
trained ranking fixed. They exclude training variation and
dependence crossing block boundaries.

Each ranking gets 641,658.75 slots in expectation with ties
and fractional budgets. Here a pass means that no divisor
was found by k = 128. Each failed exponent costs one slot
regardless of the number of hits. Direct selection first
checks through 64 and fills the slots uniformly from those
survivors within each group.

| Selection | Expected passes | Pass yield relative to uniform |
| --- | ---: | ---: |
| Uniform | 606,955.50 | 1.000000 |
| Trained pattern | 607,119.85 | 1.000271 |
| More lit pixels | 606,969.71 | 1.000023 |
| Shuffled training | 607,241.56 | 1.000471 |
| Direct through 64 | 624,708.37 | 1.029249 |

The trained rule gained about 164 passes over uniform and
trailed direct screening by about 17,589. Its pass ratio
to uniform had a 97.5% interval of 0.999695–1.000872.
Its ratio to direct was 0.971845 with interval
0.971145–0.972587. Neither rule qualifies for a new test.

## Even a ranking chosen with the answers has a ceiling

Fix a residue of p modulo four. Let \(n_{mi}\) be the number
of exponents of mask i in million m and \(d_{mi}\) the number
among them with a factor by 128. Write \(D_i=\sum_m d_{mi}\)
and \(B_m=\sum_i n_{mi}/4\). One score function of the
mask applies throughout these 59 millions. It can be chosen
with the answers in hand. The second residue gets its own
score.

Take the top quarter separately in each million. Define
\(x_{mi}\) as the inclusion probability of a row with mask
i under that million's cutoff and uniform tie fraction.
Extend that rule to masks absent in that million too.
The vectors are nested coordinate by coordinate. A higher
cutoff selects a subset of the lower cutoff's rows. At an
equal cutoff the smaller tie fraction selects no more of
any mask. There must be a million j with a smallest vector.

The expected number of failed slots is therefore at least

\[
 \sum_{m,i} d_{mi} x_{mi}
 \ \ge\ \sum_i D_i x_{ji}
 \ \ge\ \min_j \min_{0\le x_i\le1,\ \sum_i n_{ji}x_i=B_j}
               \sum_i D_i x_i.
\]

The last minimum allows the best fractional choice in one
million and ignores the cost of adding rows to meet the
other quotas. For a fixed j, fill by increasing
\(D_i/n_{ji}\) on positive sizes, taking a fractional last
class. Set zero-size choices to zero. For every price t,
the dual lower bound is

\[
 tB_j - \sum_i \max(0,t n_{ji}-D_i).
\]

At the price of the marginal class it equals the fractional
cost. The [Python checker](prime_thirteen_order_ceiling.py)
located the marginal class by partitioning and confirmed the
equality with exact integers and fractions. The [C++ check](prime_thirteen_order_ranks.cpp)
rebuilt the masks, sorted ratios by cross-multiplication and
also verified the dual equality in all 118 cases. In 10,192
small comparisons of all weak rankings of three classes
across 28 × 28 group pairs, the bound held throughout and
was attained 2,836 times.

| p modulo 4 | Minimizing million | Price | Lower bound on failures |
| --- | ---: | ---: | ---: |
| 1 | 392 | 41/16 | 658,043/64 |
| 3 | 411 | 221/86 | 3,417,055/344 |

Subtracting these two numbers from the total quota gives
an upper bound of **1,710,212,591/2,752 = 621,443.53 passes**
in expectation. Direct screening gave **624,708.37**.
Its lead over this ceiling is at least 3,264.84 expected
passes. The Python calculation used exact rational direct
counts. Rounding each of 118 direct contributions down to a
billionth in C++ still gives 624,708.372228591.

This result covers arbitrary nonlinear scores of the twelve
pixels and the residue under the specified quota rule. It
does not address changing the score by million, adding
features, or choosing a different budget. It compares yield
after screening at equal selection quotas. Direct selection
uses extra arithmetic through 64. The bound concerns this
finite set of early factor decisions. It says nothing
quantitative about the number of Mersenne primes in the
selected sets.

For a separate check on the shuffled result, 584 of 4,095
random mask orderings reached the trained rule's pass yield,
125 reached the shuffled rule's and zero reached direct
screening. The minimum, median and maximum were 606,403.52,
606,963.33 and 607,557.00. For reproducibility, the C++ run
used Apple libc++ and one mt19937_64 stream, resetting the
input to ascending masks and calling std::shuffle for each
residue, 1 then 3, on each draw. The exact bound requires
no random model.

## Reproduction and costs

Use [run13](prime_thirteen_survival.md#reproduction) and
a coverage directory containing records.bin and more.bin
with the [two pinned hashes](prime_thirteen_coverage.md#reproduction).
Set output to a fresh temporary directory. On little-endian
ARM64 the two derived files hold three little-endian uint32
words per screened exponent. Bit zero is k = 33.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 -fsanitize=undefined -fno-sanitize-recover=all prime_thirteen_order_transfer.cpp -o "$output/classify"
rtk proxy /usr/bin/time -l nice -n 19 "$output/classify" "$coverage" "$output/opportunities.bin" "$output/hits.bin"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 -fsanitize=undefined -fno-sanitize-recover=all prime_thirteen_order_check.cpp -o "$output/check"
rtk proxy /usr/bin/time -l nice -n 19 "$output/check" "$coverage" "$output/opportunities.bin" "$output/hits.bin"
run13 prime_thirteen_order_transfer.py "$coverage" "$output" --detail
run13 prime_thirteen_order_ceiling.py "$coverage"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 -fsanitize=undefined -fno-sanitize-recover=all prime_thirteen_order_ranks.cpp -o "$output/ranks"
rtk proxy /usr/bin/time -l nice -n 19 "$output/ranks" "$coverage"
~~~

The analysis checks the two new SHA-256 hashes and the earlier
pixel and coverage hashes. The optional detail flag prints
each k separately. The timing below used summary output.

| Low-priority M4 stage | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Enumerate prime Q and order | 9.45 | 9.53 | 13,008,896 |
| Independent sieve and powers | 3.96 | 3.98 | 36,405,248 |
| Training and transfer | 4.56 | 4.70 | 433,307,648 |
| Exact Python ceiling | 1.67 | 1.71 | 278,429,696 |
| Independent ceiling and random rankings | 0.72 | 0.74 | 40,763,392 |
| Three builds combined | 2.03 | 2.15 | 171,442,176 |

No GPU or Colab allocation, large primality run, or reserved
outcome. Retire fixed rankings of this line at this budget.
For a new predictor the next test should require information
outside the mask and measure incremental yield against the
known arithmetic screen. The search-cost model receives
zero credit from this experiment.

## Extension protocol after the quarter bound

Use the same fixed-score class. Vary the common fraction f
per group, keeping fractional expected budgets. Find the first
integer multiple of 1/10,000 where the certified pass ceiling
falls below direct screening through 64. Compare the adjacent
values with exact arithmetic and independently by sorting
ratios and accumulating costs. Prove whether that guarantee
persists to the largest fraction that can be filled entirely
by passes through 64 in every group. Also find the least k
from 32 through 64 whose direct pass yield beats the
quarter ceiling. At the small end, count masks that occur in
every evaluation million within a residue and have zero
observed failures across them all. This checks whether the
argument could extend to a single pick per group. All these
are retrospective limits on the early screen.
Also check whether the union of all masks with no observed
failures has at least one candidate in every group. Such a
union would give an explicit hindsight rule for small budgets.

## How wide is the negative result?

Replace \(B_j\) by \(f\sum_i n_{ji}\) in each fractional
problem above. Let the resulting minimum cost be \(L_j(f)\).
If \(0<f<g\), scaling an optimal g allocation by f/g gives
a feasible f allocation. Hence \(L_j(f)/f\le L_j(g)/g\).
Taking the minimum across j and adding the two residue
results preserves this monotonicity. Direct screening has
constant failures per unit f up to the smallest group
survival fraction through 64. In a group of N with S survivors
through 64 and T through 128, it expects \(fNT/S\) passes.

| Selection fraction | Pass ceiling | Direct through 64 | Direct minus ceiling |
| ---: | ---: | ---: | ---: |
| 16.16% | 403,814.2661 | 403,811.4918 | −2.7743 |
| 16.17% | 404,061.0083 | 404,061.3752 | +0.3668 |
| 25% | 621,443.5287 | 624,708.3722 | +3,264.8435 |

The exact Python bisection and independent C++ sweep agreed.
The first certified fraction on this grid is **16.17%**.
The proof covers every real fraction from there through
6,940/7,169 (about 96.81%), where the first direct group
runs out of eligible rows. The limiting group is the million
beginning at 414,000,000 with p congruent to 3 modulo four.
A negative entry in the last column leaves the comparison open.

At one quarter, checking only through **k = 57** already
gives 621,545.37 passes at the same subsequent endpoint
through 128, exceeding the ceiling by 101.84. Checking
through 56 gives 620,929.77. Thus 57 is the first depth
certified by this bound.

At very small budgets hindsight can be misleading. For
residues 1 and 3, respectively 878 and 877 observed masks
had no failures anywhere in evaluation. None individually
occurred in every million for that residue. But pooling all
such masks within each residue leaves **at least 106 and
132 candidates** per million, respectively. A rule built
from those evaluation outcomes could fill one slot per
group with perfect early survival. It needs the future
labels to define the favored masks. This limits what
shortlist replays can establish.

The extension reran the two ceiling checks. The Python run
took 2.20 CPU seconds and 2.37 elapsed with 282,968,064
peak resident bytes. The C++ build and run took 0.98 and
0.77 CPU seconds with peaks 178,569,216 and 41,123,840
bytes. These are additional to the initial quarter runs.
