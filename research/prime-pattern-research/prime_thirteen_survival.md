# Does a 13-row neighborhood predict a prime after screening?

**On the four new samples the ranking found 3,504 primes against
3,503.85 expected by chance.** A deeper screen found 4,335 in the
same 42,575 slots. The apparent 9.48% gain at 213 bits failed to
replicate. Both programs independently classified all 786,432 inputs
across six samples, including 20,802 proved primes.

[Measured results](#measured-results) ·
[One candidate](#one-candidate) ·
[The full search list](#the-full-search-list)

## Protocol before generating the labels · December 23, 2026

The [historical comparison](prime_thirteen_predict.md#center-test-results)
used incomplete information about search coverage. Use two new
populations with a decision for every input. Apply the same 12
offsets to the **number being tested**. Separately bound how much
an arbitrary function of divisibility in the neighboring cells
can learn about the center under a uniform residue model. This
includes selecting very few candidates from a large list.

* Form F = (2x)^L + 1. For L = 8 and 16 use respectively the
  first 131,072 primes x strictly above 49,000,000 and 92,000,000.
  A size check found last x of 51,322,423 and 94,407,283 and
  constant output lengths of 213 and 440 bits. Take 128 consecutive
  blocks of 1,024 x at each power. Their 13 sites are disjoint.
  Keep L = 32 and the reserved large discovery sets untouched.
* Remove every F divisible by a prime through 719. Among survivors
  score one point per F + 30,030r coprime to all primes through
  719, for r from −6 to +6 excluding zero. Take the highest scores
  using floor(block survivors / 4) slots per block. Compare with
  uniform order and the same order after screening F through 4,096.
  Leave any unfilled slots idle. Break ties and define uniform order
  by increasing PCG64 priority, NumPy Generator.random once per raw
  x in ascending order with seed 202612231810 + L. Freeze both
  powers' selections before labels. No training or refitting.
* Use the [known predecessor proof](gfn_core_rank.py) with the two
  prime divisors of 2x. A failed necessary congruence settles a
  composite. Require independent verification of both screens,
  all scores, all choices and all positive labels. Check costs of
  generation, direct screening, scoring, ranking, decisions and
  proof replay. Charge discarded labels separately as research.
* Primary endpoint is proved primes in the selected slots relative
  to the sum of the blockwise uniform means. Report hits, misses,
  recall and occupancy per power. Use 19,999 independent stratified
  hypergeometric shuffles and then 19,999 whole-block bootstrap
  samples using PCG64 seeded by 202612231820 + L. Require both
  powers to show at least 1.05× lift, one-sided shuffle p below
  .025 and a lower 95% bootstrap endpoint above one, at least the
  deeper screen's hits and lower CPU cost per prime than both
  comparisons. Retire this ranking on failure. A positive result
  would need fresh confirmation at greater lengths.
* For the theoretical check, allow the observer to know exactly
  which neighboring cells have a multiple of each prime above
  the common cut. Consider the complete residue period and bound
  the increase in conditional survival for a quarter, one among
  millions, and arbitrary records with the stated height bound.
  Test 12 shifts, the other 168 cells of the square and the full
  saved grid. Verify small periods by enumeration and prices by
  independent arithmetic. Keep any extrapolation conditional.
  Use low-priority single-thread CPU jobs and no cloud time.

### Frozen selections before labels

The [ranking-only pass](prime_thirteen_survival.py) found 42,850
and 80,019 survivors at 719. SHA-256 below covers sorted x values,
unsigned little-endian 64 bits each. No quota ran short.

| L | Policy | SHA-256 |
| ---: | --- | --- |
| 8 | Uniform | `67a987040127967f4a6de3c7a4f3a69ea59b4ca8e3e22ad8cac736913dee3cb4` |
| 8 | Neighbors | `4a865e5dedecac53cb604a60ae213bb81fd77cc1a1901d004afcf7ec8b5ff25d` |
| 8 | Deeper | `76dd289e5c8ad8a1604043bb50b40ad85c5860e549391668644129316c56b0ab` |
| 16 | Uniform | `c1097431b058f89bb083780e5e443218a1b34a57dcc9ba41e099ddf3e3cde54a` |
| 16 | Neighbors | `0ec16cb2369c997fa64ea3f0a7fae668bc5a5b19b746d0eafd0cc6c07003462d` |
| 16 | Deeper | `d954eb9fedcbf2940a81576d6667796086274c1b70973ddf58d8172941a07507` |

### Follow-up protocol after the 213-bit observation

At L = 8 the score found 958 against 875.07 expected, upper tail
.0005. At L = 16 it found 817 against 800.35, upper tail .24495.
The deeper comparison won both times. The scheduling decision
stands. Check the 213-bit association for replication using L = 8
on four new regions, spanning the two bit lengths on each side
of that result. Exclude the original samples from all follow-up
inference. Keep the same block size, count, offsets and score.

* Take the first 131,072 primes strictly above each of 40, 44, 52
  and 57 million. The last primes are respectively 42,298,687,
  46,308,419, 54,334,151 and 59,344,067. Bit lengths are 211, 212,
  214 and 215. Use priority seed 202612231830 plus bit length.
  Freeze the selections across all four before outcomes.
* Repeat the original 719 test with the 4,096 direct comparison.
  Then rerank only 4,096 survivors with the identical 719 score
  and priorities, with quarter quotas recomputed per block.
  Compare this with uniform and direct screening through 8,192.
  The two comparisons share rows. Require the pooled 512-block
  result at both cuts to reach 1.05× uniform yield, p below .025,
  and 95% lower endpoint above one to call the association
  replicated. Report each region separately too. Use the original
  shuffle and bootstrap counts, seeds 202612231840 plus the common
  cutoff. Recheck scores, decisions and proved labels independently.
  The original price and direct comparison requirements still
  apply to scheduling.

The four populations supplied 42,676, 42,760, 42,836 and 42,772
survivors through 719 in the ranking-only pass. The SHA-256 of
the 24 selection digests concatenated as binary, ordered by bit
length, then cutoff, then uniform / neighbors / deeper, is
`25404c683947cce9feede5a77618127155f52184ed6e7463a44c51724f27d52f`.

## Measured results

The uniform mean uses each block's actual prime count times the
fraction tested. The uniform column is one random order. Deeper
means extending the central screen from 719 to 4,096 or from 4,096
to 8,192 and then taking rows in the same random order. Each policy
filled all its slots. The last four rows revisit the same four
regions with the second cutoff.

| Bits | Cut | Pool | Proved primes | Slots | Uniform mean | Uniform | Neighbors | Deeper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 213 | 719 | 42,850 | 3,516 | 10,666 | 875.07 | 896 | 958 | 1,126 |
| 440 | 719 | 80,019 | 3,209 | 19,958 | 800.35 | 804 | 817 | 987 |
| 211 | 719 | 42,676 | 3,459 | 10,618 | 860.60 | 856 | 867 | 1,072 |
| 212 | 719 | 42,760 | 3,577 | 10,642 | 890.30 | 906 | 883 | 1,117 |
| 214 | 719 | 42,836 | 3,564 | 10,667 | 887.44 | 886 | 916 | 1,083 |
| 215 | 719 | 42,772 | 3,477 | 10,648 | 865.51 | 850 | 838 | 1,063 |
| 211 | 4,096 | 34,512 | 3,459 | 8,584 | 860.36 | 860 | 867 | 922 |
| 212 | 4,096 | 34,713 | 3,577 | 8,628 | 889.11 | 907 | 877 | 983 |
| 214 | 4,096 | 34,740 | 3,564 | 8,639 | 886.37 | 869 | 907 | 946 |
| 215 | 4,096 | 34,656 | 3,477 | 8,611 | 863.98 | 861 | 834 | 934 |

| Sample | Cut | Neighbors / uniform mean | 95% block interval | Shuffle tail | Recall | Primes missed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 213 bits | 719 | 1.09477 | 1.04784–1.14273 | .00050 | 27.25% | 2,558 |
| 440 bits | 719 | 1.02080 | .97144–1.07001 | .24495 | 25.46% | 2,392 |
| Four fresh regions | 719 | 1.00004 | .97348–1.02724 | .50570 | 24.89% | 10,573 |
| Same four regions | 4,096 | .99577 | .96876–1.02293 | .61925 | 24.76% | 10,592 |

At the deeper starting cut the four fresh regions gave 3,485
against 3,499.82 expected. Extending again found 3,785 in the same
34,462 slots. Every block had at least one selected prime in each
arm except one 440-bit block under uniform selection. No comparison
passed the scheduling criteria. Retire this score for output
neighbors. The experiment tests generalized Fermat numbers with
twice-prime bases. The [historical exponent test](prime_thirteen_predict.md#center-test-results)
asks a different question about Mersenne exponents.

### Proofs and checks

For every raw input the two screens agree. On remaining N = (2x)^L+1,
3 is a quadratic nonresidue if N is prime because N ≡ 5 modulo 12.
The [first implementation](prime_thirteen_survival.py) rejects a
failed Euler congruence and proves the full predecessor order
conditions for 2 and x on every pass, replaying each witness with
Python integer powers. The [independent implementation](prime_thirteen_survival_check.py)
uses next-prime enumeration checked by FLINT, direct gcds against
prime products and a separate proof using x alone. If a^(N−1) ≡ 1
and gcd(a^((N−1)/x)−1,N) = 1, then every prime divisor of N is 1
modulo x^L, which exceeds √N here. This certifies primality.

All input, score, screen, positive and selection hashes agreed.
For the follow-up, the SHA-256 of the 52 concatenated binary
digests is `045d82f117ab1561cd150ec0ce68da78c0ad17994eb037a6b13479b268c44c29`.
In increasing bit length use raw x, then score, common, deeper,
uniform, neighbors and direct for each cutoff in order. Each
score takes one byte per eligible row in ascending x order.

### Costs

One low-priority M4 thread. Figures below include generation,
screening, ordering, selected decisions and certificate replay.
Prices for the deeper starting cut include screening through
4,096. The last column counts research-only label costs outside
the ranked selections. These small-number CPU measurements
cannot price a full prize test.

| Sample | Cut | CPU ms per proved prime, uniform / neighbors / deeper | Ranked setup / decisions / replay ms | Remaining labels ms |
| --- | ---: | ---: | ---: | ---: |
| 213 bits | 719 | .1980 / .2047 / .1820 | 46.65 / 86.30 / 63.18 | 425.60 |
| 440 bits | 719 | 1.0409 / 1.0591 / .9272 | 46.55 / 552.02 / 266.70 | 2,441.20 |
| Fresh | 719 | .1808 / .1971 / .1690 | 152.59 / 325.46 / 212.60 | 1,621.93 |
| Fresh | 4,096 | .1754 / .1912 / .1774 | 186.95 / 267.95 / 211.43 | 1,680.60 |

Final primary and follow-up runs took 5.79 and 5.25 CPU seconds.
Independent checks added 5.42 and 4.99. Peak resident memory across
these four runs was 149,618,688 bytes. Initial freezes and the
first implementation run before extending to four more regions
added 9.06 CPU seconds with peak 178,454,528 bytes. No GPU.

## One candidate

Consider F = B^L + 1 at L = 2²¹. At every prime q beyond a
common cutoff let B have independent uniform residues across
q. This is exact over a complete joint period for any finite
collection. We can also restrict each residue to units, or to
units of prescribed quadratic sign. A physical inventory can
have a different distribution. Assume the earlier information
is fixed or independent of these later residues.

**A denser neighborhood cannot improve the chance of center
survival in this model.** At each q with q dividing F, redraw
its residue from the center-safe law. Leave every other residue
alone. The new sample has exactly the distribution conditional
on F passing the screen. Every shifted cell F+r with q not
dividing r was clear at a changed q. Redrawing can only remove
clear cells. Hence every increasing event in the neighborhood
survival indicators is at most as likely after conditioning.
This includes taking the densest line over a fixed collection
of slopes or the maximum count over all bands. If a shift is
zero modulo a queried q it tests the center directly and falls
outside this comparison.

For the actual score above every neighbor observation uses
only primes through 719. Once F has passed that cutoff, its
survival at any disjoint later set of primes is exactly
independent of the score over complete periods. This identity
does not determine the distribution over short intervals of
prime parameters x.

### Arbitrary rankings and adaptive queries

Give a ranking every hit indicator q dividing F+r at up to m
distinct noncentral residues per q. The query order may depend on
previous replies. Only q = 1 + 2Lk can strike the center because
B must have order 2L. At such q write α for center strike probability
and β for the chance of any shifted hit. Each occupied nonzero
power value has L roots, all with the same quadratic sign.
Consequently α ≤ 1/(dk), β ≤ min(m/(dk),1−α), with d = 2 for
uniform residues or units and d = 1 for fixed sign. A zero
power value also respects these caps.

For fixed probes the likelihood ratio Z of observations under
center survival versus their ordinary law is 1/(1−α) on a hit
and (1−α−β)/((1−α)(1−β)) otherwise. If the latter event has
zero probability omit it. For adaptive probes use an oracle
with β set to the stated upper cap. At each q take a fresh
uniform U in [0,1). Center survival is U < 1−α. Reveal U when
U < β and a blank otherwise. Along the local no-hit path,
allocate adjacent intervals starting at zero to each newly
queried residue, of length its exact probability. A hit fixes
F modulo q and all later answers there. Repeated tests need no
extra length. For any fixed decision-tree leaf, the per-q
interval constraints have the correct probabilities both before
and after conditioning, even when queries interleave. The oracle
therefore supplies every requested transcript by postprocessing.

Under the ordinary law, E Z = 1 and

    Var(Z) = α²β / ((1−α)²(1−β)).

Across primes the oracle ratios multiply. For k ≥ J, take
b = 1/(dJ−1), u = m/(d(J−1)) < 1. Each Z−1 ≤ b. Summing
the variance bounds and integrating the decreasing function
m / (d³ x³ (1−m/(dx))) from J−1 to infinity gives

    Σ Var(Z) / b² ≤ A = d J² (−u − log(1−u)) / m.

Here the factor (1−1/(dJ))^−2 cancels with the corresponding
part of b². For any event of probability f, Hölder's inequality
at t = s/b ≥ 1 bounds the conditional mean of the product by
its t-norm times f^(−1/t). Apply log Z ≤ Z−1 and the exponential
moment inequality for a centered variable bounded above by b.
The latter follows by bounding (exp(tx)−1−tx)/x² at x = b
using its integral remainder. The resulting upper bound on the
log of the survival multiplier is

    b [log(1/f) + A (exp(s)−1−s)] / s.

Take J = 2^(cut−22) except at the 42-bit full grid, where
J = 2²⁹/d. For the skipped initial segment allow perfect direct
information at each q. Charge 1/(dk−1) in log units per possible
prime. The [checker](prime_thirteen_survival_bound.py) sieves only
the public progression positions by odd primes through 65,536.
It charges each survivor in a bucket of 1,024 at its left
endpoint, rounding upward to units of 2^−64. For d = 2 and 1
the respective counts are 27,173,493 and 54,371,646, with sums
5,213,974,095,319,780,974 and 11,723,538,904,667,408,630 units.
No candidate outcomes enter this computation.

Upper excess above a 1× multiplier for f ≥ 1/3,603,715, rounded up.
The last column applies to fixed sign at f ≥ 1/4.

| Cut in bits | Shifts | Uniform | Fixed sign | Fixed sign, quarter |
| ---: | ---: | ---: | ---: | ---: |
| 42 | 12 | .000006568 | .000017047 | .000004310 |
| 42 | 168 | .000019242 | .000052625 | .000014990 |
| 42 | 536,838,144 | .32730 | .88936 | .88844 |
| 82 | 12 | 5.974×10⁻¹⁸ | 1.551×10⁻¹⁷ | 3.920×10⁻¹⁸ |
| 82 | 168 | 1.750×10⁻¹⁷ | 4.786×10⁻¹⁷ | 1.364×10⁻¹⁷ |
| 82 | 536,838,144 | 2.761×10⁻¹⁴ | 7.810×10⁻¹⁴ | 2.367×10⁻¹⁴ |

For a fixed set of m positive neighboring values below 2^335544320,
at most m floor(335544320/82) distinct primes above 2^82 can
hit any of them. A complete divisibility record satisfying this
limit has log multiplier at most that count divided by d·2⁶⁰−1,
since a blank has ratio at most one. At fixed sign the excess
is below 4.260×10⁻¹¹, 5.963×10⁻¹⁰ and .001908 respectively.
This pointwise statement concerns likelihoods under the original
model evaluated at height-compatible records. It does not condition
the underlying law on an extra size constraint.

The exact check on 221 residues at L = 2, q = 13 and 17 with
shifts −1, 1, 2, 3 found 168 increasing Boolean functions among
65,536 tables. All 168 passed, 150 strictly. Full transcript
total variation was 172/2431 and chi squared was 461/16335.
An interleaved adaptive test gave chi squared 198082/18866925,
below the oracle bound. The calculation used 1.45 CPU seconds
and 43,499,520 peak resident bytes.

## The full search list

**With enough candidates, even free access to every neighboring
cell in the saved grid leaves the modeled 50% threshold at
1,568,194 tests.** This is a conditional result about observations
of divisibility of shifted **outputs** Fᵢ + r. It allows the
predictor to use the other candidates' neighborhoods too.
Shifting a base or a Mersenne exponent is a different experiment.

### Assumptions and statement

Use the [search inventory](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
and its model for untested primes. Fix any sublist after the
planned 82.6875-bit screen. Its size is bounded above by the
42-bit count N = 3,603,715. The rows are Fᵢ = (dᵢ Sᵢ)ᴸ + 1 with
L = 2²¹. Each Sᵢ is a product of five distinct primes from the
58 available, and dᵢ is one of the 61 even integers from 458 to
638 coprime to three. Each (dᵢ, Sᵢ) occurs at most once.

* Take any finite set of later primes q = 1 + 2²²k with
  k ≥ K = 442,688,211,600 × 2²² = 1,856,768,936,666,726,400.
  At each q fix the quadratic signs. For every distinct odd
  prime in the bases, including those in the multipliers dᵢ,
  model the remaining exponent coordinate modulo k as uniform
  and independent. Use the same coordinate wherever that prime
  recurs. Use fresh coordinates across q. Condition on the
  contribution of 2. Other primes cannot strike the center and
  their observations are assumed independent of this late stage.
* A row wins if it avoids all central hits and passes a final
  random acceptance step independent of the coordinates. Write
  μ for the sum of the final marginal win probabilities. For
  the numerical discovery calculation take the final acceptance
  draws independent across rows and calibrate each row to the
  same net rate p. This calibration is an assumption about prime
  density in the inventory.
* At each q and row, preselect at most m shifts r nonzero
  modulo q independently of the late coordinates and final
  draws. Reveal all indicators of q dividing Fᵢ + r. Call the
  whole array at q Y_q. Allow any computation on these menus,
  including learning, adaptive selection from them and using
  binary outcomes of earlier full tests. External randomization
  is independent. Choosing new shifts outside the menus using
  late data is beyond this bound.

Compare the joint law of all final labels and observations
with the law obtained by drawing the observation array from an
independent copy of the coordinates, preserving all dependencies
inside that copy. For H = floor(K/40) and θ = 4/log H, set

    S₂ = θ (1 + H/K) / (K−1)
    S₃ = θ (1 + 2H/K) / (2(K−1)²)
    W  = 566,113,465,880.

The total variation distance, hence the largest absolute change
in probability of any event observed by a policy, satisfies

    TV ≤ μ [(2(N+3) + 250m) S₂ + 8m² W S₃].

### Joint bound at one prime

Use the [incidence argument](gfn_aligned_octet_moment.md#which-repeated-residues-matter).
In a cyclic group of order 2Lk, raising to power L retains the
exponent modulo 2k. After fixing parity, a central or shifted hit
is impossible or imposes one affine equation modulo k with unit
coefficients on the five primes of Sᵢ. A hit thus costs at most
1/k in probability. Condition on translations from d. Any two or
three distinct five-sets give independent coordinates, even for
composite k. Their binary incidence rows are independent modulo
two since they are distinct and have odd weight. A nonsingular
minor modulo two has determinant ±1 since a binary minor of order
at most three has absolute determinant at most two.

For distinct d at the same five-set, subtract the equations. The
gcd of the odd-prime valuation differences bounds the number of
times the resulting linear form can exceed uniform mass. Thus the
joint hit probability is at most this weight divided by k². An
additional uniform five-set coordinate supplies the second 1/k.
The 1,830 pairs have weights 1, 2 and 3 respectively 1,825, four
and one times. The sum against all 60 other multipliers is at
most 64 in any row. Including the other five-sets gives a weight
sum at most (N−1) + (64−60) = N+3. This also covers subsets since
the total excess over unit weights can only decrease. A central
and shifted hit at the same row are mutually exclusive.

Replace one Y_q at a time. Fix the other columns and final
draws. Let R consist of rows that would win if q were absent.
Write Cᵢ for a central hit at q and Y for Y_q. Any event, with
randomization averaged out, is a function f in [0,1]. Expand it
in the central hits on R, with eᵢ the vector having only hit i.

    f(C_R,Y) = f(0,Y) + Σᵢ∈R Cᵢ gᵢ(Y) + error
    gᵢ(Y) = f(eᵢ,Y) − f(0,Y).

The constant term cancels. With t hits, the error vanishes for
t ≤ 1 and otherwise has magnitude at most t ≤ t(t−1), by grouping
the positive and negative terms. Summing ordered pairs over both
laws costs at most 2 |R| (N+3)/k².

For each linear term erase all observations from i's own five-set.
Changing gᵢ costs at most two. By the preceding pair bound the
real law charges at most 64m/k² for a joint hit there, and the
independent copy charges at most 61m/k². Together the change is
at most 250m/k². Group all remaining observations by five-set.
Choose two variables u,v in the triple on i's column. Classify
each group by incidence 00, 01, 10 or 11 with u,v. Write n_ab for
the number of candidate rows of each type.

1. Erase all 11 groups, accounting separately for each such
   group's increment in gᵢ from an otherwise blank array.
   These increments have equal expectations after multiplication
   by Cᵢ in the two laws, by pair independence. Suppose h foreign
   groups have hits, of which t are type 11. The residual vanishes
   for t = 0 or h = 1. Otherwise it is bounded by
   2 + 2t ≤ 4t(h−1).
2. On the remaining array subtract the sum of gᵢ with u-groups
   erased and gᵢ with v-groups erased, minus gᵢ with both erased.
   Each expectation times Cᵢ cancels because an omitted coordinate
   of i remains uniform and independent. The mixed difference is
   zero unless a 10 and a 01 group both have hits. Its absolute
   value is at most four.
3. Each error now requires hits at two distinct foreign five-sets
   alongside Cᵢ. By triple independence and a union bound over m
   choices per row, the two laws together cost at most
   8m² (n₁₁ N + n₁₀ n₀₁)/k³ per i. This step allows dependencies
   involving four or more rows.

The [geometry calculation](prime_thirteen_survival_joint.py)
upper-bounds each n_ab by counting across all 5,801,814 distinct
unscreened cells. For each of 2,675 triples minimize the expression
in parentheses over its three pairs, then take the largest minimum.
The maximum W occurs at zero-based column 161, triple (15,16,18).
The choice (16,18) gives 56,372 rows of type 11, 617,700 of type
10 and 587,607 of type 01. An independent bit count reproduced W.

### Summing the errors and pricing a test

A strike has probability at most 1/k, so E|R| ≤ μ k/(k−1).
For the first h positive positions beginning at K, apply
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) on

    (2²²(K−1)+1, 2²²(K+h−1)+1].

For h ≥ H this gives at most 4h/log h progression primes.
For all h the bound θ(h+H) follows by monotonicity. Partial
summation against decreasing weights a(k) gives an upper sum
of θ [Σ_{k≥K} a(k) + H a(K)]. For 1/[k(k−1)] this is S₂.
For 1/[k²(k−1)] use the upper bound ((k−1)⁻²−k⁻²)/2 to obtain
S₃. Substituting the expected size of R into the one-prime
bounds and summing proves the stated inequality.

Use the nominal rate p = 1.781072417990198 × (22 + log₂ K) /
333,192,839 ≈ 4.42003573679943 × 10⁻⁷, so μ ≤ Np ≈ 1.592855.
This step assumes the exact modeled rate. A lower bound on p
alone would be insufficient for the upper estimate on μ.

| Shifts per row at each prime | Upper bound on absolute change in probability |
| ---: | ---: |
| 12 | 6.609 × 10⁻¹³ |
| 168 | 6.645 × 10⁻¹³ |
| 536,838,144 | 4.530 × 10⁻⁸ |

With independent observations and fixed policy randomness, follow
the path on which every test misses. It fixes a list independent
of the labels. Discovery within r tests is the event of at least
one win in this list. To price it, replace the central hits at
each prime by independent hits with the same marginals. Conditional
on other columns, zero or one remaining row yields zero change.
With at least two remaining rows, no discovery requires both of
any chosen pair to be hit. Each law gives this event probability
at most 3/k². Summing changes costs at most 3/(K−1). Independent
final draws then give the following bounds.

    Any policy using the menus  ≤ 1 − (1−p)^r + TV + 3/(K−1)
    Fixed list of r distinct rows ≥ 1 − (1−p)^r − 3/(K−1).

For 1,568,193 tests the upper bound with the entire grid is
0.499999986722968, while 1,568,194 fixed tests give at least
0.500000162425147. The analogous threshold at 0.500089126765061
is 1,568,597. These figures assume adequate supply and perfect
execution. The [end-to-end plan](gfn_family_intervals.md) allows
for shortages, retries, proof and independent checks. It requires
1,582,313 primary tests and 3,152,037 retry grants at a conditional
93,490.705158 T4-years. No saving is credited to this predictor.

The joint checker enumerated five small examples with a dependent
fourth row and a repeated five-set. Each showed positive variation.
Arb intervals and an independent decimal calculation agreed on
the full-grid bounds. The geometry and probability run took
1.06 M4 CPU seconds, 1.17 elapsed and 175,800,320 peak resident
bytes. It used the unscreened geometry and public counts.

## Reproduction

Run from the project directory with the pinned packages available
in the local uv cache. The first pass on each sample computes
selections only. Retain raw timing and digest lines for comparison.

~~~sh
run13() {
  rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline \
    --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 \
    --with numpy==2.5.5 --with sympy==1.14.0 --python 3.12 python -B -u "$@"
}
run13 prime_thirteen_survival.py
run13 prime_thirteen_survival.py --labels
run13 prime_thirteen_survival_check.py
run13 prime_thirteen_survival.py --followup
run13 prime_thirteen_survival.py --followup --labels
run13 prime_thirteen_survival_check.py --followup
run13 prime_thirteen_survival_bound.py
run13 prime_thirteen_survival_joint.py
~~~
