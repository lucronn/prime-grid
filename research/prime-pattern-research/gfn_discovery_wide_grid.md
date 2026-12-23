# Testing a shorter generalized Fermat transform

## Protocol before the four-level comparison · December 21, 2026

The [earlier repacking bound](gfn_packing_floor.md#the-nearest-alternative)
assumed dense carry rows. The [scaled split](gfn_discovery_direct_gain.md)
changes the cost. A design pilot found a 2,600 × 2,600 grid by
using ten variable and eleven fixed primes of order divisible by
2^18. The pilot also found similar arithmetic counts but a 1.71%
increase in a one-butterfly virtual instruction comparison. Test
whether the increase survives unrolling, shared loads and reuse
of the modulus within a register tile. Count ordinary and high
products separately. Compare equal root and image interfaces.

* Verify the field inventory with two distinct methods, the radix
  and guard extremes, candidate uniqueness, exact digit counts and
  the conditions of the existing order proof. Confirm the size of
  the unscreened candidate supply. Use neither prime labels nor
  search outcomes to change the field selection.
* Run the actual unsigned wide forward and inverse butterflies in
  blocks of 16 words at one, two, three and four levels. Compare
  to the alternating signed floor on its original moduli at both
  starting parities. Use the same Clang PTX frontend, ordinary
  nonswapped branches and two-word roots. Charge each computation
  against a matching load and store count. Compare complete layers
  at 17 and 18 levels by composing four-level blocks and remainders.
  Check the wide code against independent exact integer transforms
  through a round trip, including near-overflow inputs, altered
  quotients and sign errors. Use only low-priority CPU work.
* A cost increase in the butterfly panel or failure of the arithmetic
  controls retires this implementation for GPU testing. A decrease
  must still pay for the terminal octets, full carry, changed proof,
  setup, screening, verification, retries and traffic. Keep all
  current campaign prices pending measurements.

## Mixed fields before the first shallow screen

The all-wide arithmetic count increased by 1.7094%. A second
pilot on field products found that the shorter transform can
accommodate five of the cheaper signed fields. Freeze the two
2,600-key axes from 24-prime pools, the 2,240 multiplier and
7,620 guard below before testing residues. Earlier choices of
the multiplier and guard used only the dimensions of the grid.

Require an interval certificate for the 13-bit independent
midpoint guard at the new length and a countercheck on a smaller
ratio. Verify the reasons for omitting 5 and 7 in the order proof.
Check the number of cheap fields against the largest possible
product at the required digit count. Reuse the [ordinary
32-bit screen](gfn_aligned_octet_quota.py) with the new exponent
and direct modular powers on the two axes. Check nonunits,
the exact surviving extrema and the sign by separate arithmetic.
Report the full count and test whether the endpoint model can
retain at least 1.62 million jobs at 81.773 bits under the
earlier heuristic 90% × 32 / depth retention. This is a supply
diagnostic, with no assumption that the earlier population's
calibration transfers.

## Row multiplier protocol before the second screen

The fixed grid retained 4,260,829 candidates through 32 bits.
The supply diagnostic gives 1,500,640.50 jobs, below 1.62 million.
Keep the same two axes, select one multiplier d per narrow x,
and use d x as the row key. For d in {2176, 2224, 2240} maximize
the number of y satisfying the exact digit and guard inequalities.
Break ties toward larger d. The geometry pilot gave 6,447,254
admissible cells on 147, 1,039 and 1,414 rows respectively.
Use neither residues nor prime labels in this selection.

Reproduce the original mask digest. Compare the entire d = 2240
overlap after transposition and check the new cells independently.
Report retention on the added and dropped cells separately.
Check digit counts, the order proof and phase lengths for each d.
Apply the same 1.62 million diagnostic. A pass permits a price
comparison only. Include the doubled count of eligible screening
positions, phase lengths, terminal operations, proof, retries,
verification and audit. Test whether even a uniform whole-step
reduction equal to the isolated arithmetic percentage can repay
these costs at the earlier discovery assumptions.

### Price controls and continuous depth check

An independent fixed-depth replay estimates about 5.37% less
phase time is needed against the bounded retry control. Reproduce
the 81.773-bit quotas with the two-score prefix model, ordinary
variance bound and no five-field fourth-moment assumption. Compare
also with the prior eleven-field grid at that depth and the same
transferred phase rates. Cross-check all ten side powers, window
table size and the independent ordinary field count.

To test whether changing depth could rescue the arithmetic proxy,
relax to perfect fill, the lowest mixed price on every step, the
shortest exponent, 50% plus the existing fixed probability debits,
zero retry costs, free early screen and free fixed costs. Keep the
per-primary overhead. Minimize over all depths under the same
per-bit conditional rate, at the full and .62 late-window fees.
Check a continuous lower bound against the two bounded campaign
prices. Stop pursuing a speedup from these instruction counts
alone if the bound already exceeds those prices. A changed kernel,
cheaper screen or empirically higher prime density would need a
new comparison.

The first .62 calculation missed by 964 and 973 T4-years.
An independent review pointed out that the historical primary
premium alone exceeds the gap. Repeat that comparison with the
whole premium removed, the conditional odds of the shortest
possible qualifying integer and just 1.9 budgeted retries per
primary. Charge only setup and the fastest full span on these
retries. Use the existing retry rule to justify the count.

## Arithmetic and candidate counts

The [grid driver](gfn_discovery_wide_grid.py) and FLINT agreed
on all 389 primes between \(2^{30}\) and \(2^{31}\) congruent
to one modulo \(2^{18}\). Set \(n=2^{20}\), \(S=xy\) from
disjoint five-prime axes, \(T\) the largest eleven field primes
multiplied together, \(C=dS\), \(Q=ST\). Each cell represents
\(C^n+1\). The first all-wide grid with \(d=1024\) has 6,760,000
distinct values with 100,012,191 through 100,103,147 digits.
The four-stage unsigned transforms passed 41,984 positions
under UBSan, including near-overflow inputs. The corrupted
quotient and root sign each produced 41,984 mismatches.

The following Clang 22 sm_75 PTX counts cover forward and inverse
ordinary butterflies, excluding moves, traffic and root copies.

| Layout | Arithmetic sites | Low products | High products | Extra root copies |
| --- | ---: | ---: | ---: | ---: |
| 11 fields, 18 stages | 4,048,551,936 | 1,038,090,240 | 415,236,096 | 0 |
| 21 wide, 17 stages | 4,117,757,952 | 748,683,264 | 374,341,632 | 167,903,232 |
| 16 wide, 5 narrow, cheaper first | 4,005,036,032 | 790,626,304 | 374,341,632 | 127,926,272 |
| 16 wide, 5 narrow, full first | 4,007,657,472 | 795,869,184 | 374,341,632 | 127,926,272 |

All-wide costs 1.7094% more. Mixed saves 1.0101–1.0749% on
this metric. Counting the quotient-root narrowing changes
that result to a 2.0850–2.1497% increase. Native issue cost,
swapped branches, terminal octets, wide carry ranges, projection
precision and actual GPU time are open. No GPU trial of this
packing is justified by these counts alone.

For the mixed grid take the 2,600 largest five-subset products
from the largest 24 primes with \(7q<2^{33}\) on x and the
12th through 35th largest fields on y. Six narrow fields give
at most \(Q/C_{\min}^2=4932.758\) rounded up. Independent
13-bit midpoint draws at 7,620 have a conditional span risk
bound of \(1.525591\cdot10^{-11}\) rounded up. The first
passing ratios are 7,601 for independent draws and 7,690
for byte-swapped pairs. These use the [midpoint bound](gfn_midpoint_guard.md#a-sharper-tail-bound)
with half as many positions and the same span length.
The independent reviewer reproduced both cutoffs.

Require \(C\ge\lceil10^{99999999/n}\rceil\) and
\(T\ge7620dC\). The three multipliers have distinct two-adic
valuations. Within each multiplier the disjoint field pools
uniquely determine x and y from the radix. For each prime
\(q\mid C^n+1\), the order of C is \(2n\), so all possible
prime divisors below \(2^{32}\) are among 201 progression
primes. Skip zero keys. Match \(y^n\) to \(-(dx)^{-n}\)
for the others, then intersect with the admissible interval.

| d | Rows | Admissible | Pass 32 bits | Digits | Mixed steps | Plain steps |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2176 | 147 | 381,941 | 281,018 | 100,000,000–100,024,532 | 324,852,164–324,933,658 | 7,340,031 |
| 2224 | 1,039 | 2,693,130 | 1,980,001 | 100,000,002–100,017,583 | 327,997,899–328,056,300 | 4,194,303 |
| 2240 | 1,414 | 3,372,183 | 2,475,147 | 100,000,000–100,014,319 | 325,900,738–325,948,305 | 6,291,455 |
| Total | 2,600 | 6,447,254 | 4,736,166 | | | |

Two independent implementations matched both masks using
ascending dx rows and ascending y bits, 325 bytes little endian
per row. The second implementation powered the individual
fields before combining them and inverted the opposite axis.
The original fixed grid retained 4,260,829 of 5,802,475.
Both screens encountered 8,718 nonunit keys. Direct powers
on 2,600 cells per grid found 660 and 668 removals respectively
and agreed with every sampled status. All shared cells agree.
Added cells retained 2,261,019 of 3,075,071 (73.5274%).
Dropped cells retained 1,785,682 of 2,430,292 (73.4760%).
The increase in available survivors is 11.1560%. These
outcomes give no prime labels or evidence of prime enrichment.

## Order proof and verification costs

Write \(d=2^s u\), \(M=C^n\), \(W=S^2\), \(F=2^{sn}\).
Calculate \(H=3^{M/(2W)}\bmod(M+1)\) with mixed exponent
\(u^n S^{n-2}\) followed by \(sn-1\) squares. Require
\(H^W=-1\) and \(H^{W/q^2}\ne-1\) for each of the ten
field primes in S. A full sign pass with a failed side is
inconclusive. Three is a nonsquare for a prime candidate
since \(M+1\equiv17\bmod24\).

The [order bound](gfn_order_remainders.md#a-deterministic-order-bound)
permits the omitted odd part because \(U=u^nS\) satisfies
\(U<F^2\) and \(U^2<M+1\). Here \(S<2^{310}\) and each of
the three choices satisfies \(u^2<2^{4s-1}\). In particular
\(139^2<2^{15}\) when \(s=4\). Thus
\(U^2<2^{(4s-1)n+620}<\min(F^4,M)\).

The [price replay](gfn_discovery_wide_price.py) uses two
five-leaf trees and finishes the full sign on x. Each axis
matched the recursive check of each complementary power.
The most expensive surviving pair costs 35.195518 seconds
per terminal copy including ten seconds of overhead. At most
313 of the first 316 full spans carry mixed bits. Charge two
tail caps, 18,334.708799 seconds checking, 318 boundary
allowances and three terminal copies. Total primary overhead
is 51,878.426072 seconds. Each retry pays 4,708.239229 seconds
plus 1.05 times the slower full span.

For an independent ordinary replay the 22 largest admissible
primes below \(2^{30}\) give a 654-bit product. The required
\(2n(C_{\max}+2^{24})^2\) is 655 bits. Taking 23 gives 683
bits and a 7,913,472-byte table of 4,096 rows with 21 positions.
Charge 332,273,689 steps, 27,342,121 window products and
three terminal copies, giving 2,908,126.920536 seconds per
replay. With 164 replays, 41 recovery paths, 12,000 terminal
retry provisions, generation and 100 audit years the fixed
charge is 119.112886 T4-years. Add the prior three-day reserve.

## Equal-odds comparison

For the 4,736,166 survivors the assumed retention \(0.9(32/b)\)
at 81.773 bits gives 1,668,051.57 jobs. Each distinct pair
of ten-subsets has two private prime columns. Under the
[independent higher-lift model](gfn_aligned_octet_price.md#supply-and-quotas)
conditional on signs and small multipliers, the survivor
variance is at most 4,736,166/4. The mean, prime density,
delivery and fixed-witness assumptions still need evidence on
this family. Use the two prefix targets and the same rates
of 6.480088699 and 6.519932732 ms. The largest phase bill
comes from d = 2176. Halving n doubles eligible positions.
At the transferred per-window price, 469,716,722,497 windows
with doubled early fee cost 5,299.030806 T4-years.

| Conditional comparison | Nominal | .99 density |
| --- | ---: | ---: |
| Primaries | 1,600,010 | 1,616,175 |
| Retry starts | 3,187,205 | 3,219,329 |
| Score one below | .5000883053044 | .5000884774814 |
| Score at quota | .5000885224724 | .5000886924613 |
| Eleven-field grid at same depth, T4-years | 115,960.367512 | 117,103.856879 |
| New grid at transferred rates | 118,431.867485 | 119,573.623218 |
| Grant 1.074851% off every phase step | 117,250.521254 | 118,380.341960 |
| [Bounded-retry benchmark](gfn_wave_grant_limit.md#result) | 112,535.807783 | 113,653.136004 |
| Required phase reduction at same depth | 2.248701% | 2.224648% |
| Required phase reduction against bounded benchmark | 5.364546% | 5.332894% |
| Projected saving against benchmark with the count credit | −4.189523% | −4.159327% |
| Projected speedup | .959789× | .960068× |

### Changing screening depth

Let the modeled conditional success rate be \(p=Kb\) with
\(K=1.781072417990198\,\delta/333192839\) at density \(\delta\).
Set \(L=-\log(0.5-0.0030142203)\) for the relaxed score gate.
The prefix score cannot exceed gross success less debits.
Since \(-\log(1-p)\le p/(1-p)\), even perfect fill requires
at least \(L(1/(Kb)-1)\) jobs. Price the shortest 332,192,193
steps at the faster rate with the entire isolated count
reduction. Let A be that job price including primary overhead,
and c the high-band price per window. For one common depth b
the relaxed total in seconds is at least

\[
 AL(1/(Kb)-1)+c(2^{b-43}-2^{27}).
\]

Rounding up the windows can only increase the charge. Below
the start of the late region the second term is negative,
still a lower bound. The expression is strictly convex.
Bracket its derivative zero by 64 bisections with 192-bit
intervals, evaluating each term at its cheaper endpoint.
An independent 75-digit Newton calculation matched the first
two rows. The .62 sensitivity uses the earlier
[host screen ratio](gfn_aligned_octet_screen.md#fresh-panel-results).

| Relaxation | Depth, nominal / .99 | Lower price in T4-years, nominal / .99 |
| --- | ---: | ---: |
| Full fee, free retries | 80.411609 / 80.425606 | 114,455.430594 / 115,591.085508 |
| .62 fee, free retries | 81.077474 / 81.091475 | 113,499.560815 / 114,625.889711 |
| .62 fee, waived historical premium, shorter height, partial retry charges | 81.072963 / 81.086964 | 113,139.042198 / 114,261.792370 |

The last row replaces 333,192,839 by 332,192,807 and removes
22,065.334428 seconds per job. For J jobs the [retry rule](gfn_clipped_pool.py)
requires a positive Bernstein gap, so the budget contains more
than \(318(\exp(.00622298)-1)J>1.9J\) retries. The net
adjustment is positive. Charge only 1.9 starts at 4,625
seconds plus one fastest discounted span each. All rows omit
early screening and fixed costs. These are limits on the
specified pricing model. Physical phase timing and deep prime
odds remain unmeasured. Retire a gain based solely on counting
these butterflies or changing the common screening depth.

## Reproduction

Use the [one-thread offline prefix](gfn_discovery_direct_budget.md#reproduction)
with gfn_discovery_wide_grid.py, gfn_discovery_wide_price.py
and gfn_aligned_octet_quota.py. The final M4 runs took
5.30 / 5.65, 4.76 / 4.83 and 1.00 / 1.02 CPU / elapsed
seconds respectively, peak RSS 141,705,216 bytes. The original
quota regression reproduced both historical scores. Independent
mask reconstruction took 1.42 / 1.47 seconds, peak 33,521,664
bytes. The original fixed-grid run took 3.55 / 4.17 seconds.
No GPU, full target primality tests or deep campaign.
