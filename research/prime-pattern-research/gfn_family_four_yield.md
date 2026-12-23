# Prime yield on the actual fourth-power inputs at reduced powers

## Protocol fixed before the reduced screens and labels · December 23, 2026

Keep exactly the sorted 4,093,353 distinct z from the public
[40-bit census](gfn_family_four_even_census.md), with C = 4z⁴.
Compare M = Cⁿ+1 at n = 2 on all rows, and n = 4 on the fixed
subsample of sorted zero-based indices 0, 8, 16, … . Retain the
full-size screen selection. Avoid the unpublished five-set samples,
all higher target cuts, and any new full-sized tests. Use one
low-priority CPU thread, offline.

* Test the simple count ∑ exp(γ) b / (n log₂ C) at 11, 12
  and 14 bits. Use the same [finite-progression normalization](gfn_discovery_yield42.md#finite-progression-control)
  at degree 4n as the primary prediction, with b = 12.
  Use 11 and 14 for sensitivity. Check every eligible progression
  and the missing classes on small primes. Independently reproduce
  every cumulative survivor list and pin little-endian uint64 z
  digests and expected counts before opening positive labels.
  Calculate the 80% detectable relative effect in advance.
* Prove each retained label. Use a base-three Euler test followed
  by the Lucas criterion with all prime divisors of M−1, then
  independently use base two and a Pocklington proof. Require
  agreement on the ordered positive digest, and reject unresolved
  cases. Check the assumption of disjoint divisibility between
  the two powers and the full-size power. Include deliberate
  failures of the proof and screen checks.
* Measure observed / predicted, and report normal intervals
  conditional on independent Bernoulli prime indicators. Use
  97.5% per panel for the two primary comparisons. Report a
  sensitivity to deleting any one class of v₂(z) at 12 bits.
  A full census at each reduced power fixes its true count.
  The intervals concern the chance model, not sampling error
  in those counts. Neither the samples at different powers nor
  the different screen depths are independent data sets.
* Flag the projected rate for revision if both powers show a
  departure ≥1% in the same direction with both primary intervals
  excluding one. Independently flag any single primary interval
  excluding one for investigation. Compare the smaller experiment's
  resolution with the 0.063738% relative yield margin to save 1%
  under the [0.90% arithmetic scenario](gfn_family_four_step_margin.md).
  Check the actual 84.375-bit upper bound on the prescribed-sign
  log product under the existing field GRH model. Keep the full
  campaign rate conditional regardless of the small-power results.

## Screen freeze before proving any labels

Both implementations agreed on all six counts and digests.
The [main program](gfn_family_four_yield.py) pins the ordered
hashes. Counts and conditional forecasts follow.

| n | b | Survivors | Simple | Adjusted | 80% detectable difference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 11 | 1,491,691 | 92,109.86 | 92,867.95 | 0.980% |
| 2 | 12 | 1,370,222 | 92,301.05 | 92,876.27 | 0.977% |
| 2 | 14 | 1,176,536 | 92,462.97 | 92,834.37 | 0.971% |
| 4 | 11 | 281,477 | 8,690.41 | 8,710.00 | 3.252% |
| 4 | 12 | 258,730 | 8,714.30 | 8,712.29 | 3.247% |
| 4 | 14 | 220,990 | 8,683.70 | 8,714.63 | 3.237% |

At the primary cut, conditional standard deviations are 294.25
and 91.75. Sensitivity is (z₀․₉₈₇₅ + z₀․₈) times the standard
deviation divided by the adjusted mean. For a rare-event rate
test against a known mean, the 0.063738% margin would require
about 23.4 million positives. The check can resolve a larger
problem with the rate.

## Paired follow-up fixed after the two primary panels

The observed odd z counts were 20,940 against 21,331.70 at
n = 2 and 1,941 against 1,985.58 at n = 4. An actual 2% loss
restricted to about 23% of the cells could be worth about 0.46%
in total yield if replacing every odd choice were free. Test
the direction on fresh numbers. This is the sole comparison
in the follow-up. Preserve the unknown prize outcomes.

Take the public 40-bit z with v₂(z) equal to 1 or 2. For each,
put h equal to its odd part. Use the two new inputs h and 8h
at n = 2. Both lie outside the original z range. Each arm has
the same list of odd parts and all new values are distinct.
This intervention also changes bit length by 24. Account for
that difference with each candidate's actual log height. It
tests the parity observation at reduced size outside the current
radix strip, and cannot by itself establish a scheduling gain.

Use the same depths and predictions, with the 12-bit cut primary.
Count each side's survivors separately to preserve all eligible
primes. For each arm let R be the number of primes divided by
its sum of finite predictions. Test log(R_odd/R_even) using the
paired residual for each h, with zero contribution for a side
that failed the 12-bit cut. Sum the squares of

    (I_odd − R_odd p_odd)/hits_odd − (I_even − R_even p_even)/hits_even

over h for the sandwich variance. Also report the independent
Bernoulli sensitivity and the contrast separately for each source
valuation. The model assumes independent pairs. The two outputs
are 1 apart from powers with ratio 2²⁴. Any common prime divisor
must divide 2²⁴−1. Check these shared exclusions directly.

Require the ratio ≤0.99, the two-sided 95% upper bound below
one, and the same direction in both source groups before seeking
a target-size mechanism. Use no other decisions on these data.
Precompute ordered digests of the two 14-bit survivor sets before
proof. Reproduce each prime list by the independent certificate
program and recheck the estimates by direct count. Limit the
computation to one low-priority CPU thread with no GPU.

## Results on the two original panels

The [full-order test](gfn_family_four_yield.py) and an
[independent Pocklington test](gfn_family_four_yield_check.py)
agreed on the ordered lists of **101,183 primes**. At the
12-bit cut, both primary intervals cover the forecast. Neither
decision flag fired.

| n | Proved primes | Finite prediction | Actual / simple | Actual / finite | Conditional 97.5% interval for ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 92,470 | 92,876.270 | 1.001830 | 0.995626 | 0.988525–1.002727 |
| 4 | 8,713 | 8,712.287 | 0.999851 | 1.000082 | 0.976476–1.023687 |

Here the simple probability is exp(γ)b / (n log₂ C). The
[finite correction](gfn_discovery_yield42.md#finite-progression-control)
multiplies this by 1.006232023764473 for n = 2 and
0.9997694694115982 for n = 4 at b = 12. For expected sum E and
standard deviation σ from these probabilities, the interval uses
actual/E ± 2.2414σ/E. These are model calculations on a fixed
inventory. Shared structure could change the variance.

| n | Ratio at 11 bits | Ratio at 14 bits | Range after dropping one v₂(z) class at 12 bits |
| ---: | ---: | ---: | ---: |
| 2 | 0.995715 | 0.996075 | 0.991659–0.999796 |
| 4 | 1.000345 | 0.999813 | 0.993076–1.006733 |

### Divisibility and certificates

For a prime q dividing Cⁿ + 1, the order of C is 2n since
n is a power of two. This excludes any divisor shared by two
different powers at the same z. Since C = (2z²)², the order
of 2z² is 4n. Thus 8 divides q−1 even at n = 2, so two is a
square modulo q. Now C = (√2 z)⁴, forcing 8n to divide q−1.
In the cyclic group at every such prime, exactly 4n residues
of z solve the equation. This recovers the [same polynomial
root counts at degree 4n](gfn_family_four_twist.md#why-the-divisor-progression-works)
even at the shorter powers. The checks reconstructed 1,880
and 1,968 root pairs (q,z mod q) through 14 bits. They
checked all odd primes through 1,024 and every eligible prime
thereafter. Direct gcds against products of eligible primes
reproduced all six cumulative screen digests.

Each retained input has M = Cⁿ + 1 ≡ 5 mod 12 and M ≡ 1 mod 8.
Let h be the odd part of z. The first proof starts with
r = 3^((M−1)/(2h)) mod M and requires r^h = −1 mod M. This
necessary Euler condition gives the order check at two.
For every odd prime q dividing z require
gcd(r^(2h/q) − 1, M) = 1. Together with the verified prime
divisors of M−1 these conditions force every prime divisor of
M to exceed M−1. When three is an insufficient witness use
[separate Lucas witnesses](gfn_core_rank.py). Negative controls
changed a residue table entry and squared the Euler witness.
The independent computation used Euler at base two, then
Pocklington with a separately generated list of prime powers
of M−1, stopping when the verified product exceeded √M.

### Precision at the projected cutoff

At X = 356,472,542,425 × 2⁴⁶, the first whole window reaching
84.375 bits, the [prescribed-sign log product](gfn_family_square_sign.md)
bound at degree 4 × 2²¹ is 94.47904087636 parts per million.
It assumes field GRH and random higher coordinates. With
U = √2 z the primitive odd part of z supplies an odd prime with
odd valuation, so U times a dyadic root of unity is nonsquare
in the base cyclotomic field. The field degree and discriminant
bound in that calculation apply. This controls a specific
modeled product. The observed terminal prime rate at prize
size remains unknown. The two reduced panels' detectable
differences exceed the 637.38 ppm pricing margin by factors
of about 15 and 51 respectively.

## Paired replication

The odd-input deficit did not reproduce. From 878,197 source
inputs with valuation two and 1,044,418 with valuation one,
the [paired experiment](gfn_family_four_pairs.py) obtained
1,922,615 distinct h. A prime dividing both members must
divide 2²⁴−1 = 3² × 5 × 7 × 13 × 17 × 241. Only 17 and 241
are eligible. Each excludes exactly the same eight residues
on the two sides. Both sides in 1,618 pairs were prime.

| Input | 11 bits | 12 bits | 14 bits | Expected at 12 | Proved | Actual / expected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| h | 701,675 | 644,144 | 553,185 | 45,333.345 | 45,061 | 0.993992 |
| 8h | 702,027 | 644,699 | 553,658 | 42,067.471 | 41,829 | 0.994331 |

The ratio of the two normalized yields was **0.99965924**.
The paired log standard error was 0.00655346. The 95% interval
was 0.986901–1.012582 and the one-sided lower tail was 0.47926.
Independent Bernoulli errors gave 0.00653652 and an interval
of 0.986934–1.012549. The two source groups gave 1.001427
and 0.998159 respectively. The independent proof reproduced
both lists and the direct contrast was 0.9996592360938845
versus 0.9996592360938846 by the first computation. Retire
the proposed parity ranking. The 188,073 reduced primes over
all four panels give no validated change to the full-size price.

## Reproduction

Use the [40-bit live.bin](gfn_family_four_even_census.md#replay)
and the [pinned run13 environment](prime_thirteen_survival.md#reproduction).
The prime digests below were recorded after classification and
cover ascending little-endian unsigned 64-bit inputs.

~~~text
n=2    213ad1dc5cb105e52381e803eb4694e9f3e1b61e7b7e5a638788a80793d7cb39
n=4    823c855942720397d35073eebec47683526cbd8cb50675c1415c03c17fe15740
h      0e04066295362357d0c2a3f4fafad708c9492b361ac4e122839e34af2fc7ccb7
8h     27b7cd6d415a650067db15e52eb37451b7f8fbd0c56c00f9cbff09ab416f4f7c
~~~

~~~sh
run13 gfn_family_four_yield.py live.bin
run13 gfn_family_four_yield_check.py live.bin
run13 gfn_family_four_yield.py live.bin --labels
run13 gfn_family_four_yield_check.py live.bin --labels
run13 gfn_family_four_pairs.py live.bin
run13 gfn_family_four_pairs.py live.bin --labels
run13 gfn_family_four_pairs.py live.bin --replay
~~~

| M4 single-thread run | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Original panels | 36.79 | 37.51 | 303,038,464 |
| Independent proof | 39.50 | 40.77 | 106,708,992 |
| Paired panels | 24.91 | 26.78 | 311,607,296 |
| Independent replay | 27.49 | 28.40 | 241,270,784 |

The screen-only runs used another 1.85, 9.46 and 1.87 CPU
seconds. A paired preflight stopped on an interval precision
assertion after 1.06 CPU seconds. The corrected program sets
192-bit Arb precision as in the original. All used a low-priority
thread, with zero GPU time or cloud expenditure.
