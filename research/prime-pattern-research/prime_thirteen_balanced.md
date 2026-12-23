# Which multiplier should we test on a dense prime line?

## Protocol before computing the outcomes · December 23, 2026

The [density test](prime_thirteen_predict.md#can-a-dense-line-pick-a-prime-output)
found 444 primes against 414.68 expected, below the 528 from
a deeper direct screen. Test for an advantage **after** the
same deeper screen. The new experiment changes d while holding
S fixed, as on the prize grid. Alternate assignments also hold
the d counts fixed. The previous tests centered the line on
a prime x. Here S and dS/2 are composite.

### Paired choices

Use F = (dS)ᴸ + 1. Each rectangle contains two products S₀,S₁
and two even multipliers d₀,d₁. Require all four outputs
to pass a common screen. Choose the diagonal (0,0) and (1,1)
or the cross (0,1) and (1,0). This selects one candidate per
S and one per d. Any score of the form f(S)+g(d) gives
identical totals on the two assignments. In particular all
information about density around S alone cancels.

Compute the number of actual primes among dS/2 + 30,030r
for r = −6,…,6 excluding zero. Maximize the sum on the chosen
assignment. The direct control instead maximizes the number of
outputs passing a further screen. Break ties in either arm by
the same random assignment as the uniform control. Draw one
orientation per rectangle using NumPy PCG64 seed 202612233000 + L
and Generator.integers(0,2,size=n,dtype=uint8), zero for the
diagonal. Freeze both small panels before classifying any output.

### Fully decided panels

Take d = 502 and 538 (twice 251 and 269). Set S = Ax for the
following four-prime products A. In ascending order take prime
x ≡ 1 modulo 8 in the half-open intervals below.

| L | Factors of A | Interval for x |
| ---: | --- | --- |
| 8 | 17, 41, 73, 89 | [1,000,000, 14,000,000) |
| 16 | 97, 113, 137, 193 | [15,000,000, 32,000,000) |

Use the first 32,768 x per power for which both outputs survive
every prime divisor through 4,096, or the largest available
multiple of 256 below that. Pair consecutive retained x.
The further screen runs through 16,384. Each center is an
A-multiple. Since A exceeds 12 × 30,030 and all centers
are distinct by unique factorization, no two lines in a panel
share a site. Check that the panel ranges are disjoint.
Use exact decisions with independent predecessor certificates.
No labels for unused rows are needed. Keep L = 32 reserved.

The primary endpoint per power is selected primes divided by
half the number of primes in the four-cell rectangles. Test the
null of independent uniform assignment orientations conditional
on the two yields per rectangle. Compute the exact upper tail
from the counts of rectangles with absolute yield differences
one and two. Also use 19,999 whole-block bootstrap resamples of
128 consecutive rectangles per block, with seed 202612234000 + L.
These are model-based comparisons. Require both powers to reach
at least 1.05×, upper tail below .025 and lower 95% endpoint
above one. Scheduling additionally requires matching or beating
the direct control's count and lower CPU cost per discovery
than both controls. Charge all screening, eligibility and
ranking, decisions, proof and independent certificate replay.
Report unused decisions separately. Credit the direct arm for
skipping any selected outputs with a known divisor. Hold this
test to its fixed threshold even if the pooled count looks better.

### Prize-sized check using existing outcomes

Use the public 32-bit survivors on the [fixed grid](gfn_discovery_parity_grid.md).
Only multipliers with d/2 coprime to 30,030 can have prime
neighbors. Group eligible cells by exact S. From each group
with at least two such d select the two lowest. Within each
ordered d pair sort by the colex rank of S, pair consecutive
S and drop any last unpaired S. Concatenate the rectangles in
increasing d-pair order, take a deterministic sample of at
most 8,192 rectangles with PCG64 seed 202612235000 (first
entries of a permutation, sorted into original order), and
use the same two choices with L = 2²¹. Use the 40-bit cut for
the direct arm. Count passes through 42 bits. Check actual
neighbor primality and reconstruct both public masks. This is a
descriptive test of survival on published data, with no prize
primality labels. Keep all deeper outcomes sealed.

One low-priority host thread. No GPU or cloud resources.

### Frozen orientations

Both powers supplied 32,768 rows. SHA-256 covers one uint8
per rectangle, in ascending order of the first x.

* L = 8 density `775074983ac2a6a355c1970367779a7b98f2986a0ffc6a0ef8f64ac7fe9bfb73`
* L = 8 direct `8e6e1c335920220119722e4dd3a24614e1cbb9d29f26f01985f1a3b4dfe73b7d`
* L = 16 density `34b1252ed78089022f1d528a2a751828aca023e4294edd94f14b7bd14a6f11a7`
* L = 16 direct `d01054252e33d4996222b2d78bbb8a4fa8ad783b19798fc50c6b98e5f3bb9c5a`

## Measured prime yield

**The 7.1% excess in the earlier unmatched comparison fell to
0.68% over random expectation in this test.** Multiple things
changed, including screening depth, input structure, which choices
are matched and output length. The two studies cannot identify
which change explains that difference.

| L | Output bits | Raw x | x with both passes | Retained x | Four-cell rectangles | With unequal density scores |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 409–434 | 207,801 | 56,920 | 32,768 | 16,384 | 13,780 |
| 16 | 975–983 | 250,776 | 111,070 | 32,768 | 16,384 | 13,469 |

Each panel contributes 65,536 outputs with decisions. In the
upper panel the smallest center exceeds the largest in the lower
panel by more than twelve steps. Both implementations agreed
on all 131,072 outcomes, the selected x, all neighbor masks,
every additional screening bit and all orientations.

| L | All proved primes | Uniform mean | Uniform draw | Denser assignment | Further screening |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 3,348 | 1,674 | 1,719 | 1,686 | 1,930 |
| 16 | 1,390 | 695 | 723 | 699 | 792 |
| Both | 4,738 | 2,369 | 2,442 | 2,385 | 2,722 |

| L | Density lift | 95% block interval | Upper tail | Recall | Primes missed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1.00717 | .97304–1.04097 | .34169 | 50.36% | 1,662 |
| 16 | 1.00576 | .95281–1.05986 | .42451 | 50.29% | 691 |

The exact comparison fixes the two possible prime counts in
every rectangle. Subtract the sum of the smaller counts. Let
n₁ and n₂ count the rectangles where switching assignment
changes the yield by one and two. For random orientations the
remaining count is Bin(n₁,½) + 2 Bin(n₂,½) with independent terms.
Convolving the second term's integer weights with the first
term's binomial tails gives the exact one-sided reference.
A difference in one rectangle may depend on another. The
block resampling keeps nearby rectangles together. Neither
power met the threshold.

### Cost and verification

| L | Density ms per prime | Uniform ms per prime | Direct ms per prime | Direct full decisions | Density excess cost vs direct |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1.573 | 1.428 | 1.377 | 31,660 | 14.24% |
| 16 | 14.420 | 13.712 | 12.650 | 31,575 | 13.99% |

All arms get 32,768 slots per power. The extra screen identifies
1,108 and 1,193 selected composites before exponentiation. These
slots stay idle. The direct control finds 337 additional primes
with 2,301 fewer full decisions. In milliseconds, total costs
for density and direct were
2,651.89 and 2,657.36 at L = 8, then 10,079.65 and 10,018.65
at L = 16. For a comparison at the smaller L = 8 budget, let
the direct control skip decisions in 64 uniformly sampled
rectangles. At most 128 prime hits can be lost, leaving at
least 1,802. Keeping all setup charges, expected CPU falls
by (1,168.758 + 1,235.243)/256 = 9.39 ms to 2,647.97 ms.
This is a sensitivity calculation with the measured decisions,
excluding any added cost of implementing that subsample.

The [primary computation](prime_thirteen_balanced.py) sieves
x and screens by repeated modular squaring. For F ≡ 5 mod 12
an Euler failure at 3 proves compositeness. A pass requires
[full predecessor witnesses](gfn_core_rank.py) and a separate
integer replay. The [independent verifier](prime_thirteen_balanced_check.py)
enumerates prime x, checks the screens by gcds against products
of primes, and uses a partial predecessor proof. With p the
largest fixed prime of A, (px)ᴸ divides F−1 and exceeds √F.
For a passing witness a, check a^(F−1) = 1 modulo F and
gcd(a^((F−1)/t) − 1,F) = 1 for each t = p,x. Every prime
divisor of F must be one modulo (px)ᴸ by the order of a, so
F is prime. A proper gcd or failed congruence proves composite.
Every case was decided.

The digest of the prime flags is SHA-256 over bytes 0 and 1
in ascending retained x, then ascending d.

* L = 8 `ddb8d63a6d121686e2c93ce605d28d68ed294027ba4abb1372ea3f2d43039d90`
* L = 16 `c539a4d708e61a7fb41352db8578f8f5b0685b667c143cf17a80f28eff68080a`

## Measured survival at prize size

The 32-bit cut leaves 1,333,106 eligible cells over 650,773
products S. Of these products, 346,746 have at least two eligible
multipliers. Taking the first two gives 74 different pairs of
multipliers and 173,357 complete rectangles. The sample of 8,192
rectangles has 32,768 distinct candidates and 16,384 selected
slots. Of the full sample, 26,449, 25,802 and 25,185 pass
through 40, 41 and 42 bits respectively.

| Assignment | Passed 40 bits | Passed 42 bits |
| --- | ---: | ---: |
| Uniform expectation | 13,224.5 | 12,592.5 |
| Random draw | 13,141 | 12,502 |
| Denser assignment | 13,177 | 12,519 |
| Selected with 40-bit screen | 15,378 | 14,631 |

The density choice missed the 42-bit expectation by 73.5
(ratio 0.99416, upper tail .97399). The 40-bit control uses
directly relevant divisor information and is expected to do
well at 42 bits, since every 42-bit survivor also passed the
40-bit screen. Every pass is still unresolved. This comparison
measures only survival in a specific part of the public list.

The [primary run](prime_thirteen_balanced_prize.py) used FLINT
on all neighbor sites. Their counts per cell from zero through
six were 18,215, 10,999, 2,993, 507, 51, 2 and 1. The
[second enumeration](prime_thirteen_balanced_prize_check.py)
built pairs from 58-bit field signatures, checked the masks
against GMP probable-prime decisions, and reproduced the counts.
Both replays use the same published cut reconstruction and
check its stored digests. A separate small enumeration summed
the tails over all assignments for examples with differences
zero, one and two. These sample digests agreed.

* Grid indices, uint32 `609cee6c8a00f83df2638444cfcee1d9d892fbbbe8bd53ed6d0e9e6bdb09fbc6`
* Masks, uint16 `66eec69882ecd3f39352b91ddc1ce0142b3c6dd820c279778d2a878ad2e9f1c2`
* Density assignment, uint8 `55134b8fc2fd9144f97c911408df7fb066aab8b77060a45855106c26496f3a8d`
* 42-bit passes, uint8 `5b77123f7b762ff4de114e70fa87a052230064bcb2975805e05e91e2a2b4ccba`

The arrays are little-endian, with rows in sampled rectangle
order and d increasing within a row. Line bit zero denotes
offset −6. The direct control and the two smaller samples give
no basis for adding this rule to the search. The [family
oracle calculation](gfn_family_oracle.md) asks how far even
a perfectly informative choice of multiplier could go.

## Reproduction and resources

Use the [pinned run13 command](prime_thirteen_survival.md#reproduction).
The first command freezes the small lists without outcomes.

~~~sh
run13 prime_thirteen_balanced.py
run13 prime_thirteen_balanced.py --labels
run13 prime_thirteen_balanced_check.py
run13 prime_thirteen_balanced_prize.py
run13 prime_thirteen_balanced_prize_check.py
~~~

| Single low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Freeze | 2.89 | 3.10 | 197,378,048 |
| Full small experiment | 26.87 | 28.33 | 245,022,720 |
| Independent decisions | 16.42 | 16.89 | 60,145,664 |
| Prize-shaped rectangles | 81.62 | 85.28 | 297,844,736 |
| Public cross-check | 11.77 | 14.79 | 366,133,248 |

The density arm's decisions outside the selected slots used
2.22 and 9.63 CPU seconds in the two small panels. These are
research costs included in the full experiment. FLINT neighbor
decisions on the prize sample took 73.08 CPU seconds. An early
development run stopped at an array shape mismatch after
1.64 CPU seconds, before selection. No GPU, Colab, new
deep-screen outcomes or full-size primality tests.
