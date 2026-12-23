# Preserving every discovery in a fixed test list through an extra screen

## Protocol before inspecting target prefix removals · December 22, 2026

The [earlier comparison](gfn_discovery_grid_t4.md#break-even-check-on-the-extra-depth)
used a higher prime probability per deeper job. Instead take the
actual ordered test list from a shallow policy, delete only proved
composites from that list and keep every other job in place relative
to the other survivors. No replacement jobs. Retain the original
retry grants, proof, audit and prefix failure allowances. Determine
how many distinct deletions cover the incremental expense even when
every saved test earns the lowest defensible charge.

* Compare 124,768,504,415 to 322,930,246,719 windows on 1,618,065
  height-ordered jobs, and 322,930,246,719 to 343,597,383,679 on
  1,591,069 price-ordered jobs. Use the smaller saving from pilot
  and integration accounting, including K discounts. Charge the
  additional windows as a separate batch stream, both 25% reserves,
  one day for checking and selection, then stress timed screening
  by another 25%. Check the price thresholds independently.
* On the existing 41-bit data take each policy's first n jobs.
  Use the same ratio of final to starting bit depth on each list.
  Rebuild the complete 42-bit band once, compare first qualifying
  hits to a separate reverse join and verify each proposed deletion
  directly. Report the population and ordered-prefix eliminations
  and retained positions at all 13 original checkpoints. Known
  whole-band totals make this a retrospective stress test only.
  Reserve the next band. Compare the counts with break-even and
  with the original modeled quota changes, including shortfalls.
* Exhaustively check preservation of every prefix on tiny lists.
  Test wrong divisors and repeated strikes. Report the original
  and shortened lists on the two real reduced-power panels using
  their verified prime counts. Do not estimate conditional discovery
  by dropping an unfavorable screening outcome from the model.
  No change of the funded target budget from shallow evidence.
  Use a single low-priority local CPU thread.

## Result

For the extension from 80.860463 to 82.232432 bits, **15,135
certified removals from the intended list** suffice to cover
the quoted extra screening cost. At 25% higher screening cost,
18,770 suffice. This comparison keeps the older list's modeled
discovery probability and every retry grant. The actual removal
count at those depths is unknown.

| Extension | Original jobs | Original retry grants | Extra screen, T4-years | Sufficient deletions | At 25% higher price | Sufficient deletions then |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 80.860463 → 82.232432 | 1,618,065 | 3,223,085 | 883.882314 | 15,135 | 1,096.170993 | 18,770 |
| 82.232432 → 82.321928 | 1,591,069 | 3,169,437 | 92.186325 | 1,579 | 114.326821 | 1,958 |

The earlier modeled quota changes were 26,996 and 1,729. If the
actual fixed lists lose that many jobs, the first saves at least
692.69 T4-years at nominal rates and 480.40 under stress. The
second saves at least 8.79 nominally and its stress calculation
has a 13.35-year deficit. This is an alternative comparison of
the same depth changes. Adding these figures to the earlier
budget reductions would count the same benefit twice.

## Proof at every original checkpoint

Freeze the intended work queue after the original sieve and
selection. At most one candidate divisor needs checking for each
job. For a proposed q the [checker](gfn_discovery_compact42.py)
requires 1 < q < 2⁸³, a size bound proving q < Cᴺ+1 and
Cᴺ ≡ −1 modulo q. Thus q is a proper divisor regardless of
its primality. Missing and invalid certificates keep the job.
Repeated hits can earn at most one deletion.

For the first k intended jobs let D(k) count certified deletions.
The first k−D(k) retained jobs contain exactly the original primes
through k in their original order. This identity holds for every
placement of primes. A block that loses every job becomes empty.
Never fill its slots from a later block. The list may itself be
shorter than the intended maximum, in which case clip k to its
actual length before mapping the boundary.

Under the [existing incident assumptions](gfn_prefix_recovery.md#incident-and-retry-bounds)
the original checkpoint k provides at most 318k original intervals
and k terminal intervals. Keep the same 41 escalation pairs, retry
capacity and 12,000 terminal retries. Every shorter history fits
the old trial limits by padding unused positions with zeros. Thus
the old upper bounds on incident counts and overflow still apply.
The original nonnegative first-discovery weights multiply the
same prefix success indicators. The incident assumptions must
hold conditional on the screen, list and true flags, and the
added verification must fit its allowance. This argument uses
the original prime model only to quote an absolute score.

### Incremental price

The [predecessor calculation](gfn_discovery_parity_price.py) uses
W < 2³⁸¹ and a total power length floor(log₂(Cᴺ/(2W))). Every
eligible height is at least 332,192,807 bits. Use the conservative
332,192,424 steps, at most 9N−1 = 18,874,367 plain steps because
d = 512 attains the maximum valuation. This leaves 313,318,057
mixed steps, above the common discounted block of 312,013,152.
Every job has at least N−1 plain steps, covering the 1,048,234
plain steps with a discount.

The calibrated arithmetic allowance at these minima is
1,789,972.237093 seconds per primary. Differencing the two
[existing bills](gfn_discovery_height_blocks.py) at n and n−1
with fixed grants adds setup, primary overhead and boundary
charges. Pilot and integration allowances fall by at least
1,842,973.528402 and 1,844,086.550738 seconds per deleted test.
Subtract the smaller saving from both upper bounds. The extra
bill for w windows in seconds is

    w × .086546788 × 1.25² × stress + ceil(w/64) × .353919623 + 86400

with stress equal to 1 or 1.25. Divide by the smaller per-job
saving, round down and add one for a strict saving. Direct
arithmetic independently reproduced all four crossing integers.
These are sufficient counts under the tariffs. Actual machine
time can differ. Discovery preservation requires funding every
retained job. A hard budget set before observing deletions must
allow for a shortfall. In the zero-deletion case the entire
extension is extra expense. Comparing only favorable outcomes
would bias both price and success probability.

## Measured controls

In the [reduced-power trial](gfn_discovery_yield42.md#results)
the 12→14-bit screen shortened the two lists from 134,349 to
115,275 and from 130,671 to 112,416. Every one of the 9,093 and
4,541 primes was retained. The checker also exercised every prefix
of all 9,840 lists of lengths one through eight over three states
(certified composite, other composite, prime).

At target size, start with 3,692,511 actual 41-bit survivors.
For each extension take q through floor(2^(41 × new bits / old bits)).
Use the originally proposed count and sort key. Compare this
shorter **observed** interval with what would be required at depth.

| Starting order | Upper q | Struck in full population | Struck in intended prefix | Prefix removal rate | Prefix left | Difference vs modeled deletion count |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bit length | 3,561,573,044,953 | 62,226 | 27,486 | 1.698696% | 1,590,579 | +490 |
| Power price | 2,268,100,578,394 | 3,822 | 1,673 | .105149% | 1,589,396 | −56 |

These are subsets of the [known 88,796 eliminations](gfn_discovery_field_forecast.md#result-on-the-held-out-band).
They overlap in 1,605 cells. There were 62,756 and 3,825 strikes
on previously live cells before deduplication. Independent reverse
joins matched both partial masks and both prefix counts. The first
comparison clears both projected expense thresholds. The second
clears only the nominal threshold and retains 56 more jobs than
the modeled quota. Maintain the 82.232432-bit projection.

The retained counts at original gaps 0, 250, 500, 1,000, 2,000,
4,000, 10,000, 25,000, 50,000, 100,000, 200,000, 400,000 and
800,000 are as follows.

~~~text
Height 1590579 1590334 1590085 1589593 1588607 1586644 1580753 1565990 1541412 1492240 1393926 1197352 804147
Price  1589396 1589146 1588896 1588396 1587396 1585399 1579408 1564417 1539444 1489495 1389609 1189817 790234
~~~

### Reproduction

Run `python -B gfn_discovery_compact42.py` with the
[offline prefix](gfn_discovery_prefix42.md#reproduction). The first
and final M4 checks used 8.90 and 8.07 CPU seconds. Final wall
time was 8.27 seconds and peak RSS was 386,760,704 bytes. Direct
checking and compaction took .044 and .008 CPU seconds. The
in-memory [reverse-join check](gfn_discovery_field_reverse.cpp)
took 12.49 CPU seconds with 280,723,456 peak bytes. All local,
zero GPU time. The 43-bit band remains available.

## Follow-up protocol before the late sign sample

Use the larger extension. On 2¹⁸ proposals with Python Random
seed 202612220822 draw k uniformly in [K0,K1) with K0 and K1
the original and proposed window counts times 2²². Use a second
draw randrange(k) < K0 to retain it. Require a certified prime
q = 1 + 2²²k. Count compatible signs (C/q) = (−1)^k for every
canonical cell, including all 5,801,814 before any sieve. Share
proposals across the entire panel. Use the smallest hit count
and a Poisson Chernoff upper-tail test with exponent 27 to
lower-bound the minimum harmonic mass. Check this independently.
These draws inspect signs only. Do not open further outcomes.

Freeze the 80.860463-bit queue before the extension. Use the
42-bit cost order and round the last rank up to the next already
certified rank in the [22-rank sample](gfn_discovery_prefix42.md).
Fund 1,618,165 original jobs with all the original retry grants
for that quota. Cap the shortened list 20,000 positions below it.
If there is excess after verified removals, choose uniformly which
excess jobs to omit, preserving order. Charge the risk of losing
the first prime by the expected excess divided by the cap. Test
the bound using pair collisions within each five-set, conditional
on the shallow history under the existing higher-coordinate model.
Check exact loss inequalities on small lists. Preserve the
current .500088989126348 modeled delivery at nominal density,
charge the extra sampling and compaction day, retain a separate
day for prefix sampling, and test both late prices against a
matched shallow policy. Require lower cost at both prices.
Use this as a robustness check on deeper screening, giving no
additive gain against the current conditional price.

## Capped result

At nominal prices the capped plan trims **278.26 T4-years**
from a matched shallow comparison, or 65.97 at a 25% higher
late screening rate. It warrants 1,598,165 primary tests, 19,901
fewer than the comparison. The [standard projection](gfn_discovery_prefix42.md)
costs 436.32 years less and assumes the prime calibration at
82.232432 bits. The calculation here uses the 80.860463-bit
calibration and a separate bound on losses from limiting tests.

| Plan | Primary limit | Retry grants | Nominal years | Higher screen price | Modeled delivery |
| --- | ---: | ---: | ---: | ---: | ---: |
| Matched shallow | 1,618,066 | 3,223,087 | 96,465.071740 | 96,598.663089 | .500089006078 |
| Shallow list before extension | 1,618,165 | 3,223,284 | 96,470.933724 | 96,604.525073 | .500110267089 |
| Capped extension | 1,598,165 | 3,223,284 | 96,186.809898 | 96,532.689926 | .500108275835 |

One less job in the first row gives .500088791316, below the
.500088989126 target. Both starting plans use 17 blocks with
the last rank rounded up to 3,591,155. Each required rank
is covered by the [existing sign sample](gfn_discovery_prefix42.md#survival-calculation).
Its bound also covers the shallower cutoff by monotonicity.

The capped cost adds the separate extension charge to the second
row and subtracts the smaller per-job allowance for 20,000 tests.
For any short initial list, complete it mathematically to the
original quota with the cheapest unused ranks as in the
[distinct-cost proof](gfn_discovery_height_blocks.md#charging-distinct-work).
At least 20,000 slots of that padded list are unpaid. All cost
terms for grants, proof and verification remain in the bill.
The first-to-last changes are .288459% (1.002893×) nominally
and .068296% (1.000683×) under stress.

### What was measured

Of 262,144 proposals, 156,563 passed the K0/k filter and 5,638
gave certified primes. The [sampler](gfn_discovery_compact42_cap.py)
combined Jacobi signs by XOR and counted compatible positions
across all 5,801,814 cells. Counts ranged from **2,615** at
flat index 2,567,946 to 3,013, summing to 16,355,397,356.
An independent Euler-power calculation matched the full array
and the ordered proposals. This sampled necessary signs only.
The additional actual eliminations at full depth are unknown.

Write λᵢ for the sum of 1/k over compatible progression primes
in the extension for cell i. Its probability of a hit in one
proposal is λᵢ K0/(K1−K0). Multiplicities are retained. Assume
independent draws with replacement. The deterministic cell with
the lowest true λ is fixed before sampling. Its sample count
is at least the observed minimum h. For that one cell invert
the upper-tail Chernoff bound with deviance

    h log(h/L) − h + L ≥ 27,    L < h.

The largest qualifying integer L is 2,257. The deviances at
2,257 and 2,258 are 27.000173 and 26.841812. The single bound
for the true minimizer implies λᵢ ≥ (K1−K0)L/(K0 × 262144)
= .0136743433… simultaneously for the panel with failure
allowance exp(−27). This uses a single range fixed in advance.

### From signs to the chance of missing a prime

First condition on the signs, shallow history and intended
list before the additional outcomes. Leave the true prime
flags random at this step. In the [higher-coordinate model](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets),
a compatible prime strikes with probability 1/k independently
across moduli. The removal probability for each job is at
least 1−exp(−λᵢ) ≥ .0135812742. This step assumes complete
screening and verification subject to the original fault
allowances. False reports are checked directly. A missed strike
outside the allowances would need a further debit.

Let T be the actual original length and X its number of removals.
If T ≤ cap the extension loses zero jobs to overflow. Otherwise
the conditional mean μ of X is at least 21,705.11708 from
cap × .0135812742. Distinct five-sets give pairwise independence.
Within a five-set the covariance of two deletion indicators equals
that of their survival indicators. Telescope the difference of
the joint survival product and the product of its marginals.
The positive difference per prime is at most its simultaneous
strike probability. There are two ways to bound that sum.

* With fresh independent higher coordinates for the odd primes
  of the multipliers d, the [existing index bound](gfn_discovery_parity_price.py)
  gives at most 3/k² per prime, hence at most 3/(K0−1) in total.
* With the actual multiplier translations fixed, simultaneous
  strikes on the same five-set require q dividing dᴺ−eᴺ. For
  distinct d,e < 2¹⁰ this nonzero difference has fewer than
  2¹⁸ distinct prime factors above 2⁸⁰. Each contributes at most
  1/K0 to the joint probability under the model.

Use the larger bound times 25,642,389, the sum of squared
multiplicities for the whole 42-bit population. Thus
Var(X) ≤ μ + .000012845. With r = T−cap ≤ 20,000 use

    max(r−X, 0) ≤ (X−μ)² / [4(μ−r)].

The right-hand expectation bound decreases as μ increases and
increases with r. This gives **at most 3.182350 expected omitted
jobs** after all certified deletions. Now condition on the
realized flags, screen and list. If T−X exceeds the cap,
uniformly omit the excess independently of the flag positions
and retain the order. The probability that a particular first
prime is lost is at most excess/cap. Charging this expectation
and the sampling allowance costs at most .000001991255 in
absolute delivery probability. The argument allows arbitrary
association between the omitted count and the true flags.

### Joint model for the two screens

The shallow prime calibration and the later strikes must be
compatible. For each shallow job let sᵢ be its modeled survival
probability through just the extension. It is at least the
telescoping product over every k, (K0−1)/(K1−1) > .38636.
For the hypothetical prime process give a survivor independent
terminal probability p_shallow / sᵢ. This is feasible and
restores the old marginal. The terminal model remains a
substantive assumption about the true candidates.

With random multiplier coordinates, the original replacement
debit 3/(K0−1) covers the [one-gate comparison](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time).
With fixed translations the pair witnessing a joint event can
change across gates. Take the union of possible exceptional
primes across all 1,830 multiplier pairs, then charge 1/k²
at every other gate. The replacement debit becomes at most
1830 × 2¹⁸/K0 + 1/(K0−1) = 9.1670 × 10⁻¹⁰ rounded up.
The capped score with that larger debit is .500108274918.
Use the original ranks for recovery in either case.

### Independent checks and resources

Run `python -B gfn_discovery_compact42_cap.py` with the
[offline prefix](gfn_discovery_prefix42.md#reproduction).
The final run took 9.90 wall seconds, 9.72 CPU seconds and
369,213,440 peak resident bytes on an M4. Sign sampling and
counting used 1.07 CPU seconds. Earlier runs used 8.41 CPU
seconds before correcting a missing window argument and 9.66
for the random-multiplier check. The independent sign replay
used 2.78 CPU seconds after a 2.22-second array-layout check.
An independent fee and integer-sum replay used 8.74 CPU seconds.
The price crossings, allowances and debits matched. Controls
checked 384 small inventory/count/cap combinations by enumerating
all omitted subsets, plus the pointwise excess inequality.
No acceleration hardware or full-depth sieve was used.
