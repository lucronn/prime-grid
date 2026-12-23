# Funding shorter generalized Fermat tests in blocks

## Protocol before comparing costs · December 22, 2026

The [last measured rates](gfn_discovery_preheat.md#cost-decision)
fund every primary at the largest of 61 arithmetic prices in
the pilot. The other charge uses the most expensive distinct
jobs in the 32-bit grid, plus larger integration fees. Test a
policy that gives early blocks a lower maximum bit length and
spends part of the resulting budget on a deeper common screen.
Use the same constant prime floor at height H = 333,192,839
and the same survival and incident model. A first independent
enumeration of the existing 41-bit mask puts the largest actual
height at 332,825,253. It also puts the average of the 1,619,814
largest heights near 332,463,711. That leaves about 100 T4-years
of primary arithmetic between these two extremes.

* Sort the 3,692,511 unique shallow survivors by increasing
  physical bit length, then row-major cell index. Verify all
  heights against an independent computation. Use only the
  observed 41-bit panel and the [existing harmonic sampling
  event](gfn_discovery_parity_depth.md#evidence-for-the-common-supply).
  Preserve the unopened 42-bit band.
* For each consecutive block of 100,000 slots or final partial
  block ending at t, use the shortest j shallow entries with
  \(j\exp(-A/j)\ge t+50,000\), where A is the existing upper
  bound on total negative log survival. Admit the shortest
  remaining eligible survivors in order of height, leaving
  empty slots if necessary. Compress the resulting list before
  execution. Verify the expected shortage debit simultaneously
  over blocks with the fourth-moment bound. Check all small
  binary screens including ties, shortages, overlapping lists
  and empty blocks. Require a counterexample to treating the
  final prefix's shortage alone as the whole policy's loss.
* Charge the pilot at the maximum allowed height in each block.
  For integration use the most expensive distinct allowed ranks,
  with the same height ceiling on arithmetic. Retain every
  overhead, retry, screen, proof, replay, integration and audit
  charge from the three verified reports. Add a T4-day to cover
  the extra sort and selection. Include the prior 299 spans
  in the primary comparison. Compare with the original policy
  at the same depth and prices. Report a separate comparison
  against the best unrestricted-order sum bound at 41 bits.
* The primary window count is \( \lceil17W/16\rceil \) for
  \(W=117,429,180,625\). Check W and \(\lceil9W/8\rceil\)
  too. The first increment should cut about 1,750 full tests
  while staying close to the [price minimum](gfn_discovery_depth_floor.md).
  Require at least 1,500 fewer funded tests and 20 T4-years
  lower total projected price at all three matched delivery
  scores to prefer it to the current plan. Repeat with the
  earlier higher screening tariff and a separate 5% increase
  in arithmetic costs. Require positive savings at nominal and
  .99 density in the combined stress. Check neighboring quotas
  and have a second reader independently reconstruct the bill.
* If fewer tests cost more than the same blocks at W, report
  that tradeoff. Treat inverse-height prime probabilities as
  an additional sensitivity and give them zero credit in the
  primary comparison. No new device timing or discovery claim.

## Follow-up before the exact phase comparison

The height blocks at 17W/16 passed both gates. The nominal
integration bound was 97,661.934990 T4-years. Using the
41-bit heights for an unrestricted distinct list at the old
depth already gave 97,677.651059. Separate tightening the
price of the original list from the effect of selecting a
different list. Replace the height surrogate by exact phase
lengths at the same calibrated prices. The K discount is
constant and the proof lengths are known before the deep
screen. Use the same block sizes, deadlines, tie rule and
score. Verify all three rates against a second implementation.

* Price the exact maximum over distinct 41-bit jobs without
  any order restriction, the block-restricted maximum, and
  the minimum possible distinct work if a perfect earlier
  screen supplied every desired job. Compare at the same
  quota and depth, including the integration premium. Report
  the potential remaining price reduction from ordering
  at that quota. Keep the height method if ordering by exact
  price saves less than five further years at any density.
* For a realized comparison, take the 41-bit flags as given
  and simulate dispatch of the nominal primary quota directly
  from those flags, with row-major, height and exact price
  order. Count the arithmetic and the different individual
  choices. This retrospective exercise has surplus candidates.
  It measures a different selection opportunity from the
  unobserved post-screen inventory. Charge zero campaign
  savings from this diagnostic. Verify the pre-existing
  32-bit phase charges and the revised 41-bit costs together.

## Decision

Use **1,618,065 primary slots and 3,223,085 retry grants** at
124,768,504,415 common windows in the nominal model. At the
calibrated rates, the larger of the two budgets is
**97,661.934990 T4-years**, a reduction of 59.031588 years
(.060408%, 1.000604×) from the [previous conditional
estimate](gfn_discovery_preheat.md#cost-decision). This buys
50.008879% modeled delivery and removes 1,749 full tests from
the quota. The model charges the extra early selection day and
102.188664 more T4-years of screening. It uses the previous
device rates throughout. The reduction from the earlier
112,524.691365 T4-year GFN estimate is now 13.208440%.

Most of the difference comes from provisioning for shorter
jobs. At the original quota and depth, charging the most
expensive possible distinct jobs in the 41-bit pool with
integration fees and one extra day already gives 97,674.851547
years. The new policy beats this tighter comparison by
**12.916557 years** (.013224%). These are work budgets.
Elapsed time for the new policy remains unmeasured.

## Which candidates fit

The [block driver](gfn_discovery_height_blocks.py) rebuilds the
[41-bit population](gfn_discovery_parity_siblings.md#direct-check)
in its original row-major order. For \(N=2^{21}\) and \(C=xy\)
the physical bit length is
\[
 B=1+\lfloor N\log_2(x)+N\log_2(y)\rfloor .
\]
The base is even so adding one to its power preserves the
bit length. The two terms rounded down at scale \(2^{32}\)
leave less than two units of error. The largest summed low
limb is 4,294,966,766. The interval therefore fixes every B.
An independent binary-squaring calculation agreed on the
ordered array. Its minimum, maximum and sum are 332,192,807,
332,825,253 and 1,227,248,291,803,889. The row-major little-endian
32-bit SHA-256 is
`2423cee1d27b49a05c5639989e8523b3d8899dcd2592eef9335c761fc76157ac`.

Let \(s_i\) be the conditional probability of passing the
remaining common screen for shallow survivor i. On the
[previous sign sampling event](gfn_discovery_parity_depth.md#evidence-for-the-common-supply)
\[
 \sum_i -\log s_i \le A =
 \frac{3692511\cdot524288\cdot42\cdot18223}
      {524287\cdot1048576}
 = 2695205.46382611\ldots
\]
The sampled range contains all three proposed cutoffs. All
summands are nonnegative. Any predetermined j rows therefore
have expected survivor count at least \(m(j)=j\exp(-A/j)\)
by Jensen's inequality. The same single event covers every
prefix. This uses the assumed distribution of higher coordinates
given the actual signs. An aggregate survivor mean alone would
give a much weaker prefix bound.

For each block ending at t, let \(J_t\) be the first j with
\(m(j)\ge t+50000\). The nominal first 100,000 slots admit
shallow ranks through 1,264,356 sorted by increasing B. The
first 1.6 million end at rank 3,535,996. The last 18,065 slots
end at rank 3,557,943, at most 332,612,558 bits per test.
Every retained candidate must pass the full common screen.
A single sort of the 41-bit inventory suffices.

Write \(S_j\) for actual deep survivors through rank j. At
the end of a block of b slots the number selected is
\(F_t=\min(F_{t-b}+b,S_{J_t})\), starting at zero. The list
consists of that many shortest survivors. Empty slots expire
when their block closes. Thus
\[
 n-F_n=\max_t(t-S_{J_t})_+.
\]
For example, one slot restricted to rank one followed by one
slot allowing ranks through three, with flags 0,1,1, fills only
one slot despite two total survivors. The driver checked 13,832
small binary screens on tied lists with arbitrary nondecreasing
admission limits for three slots. In 1,711 cases the last
shortage alone was insufficient. Two full-size synthetic checks
covered full admission and an empty initial block.

Restricting the [five-set moment argument](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
to a fixed prefix decreases the multiplicity sums in its bound.
Each count therefore has fourth centered moment bounded by
\[
 M_4=\frac{3\cdot26824607^2+3630021647}{16}
     +\frac{4652\cdot26824607^2}{2(524288-1)^2}.
\]
For gap g, the maximum of \((x-g)_+/x^4\) on positive x
occurs at \(4g/3\). With g = 50,000 the expected shortage
of a block is bounded by \(27M_4/(256g^3)=.113836765\)
rounded up. Bounding the maximum by the sum gives at most
1.935225 lost slots for 17 blocks, or 2.049062 for 18.
These bounds allow arbitrary dependence between the blocks.

Compress the selected list before the [13 recovery
checkpoints](gfn_prefix_recovery.md#first-prime-distribution).
For any such prefix of length k, the available fraction is
at least \(F_n/n\) since \(\min(k,F_n)/k\ge F_n/n\).
Concavity of \(1-(1-p)^k\) gives the fill chord in the existing
calculation. Use \(p=1.781072417990198\,\rho b/333192839\)
with \(b=44+\log_2 W'\) at each proposed window count \(W'\).
The same late-gate error \(3/(2^{22}W'-1)\) is charged once
because the prefix weights are nonnegative and sum to at most
one. The fixed .0030142203 debit, incident assumptions and
original retry rule all apply. Sorting uses only information
known before the post-screen prime outcomes.

## Charging distinct work

Write \(a_i\) for nondecreasing cost and \(D_i\) for the last
eligible rank of slot i. The pilot charges \(\sum_i a_{D_i}\).
For integration set \(r_{n+1}=3692512\) and walk backwards,
\(r_i=\min(D_i,r_{i+1}-1)\). Since \(D_i\ge i\), these are
feasible distinct ranks. Any other sorted full assignment
has each rank at most \(r_i\) by backward induction. For a
partial assignment, insert the lowest missing ranks until
it is full. At each i, either at least i ranks at or below
\(D_i\) are present or all inserted ranks were below \(D_i\).
In the latter case those insertions cover all original holes
through i. Therefore the sum on the reverse walk also covers
the actual partial list. The exhaustive small controls attain
the maximum in every case.

The 299 covered spans and their signed discount are identical
for each funded primary. Its total number of power steps is
bounded by B, with at least \(2^{21}-1\) plain steps at a
cheaper rate. With S rates m and u for mixed and plain, charge
\(mB+(u-m)(2^{21}-1)\) ms before the discount. For the nominal
schedule the pilot and distinct sums of B are 537,876,249,760,270
and 537,864,461,729,268. At a separate 1,618,070-slot control
both sums matched an independent reconstruction exactly.

An independent calculation gives the following price in seconds
for a height sum L, n slots, R retry starts and the new window
count. Coefficients are rounded here. The driver uses decimals
at 60 digits and rounds up the two measured K rates.

\[
 6096391779.32259738 + .439390478066037736(W'-2^{26})
 + .005451383687508 L + j n + r R .
\]

| Tariff | j seconds | r seconds |
| --- | ---: | ---: |
| Pilot | 32,525.6118814181 | 10,714.1723453408 |
| Integration | 33,638.6342173941 | 10,720.2362351294 |

All 18 bills matched to six decimal T4-years after dividing by
31,557,600. The price includes setup, export, restore, redraws,
premium retries, proof, 164 independent replays and audit. The
first failed timing run still contributes to the adverse rates.
The new [signed variant](gfn_discovery_signed_branch.md#cost-decision)
has zero credit.

## Matched results

The table uses W = 117,429,180,625 and rounds fractional window
counts up. The new depths are 80.8604628413 and 80.9429250015
bits. Each row matches or exceeds the corresponding old score
before rounding. Independent reconstruction of all nine pairs
of adjacent quotas agreed. At nominal 17W/16, one slot less
gives .500088576553627, the target is .500088714358717 and
the new score is .500088791316051.

| Relative density | Windows | Primaries | Retry grants | Pilot years | Integration years | Years saved vs previous price |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | W | 1,619,817 | 3,226,567 | 97,607.751060 | 97,663.461821 | 57.504756 |
| 1 | 17W/16 | 1,618,065 | 3,223,085 | 97,606.283551 | **97,661.934990** | 59.031588 |
| 1 | 9W/8 | 1,616,417 | 3,219,810 | 97,610.969831 | 97,666.565264 | 54.401314 |
| .99 | W | 1,636,180 | 3,259,084 | 98,575.897623 | 98,632.144150 | 57.493090 |
| .99 | 17W/16 | 1,634,410 | 3,255,567 | 98,573.357687 | **98,629.547831** | 60.089409 |
| .99 | 9W/8 | 1,632,745 | 3,252,258 | 98,577.030789 | 98,633.167796 | 56.469444 |
| .95 | W | 1,705,852 | 3,397,537 | 102,699.258312 | 102,757.238631 | 56.900004 |
| .95 | 17W/16 | 1,704,007 | 3,393,870 | 102,692.261068 | **102,750.178069** | 63.960566 |
| .95 | 9W/8 | 1,702,270 | 3,390,419 | 102,691.657718 | 102,749.514204 | 64.624431 |

The preregistered 17W/16 schedule passes at all three densities.
At .95 density the deeper 9W/8 schedule is .663865 year cheaper.
The nominal choice assumes about one prime in 2,313,545 screened
candidates. At the fixed nominal quota and 99% or 95% of that
density, delivery falls to **49.660148% or 48.240574%**. The
larger quotas in the table pay to restore the prior targets.

| Relative density | Fewer 17W/16 primaries vs old W | Years saved with higher screen fee | With 5% slower powers | Both stresses |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,749 | 47.117715 | 69.804300 | 57.890427 |
| .99 | 1,767 | 48.175536 | 70.942376 | 59.028503 |
| .95 | 1,842 | 52.046693 | 75.123734 | 63.209861 |

The higher screen fee uses 5,350/4,800 in place of 5,350/5,300
and adds .349272920 seconds per batch of 64 late windows. Each
stress also applies to the original plan. Both schedules pay
the same replay provision. The arithmetic stress scales primary
and retry work including the covered steps.

**Where the deeper screen stops paying.** Keeping the height
blocks fixed, increasing W to 17W/16 saves just 1.526832,
2.596319 and 7.060562 years at the three densities. The
nominal tie is .445955544211 seconds per late window, 1.494%
above the .439390478066 charge. The higher screen tariff
makes the original W cheaper within the new policy by
10.387041, 9.317554 and 4.853311 years. This makes a matched
measurement of the 5,350-key screen more informative for depth
selection than another small adjustment of the primary quota.

**Additional assumption.** If the prime calibration could
be applied at the longest observed height 332,825,253 in
place of H, the nominal quota at 17W/16 would fall to
1,616,280 and the price to 97,556.266570 T4-years. This
requires a stronger marginal floor. The present experiment
provides no new prime frequencies.

## How much does the ordering itself save?

The [phase reader](gfn_discovery_parity_rates.py) now exposes
the mixed and plain lengths of each row to both the historical
histogram and the new ordering. Subtract the constant charge
of 332,000,000 mixed steps before sorting by exact prices at
a scale of \(10^{12}\) per ms. All signed keys fit in 64 bits.
Sum low and high 32-bit limbs separately. An independent
calculation with a different log scale and a direct total
exponent formula matched the four sums at each of the three
17W/16 quotas, including all twelve decimal places in ms.
The row-major price-key SHA-256 was
`b1fdebe6830cc4d40287289bb4a259e816b08383660bc1830cca5f44944a9eae`.

| Density | Most expensive n, free order | Exact price blocks | Cheapest n if available | Further saving vs height blocks |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 97,673.583374 | 97,659.113372 | 97,617.699072 | 2.821617 |
| .99 | 98,640.420325 | 98,626.698113 | 98,584.444066 | 2.849718 |
| .95 | 102,757.170523 | 102,747.206974 | 102,700.878953 | 2.971095 |

The three price columns include the same integration premium,
quota, retry fees and 17W/16 screen. The optimistic column
grants the full cheapest list even if some of its members
are eliminated later. Each extra saving is below the required
five T4-years, so retain height blocks. At fixed nominal count
and tariff even perfect availability of the cheapest distinct
jobs could save at most another **44.235918 years (.045295%)**
from the adopted budget by list ordering alone.

For a retrospective check with all 3,692,511 shallow survivors
available, take 1,618,065 jobs directly. Relative to row-major
order, height order reduces arithmetic by the equivalent of
29.070867 T4-years at the calibrated rates. Switching again to
exact phase prices changes 69,818 choices and saves only
.221714 further T4-year. The exact-price list replaces 927,942
members of the row-major list. This exercise uses the observed
41-bit mask. The deep-screen supply, sustained rates, prime
density and first-success distribution are still conditional.
The last verified device path was 4,780 of 332,504,890 steps
on a [known composite timing input](gfn_discovery_parity_inventory.md#measured-inventory).

## Reproduction and resources

Use the [offline Python environment](gfn_direct_sass.md#reproduction)
and the [archived receipts](gfn_discovery_preheat.md#receipt-and-reproduction).
The driver verifies the pinned 41-bit mask, reads the original
sampling bound, reproduces the old prices and compares the
new budgets. The selector accepts a Boolean vector in 41-bit
row-major survivor order and returns indices into that vector.
The actual deep-screen flags are still unknown.

~~~sh
python -B gfn_discovery_height_blocks.py
python -B gfn_discovery_parity_rates.py
python -B gfn_discovery_preheat_t4.py --verify 335d60e406e24de2b0915026aa6afd1e
~~~

| M4, low priority | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Height-only comparison | 8.80 | 9.95 | 280,068,096 |
| First combined comparison | 8.44 | 8.53 | 420,823,040 |
| Pinned combined comparison | 8.63 | 8.74 | 421,724,160 |
| Original rate controls | 4.00 | 4.02 | 173,064,192 |
| Original three-receipt replay | 3.10 | 3.14 | 131,186,688 |

The first attempt to reuse the split-limb sum on 32-bit
heights stopped on a NumPy conversion error before pricing.
Widening to 64 bits before masking fixed it. That attempt
used 5.78 CPU seconds. Independent height and phase checks
used 6.17, 6.34 and 6.71 CPU seconds. The separate density
sensitivity used 1.22 CPU seconds. On the pinned pass,
computing and sorting all heights took .22039 seconds.
The 42-bit outcomes stayed sealed. No GPU time or Colab
spending was used in this experiment.

