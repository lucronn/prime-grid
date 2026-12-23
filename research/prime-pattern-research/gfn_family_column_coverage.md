# Extending the faster kernels to complete spans by candidate

## Protocol · December 22, 2026

The [current plan](gfn_family_column.md#cost-at-comparable-odds)
credits 298 complete mixed spans and one plain span per primary.
The [simultaneous guarantee](gfn_discovery_joint.md#simultaneous-span-bound)
gives 315 spans but the weakest mixed and plain counts occur at
opposite ends of the family. The new mixed saving makes the
distribution of those spans matter. Use staged columns on the
eligible mixed steps and the preheated K on eligible plain steps.
Explore an extra mixed span when the total is at least 317 spans.
Keep the same phase boundary, interval starts and lengths, checks,
proof, recovery charges, retry tariff, candidates and order.

The early independent census found just two changed 42-bit extrema
and suggests a reduction near 105 conditional T4-years at the
315-span floor, with the repeated pilot bound becoming the larger
charge. Verify both bills before making a planning change.

* Compare both scalars of the actual linked K and staged code at
  both 41- and 42-bit endpoints of every multiplier. Reuse repeated
  plans and include both timing controls. Check short arithmetic,
  flow, typed memory operations, barriers, calls and local storage.
  Check the full difference of the two opcode histograms against
  the measured case. Investigate any change to this difference,
  flow or memory, or a 2% increase in virtual code size. Matching
  virtual code gives no independent hardware timing credit.
* Prove the interval count with the short-tail rule. Check the
  phase lengths for all 3,603,715 cells, all short remainders,
  both possible whole-span counts and boundary cases. Fit the
  exact mixed and plain steps to the existing arithmetic budget.
  Price only full intervals after the first in each pure span.
  Exclude the transition span and extra tail intervals.
* Keep the 42-bit cell order and all sampled rank limits. The
  adjusted costs can be out of order. Recompute the maximum
  repeated cost at each deadline and the maximum simultaneous
  cost of distinct jobs. Verify with exhaustive small problems,
  old undiscounted sums and an independent nominal calculation.
  Require a saving on both branches at all three densities and
  repeat the 14 nominal cutoff comparison. Check weakest absolute
  timing transfer, loss of staged savings on the additional
  intervals, and no additional transfer.
* Use one low-priority CPU thread with the existing 41- and
  42-bit inputs. Keep the reserved data sealed. The experiment
  tests a schedule and conditional work allowance. Actual
  speed across the 61 multipliers still requires device evidence.

### Follow-up before the d = 512 check

Both calculations put d = 512 at the repeated maximum in every
nominal block. Stress this dependence by reverting all of that
multiplier's accelerated mixed intervals to K, then by withdrawing
only its extra plain savings. Test the effect on both price
branches. Bound the total difference for any *same* fully filled
list, respecting the distinct rank constraints before and after
the switch. This separates an actual timing assumption from a
change in which upper bound wins. Bound any further gain from
accelerating omitted primary steps at the same two rates.

## Result · December 22, 2026

Use **93,923.732479 conditional T4-years** for a .500089126765061
modeled chance of discovery and proof. This is 109.272024 fewer
T4-years than the 299-span policy, a reduction of .116206%
(1.001163×). The change comes from applying the existing measured
rates to more full intervals. The two sustained staged trials ran
on one known composite at d = 484. Throughput across the family
and over whole tests is still an assumption.

### Complete intervals

Let L = 2²⁰, N = 2L and s be the exponent of 2 dividing d.
For C = dS, the odd proof sides have product H. The total number
of squarings is floor(log₂(C^(N−2) d² / (2H))). The [coverage
calculation](gfn_family_column_coverage.py) evaluates this expression
with 224-bit interval arithmetic. Each axis rounds down at 32
fractional bits. No sum reached the last bin before a bit boundary.
Every one of the 3,603,715 derived prices agreed with the archived
key from the separate mixed and plain formula.

| Whole spans b | s = 1 | 2 | 3 | 4 | 5 | 9 | Total |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 316 | 1,250,730 | 636,982 | 330,946 | 148,295 | 123,364 | 18,669 | 2,508,986 |
| 317 | 551,149 | 272,807 | 133,415 | 71,361 | 47,220 | 18,777 | 1,094,729 |

For total length bL+r with 0 ≤ r < L the plain suffix is
2sL−1. The mixed prefix is (b−2s)L+r+1. Take b−2s whole mixed
spans and skip the following span. There remain 2s−1 full
plain spans plus the tail. If r lies between 1 and 1,537 the
last full span and tail split into two almost equal spans,
both entirely plain. Each half retains at least 341 intervals
after its first interval. Together they provide at least the
682 intervals credited for one complete plain span. The check
covers all 1,537 exceptional sizes and 60 boundary cases.

After excluding the leading interval of each span, use staged S on
(b−2s) M mixed steps, M = 661 × 1,584 = 1,047,024, and K on
(2s−1) P plain steps, P = 682 × 1,537 = 1,048,234. Staging
uses the same folded bank for the duration of one launch. The
earlier allowance covers the parity copy for odd plain intervals.
Each job therefore admits 315 or 316 span equivalents. Grant
no extra saving on retries, the transition or other partial work.

With the previous mixed and plain rates m, p and the staged mixed
and K plain rates u, v, the additional saving in milliseconds is

~~~text
(b − 2s − 298) M (m − u) + (2s − 2) P (p − v)
m = 5.451383687508       p = 5.423939039535
u = 5.386190571241010 × 11894915517 / 12102613775
v = 5.350468649519841
~~~

The formula retains the [original setup and boundary peaks](gfn_family_column.md#cost-at-comparable-odds).
For the same fully filled nominal list, minimizing and maximizing
the sum of these savings gives **116.288998 to 134.390481 T4-years**
rounded outward. A further extension to every omitted step can
cover fewer than 2L + 316 × 1,552 = 2,587,584 steps per job.
Even granting the larger rate difference on all of those steps
adds at most 20.451067 T4-years. Retire finer interval packing at
these rates.

### Two price ceilings

Keep all [sampled ranks and supply assumptions](gfn_discovery_prefix42.md).
Subtract the new saving from each original key in place. Round
the discount down to a 10⁻¹² ms tick per job. This increases
either bound by less than 5.4 × 10⁻¹⁷ T4-years even at .95 density.
Costs cease to be sorted. For the pilot charge each block at
the largest adjusted price through its deadline.

For the distinct fee branch consider the consecutive bands between
deadlines. Starting with the last band, merge its prices with the
retained later prices. Keep only the most expensive jobs up to
the remaining suffix capacity. Every element of the current band
is eligible at every later deadline. If a later job gets dropped,
the retained higher-priced set can replace it subject to the later
capacities, since only current-band jobs entered during the merge.
Removing any further jobs from the retained suffix preserves its
upper constraints. Equivalently, the best achievable cost for
each permitted suffix size is the corresponding top sum in this
multiset. This proves the rule by backward induction. Unfilled
lists extend to the full quota because every prefix has enough
positions and physical prices are positive. Some centered keys
are negative. The common price origin is restored after selection.

Exhaustive tests covered 2,476,440 small dispatches including
ties, empty bands, shortages and negative centered keys. The first
version rejected consecutive identical deadlines. Allowing an
empty band fixed that case. A separate forward calculation took
the most expensive available unused jobs at each ascending rank.
In units of 1/(10¹⁵ × 12,102,613,775) ms its exact nominal
centered sums were 10294073580870992338935683993446554840 and
−10566861696401595836385578260215115200. Both fell inside the
rounding interval of the reverse calculation.

| Relative yield | Primaries | Previous upper cost | Revised repeated | Revised distinct | Saving |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,313 | 94,033.004503 | 93,923.732479 | 93,913.879762 | 109.272024 |
| .99 | 1,598,296 | 94,965.239192 | 94,854.922639 | 94,844.771077 | 110.316553 |
| .95 | 1,665,597 | 98,891.253327 | 98,775.171389 | 98,765.258065 | 116.081938 |

The previous nominal repeated and distinct charges were
93,989.831069 and 94,033.004503. Taking the larger charge
changes which branch sets the budget. The 109.272024-year
reduction in the bound therefore differs from savings for a
fixed list. Among 14 nominal depths the 82.6875-bit screen
remains cheapest. The next is 82.625 bits at 93,924.768985
T4-years, 1.036506 years higher. Charging only the 315-span
floor gives 93,928.039619 T4-years.

### Transfer checks

The [linked endpoint sweep](gfn_family_column_extrema.py) regenerated
the archived d = 484 K and S translation unit with the correct
carry plan and field coefficients for each additional plan.
The 41- to 42-bit update changed only the maxima for d = 460 and
518, giving 124 different endpoints. Including the d = 538
timing control, 1,500 small integer squares checked 528,000
inverse words and 56,000 carry positions. Nearest rounding
without parity missed 4,050 corrections.

| Virtual sites per pipeline | Smallest | Largest | d = 484 |
| --- | ---: | ---: | ---: |
| K with scalar 1 or 3 | 2,548 | 2,553 | 2,549 |
| Staged with scalar 1 or 3 | 2,589 | 2,594 | 2,590 |

The 125 additional plans gave 250 scalar comparisons and 500
kernels. Every K-to-staged opcode histogram difference matched
its d = 484 counterpart, a net increase of 41 virtual sites.
Every role matched its original control flow and typed memory
signature. The maximum growth was four sites (.157% or less).
The combined signature SHA-256 was
`61928bef4ab2a3a09e98089484a0c515323e5b12291d6be8642d4b8f2ca1fbea`.
The ordered 42-bit endpoint digest was
`cf214043cd0e527ded56dadbafed1cb194b25c5821182b925d49b406655ba6db`.
Compiler register allocation, spills, intermediate candidates
and sustained device performance require independent checks.

The nominal repeated maximum uses d = 512 in all 16 blocks,
first with b = 316 nine times and then with b = 317 seven times.
The rank prefix contains just 37,368 such jobs. If all those
jobs revert to K for every eligible mixed interval, the same-list
loss is at most 34.208407 T4-years. The repeated branch can
charge this loss on every slot. Both the direct per-group
calculation and a separate reverse sum at 10⁻¹⁰ ms resolution
gave the prices below. In two blocks the maximizing b changes.
Checking both b values corrected an initial assumption that the
highest cost always occurred at the larger available b.

| Assumption | Repeated T4-years | Distinct T4-years |
| --- | ---: | ---: |
| K for all d = 512 mixed intervals | 95,372.225854 | 93,948.088168 |
| No extra plain gain at d = 512 | 93,985.516902 | 93,915.338867 |
| K on additional intervals only | 93,934.227225 | 93,976.793756 |
| No additional savings | 93,989.831069 | 94,033.004503 |
| Weakest measured absolute staged group saving | 94,344.835933 | 94,351.795409 |
| Weakest measured absolute staged pair saving | 94,374.147575 | 94,382.280043 |
| K on all eligible intervals | 95,380.321894 | 95,422.888426 |

### Reproduction

After the [prior receipt checks](gfn_family_column.md#cost-at-comparable-odds),
use the [offline single-thread prefix](gfn_discovery_prefix42.md#reproduction).
The linked compile and arithmetic run used 123.09 CPU / 126.44
wall seconds with 267,763,712 peak resident bytes. The final cost
replay used 12.02 CPU / 12.29 wall seconds with 410,501,120 peak
resident bytes. Independent and development checks were additional.
No Colab session or new GPU timing.

~~~sh
python -B gfn_family_column_extrema.py
python -B gfn_family_column_coverage.py
~~~

## Two physical controls near the d = 512 transition

The d = 512 rows contain 60,145 unique cells before screening.
At this multiplier, total length is floor((N−2) log₂ C + 17).
Search outwards from the first integer above the 317-span threshold
on each side. Require a proper divisor among the old 32-bit
progression primes and the first full-width power at step 28.
The following two composites exercise opposite schedules on
almost identical total work. Indices are zero based.

| Quantity | Below | Above |
| --- | ---: | ---: |
| Row, column | 54, 2661 | 1772, 862 |
| Decimal digits | 100,062,036 | 100,062,040 |
| Verified divisor | 985,661,441 | 754,974,721 |
| Steps relative to 317 × 2²⁰ | −4 | +9 |
| Tail | 1,048,572 | 9 |
| Eligible mixed, plain spans | 298, 17 | 299, 17 |
| Warm prefix (hex) | 142c0de6 | 1537c03a |
| Triplings per 1,584-step interval | 773, 800, 809, 803 | 771, 802, 786, 790 |

The second tail invokes the repartition rule. With H = 1 the
odd exponent is S^(N−2). Arb logarithms and directed MPFR powers
agreed on both exponent lengths and their first 6,365 bits.
An exploratory comparison between different libraries' integer
types failed until both used the same integer representation.
The separate control run passed 24 integer squares and all
four compiler comparisons. One control reached the previous
maximum of 2,553 K and 2,594 staged sites with both scalars.
It used 3.98 CPU / 4.27 wall seconds with peak 182,009,856 bytes.
These are known composites for future hardware controls only.

~~~sh
python -B gfn_family_column_extrema.py --boundary
~~~
