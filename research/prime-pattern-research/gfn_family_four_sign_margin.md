# How much can a faster signed carry pay for its screen?

## Protocol before calculating the frontier · December 24, 2026

Compare the optimized signed quadratic path with the optimized
scalar fourth-power path at **equal numbers of progression
positions**. Use the nominal width-stress scalar plan at 84.375
bits and the signed screen one bit deeper. Keep all calibrated
charges including proof and replay in the comparison. Test how
much room remains for new screening, extra verification and
arithmetic overhead. Separate this calculation from the
[priced family](gfn_family_intervals.md).

* Use the 38-bit stocks at weights 0, 1 and 2. Take low
  weights first after projected retention 38/85.375, check
  relative yields 1 and .99 against a common log rate per
  bit, and give the signed family the same delivery adjustment
  as the scalar control. Record the precise extra assumption
  needed for that normalization. Include an all-pass supply
  sensitivity. Check quotas on both sides and at equal prices
  give the maximum permissible extra cost in units of one
  complete scalar test.
* Rebuild the capacity of every primitive direction and
  every scale on the original signed grid before any screen.
  Check total and axis counts against the existing census.
  Even giving both signs on every edge, bound how many
  distinct powers must enter the existing grouped screen
  per progression prime to supply the quota. Give away early
  screening. Include full-table, favorable depletion and
  projected-retention cases. Check the degree bound by a
  dual inequality and small exhaustive examples.
* Price only the direction and scale squaring ladders.
  Grant free joins, inversion and memory traffic. Use the
  [prior service model](gfn_family_four_depth.md#what-if-setup-is-free)
  with its explicit cyclotomic GRH assumption, both reserves
  and a 5.12 trillion word-product/s ceiling. Also show the
  raw lower charge. Derive a frontier for the signed/scalar
  ratio under matched prices and a required reduction of
  the grouped schedule. Cross-check the analytical direction
  with exact fractions and a second price reconstruction.
  No use of host timing ratios as device speedups.
* Run on a single low-priority M4 thread, offline, with
  standard-library arithmetic and the published geometry.
  Leave all later outcomes and accelerator sessions alone.

### Follow-up before testing dynamic removal

The fixed-table calculation leaves open whether dropping
directions as their last candidates disappear could make the
grouped ladders cheap enough. Give an adversary the final
survivor list at every prime. In this sensitivity assume
independent later survival across distinct unsigned geometries,
arbitrary dependence within one sign pair and probability at
most 38/85.375 per entering sign. Use a degree threshold and
an upper bound on the expected excess above it, followed by a
bounded-differences tail of at most exp(−27) per axis and
yield. Choose integer thresholds 1 through 128 on directions
and 1 through 4,096 on scales, using only the raw geometry.
Check both the excess estimate on small pairs and a second
calculation at the winning thresholds. Keep all cuts and
prices from the original comparison.

## The cost that can reverse the comparison

Assume one extra bit of cutoff at equal progression positions
and equal yield per bit. This allows the signed test to cost
1.1852% more per job if all other charges scale identically.
But with the present [grouped ladders](gfn_family_four_sign_recount.py)
on a fixed subset projected to supply the jobs, the signed
test has to be **at least 6.88% cheaper** than the comparable
optimized scalar test in the service model below. Even letting
the table shrink to just the final survivors still requires
**about 4.93% cheaper** under the additional thinning assumption.
These requirements already grant free lookups and ignore
several other costs of the screen.

The [42.220% elapsed reduction](gfn_family_four_sign_spans.md)
compares a signed implementation with its earlier version.
A family switch depends on the ratio between two optimized
implementations. The [earlier family comparison](gfn_family_four_sign_match.md)
used a different price assumption, two steps per visit and
round cutoffs of 85 and 86 bits. The 84.375-bit baseline here
uses a different quota, a funded delivery target and prices
for screening, verification, retries and proof.

## Comparison at the same number of divisor positions

For the scalar fourth power, divisors under consideration
have the form $1+2^{24}t$. The [signed norm](gfn_family_four_dual_norm.md#the-integer-and-its-progression)
requires $1+2^{25}t$. Take the same $W=356472542425$ windows
of $2^{22}$ positions for both. The cutoffs are $W2^{46}$
and $X=W2^{47}$. The latter is the first complete window
reaching 85.375 bits. Use the nominal depth ratio $683/675$
throughout.

The [funded scalar plan](gfn_family_four_roots.md#would-the-lower-price-eliminate-tests)
prices $J=1548532$ primary jobs, 3,084,904 retry grants
and modeled delivery .500089126765061. For the comparison
alone, suppose a signed job delivers $h=y\cdot683/675$
times the scalar log failure rate in magnitude at equal
height. Assume independent trials and that reaching the
scalar cumulative log rate also buys the same delivery
after allowing for shortages, faults, verification and
proof. Equivalently, demand $N=\lceil J/h\rceil$ signed
jobs. This last transfer requires the same or better
delivery calibration at that quota. The scalar survival,
incidents and proof calculations do not establish it for
the signed grid. The signed family has a separate
[two-curve proof](gfn_family_four_dual_norm.md#certificate)
and [verification procedure](gfn_family_four_sign_verify.md).
In particular the calculation gives a conditional target
for hardware and speed comparisons, without establishing
a signed discovery probability.

After the [38-bit screen](gfn_family_four_sign_window.md#results)
the three minimum-weight classes contain 1,298,928,
1,737,056 and 1,736,728 entries. Projecting a fraction
$r=38/85.375=304/683$ forward and rounding down separately
leaves 578,146, 773,155 and 773,009. Take the lowest
weight first. Compare matched signed/scalar ratios $R_k$
at each weight under a common scalar price, using the
weighted mean $R=\sum n_kR_k/N$. With equal job prices
and otherwise identical bills, the jobs spared column
also gives the maximum extra charge in scalar-job units.

| Yield y | N | $n_0$ | $n_1$ | $n_2$ | Jobs spared at parity | $J/N$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,530,394 | 578,146 | 773,155 | 179,093 | 18,138 | 1.011851850 |
| .99 | 1,545,853 | 578,146 | 773,155 | 194,552 | 2,679 | 1.001733024 |

The price inequalities also cover a different signed mix
at its actual $R$. For unequal scalar costs, divide the
signed bill for the exposed work by the number of signed
jobs and the matched mean scalar charge. Measuring a ratio
on primary steps alone applies only to that fraction of
the bill.

## How many grouped ladders must run?

Use the [independent guard](gfn_family_four_sign_units.md#revised-sufficient-guards)
for $k=0,1,2$. Represent an unsigned geometry as an edge
from primitive direction $(a,b)$ to scale $s$. It contributes
at most two signs. The [integer checker](gfn_family_four_sign_margin.py)
reconstructs the edges as intervals. It uses the
[height bounds](gfn_family_four_sign_horizon.py) and
$R_0=1087000$ as the upper real embedding. The ratio of
smaller to larger of $a,b\sqrt2$ is at most
$(R_0^2-H_{\min})/(R_0^2+H_{\min})$.
At $g=|a^2-2b^2|$ the lower endpoint satisfies
$s^2g\ge H_{\min}$ and $\delta^2s^2>g$, with
$\delta=2$ for even a and one otherwise. Use stride
$2/\delta$ so $sa$ is even.

Write $(a+b\sqrt2)^{32}=c+d\sqrt2$. The three squared
leading coefficients at scale one are $c,3c-4d,17c-24d$.
Use the smallest to propose a last integer s without the
predecessor debit. At that s the checker verifies the
actual guard with the debit for that weight. At $s+1$
even the relaxed best weight fails. Monotonicity gives
the whole interval. A difference array for each stride
then counts scale degrees. The two independent sums of
degrees both give **3,532,394** unsigned geometries, with
**92,951** directions, **73,267** distinct scales and
maximum scale 134,004, agreeing with the published totals
where available.

Among the 38-bit survivors exactly 1,600,704 geometries
retain both signs. A demand for M signed entries from
that inventory therefore needs at least

$$
G=\max(\lceil M/2\rceil,M-1600704)
$$

unsigned edges. On each axis separately, take vertices
in decreasing order of their original degrees $d_i$ until
the sum first covers G. This is a lower bound on the
number needed. For any threshold t, L vertices can touch
at most $Lt+\sum_i(d_i-t)_+$ edges. Choosing the final
degree as t confirms the preceding integer fails.
The two separate minima need not be jointly attainable.

| y | Table assumption | M | G | Directions | Scales |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | All pass | 1,530,394 | 765,197 | 4,024 | 241 |
| 1 | Fixed at projected retention | 3,438,353 | 1,837,649 | 22,416 | 865 |
| .99 | All pass | 1,545,853 | 772,927 | 4,103 | 244 |
| .99 | Fixed at projected retention | 3,473,085 | 1,872,381 | 23,262 | 897 |

All-pass counts require only that the tested entries
survive, so remain valid for arbitrary depletion. The fixed
projection requires a table containing $\lceil N/r\rceil$
shallow entries and keeping its axes throughout the late
screen. This assumption prices a fixed selection before
later hits are known.

## How much can dropping exhausted directions help?

Condition on the 38-bit inventory. For this test only,
assume independent final screen outcomes across distinct
unsigned geometries and probability at most r of survival
per remaining sign. Allow arbitrary correlation of signs at
the same geometry. In practice different geometries can
share arithmetic factors, so this is a sensitivity. The
fixed and all-pass counts above use degree bounds directly.

At vertex i let $H_i$ count all surviving signs. If L
vertices can supply N tests then, at any positive t,

$$
N\le Lt+Z,\qquad Z=\sum_i (H_i-t)_+ .
$$

This even allows selecting the best L vertices after
seeing every final outcome. Each geometry contributes
between zero and two with mean at most $2r$. Conditional
on all other contributions, the positive part is convex
and increasing in that contribution. Its expectation is
bounded above by replacing the contribution by twice a
Bernoulli draw of rate r, using the chord between zero
and two. Iterate independently over all raw incident
geometries, including the missing ones. Consequently the
contribution to $E Z$ is at most that from twice a
binomial of size $d_i$ and rate r. Use
$2u_+=u+|u|$ and Cauchy–Schwarz to bound it by

$$
\frac12\left(2d_i r-t+
\sqrt{(2d_i r-t)^2+4d_i r(1-r)}\right).
$$

On one axis each geometry affects just one term of Z.
Changing its outcome changes Z by at most its count of
entering signs. Thus the sum of squared sensitivities is
$4772712+2\cdot1600704$. McDiarmid's inequality bounds
$Z>E Z+10376$ by less than $e^{-27}$. The thresholds
below depend only on the raw graph, known 38-bit counts
and the target quota. Use a union bound of $4e^{-27}$
for both axes at both yields.

| y | Axis | t | Upper estimate for $E Z$ | Minimum vertices |
| ---: | --- | ---: | ---: | ---: |
| 1 | Directions | 43 | 749,404.29 | 17,922 |
| 1 | Scales | 1,146 | 655,993.76 | 754 |
| .99 | Directions | 43 | 749,404.29 | 18,281 |
| .99 | Scales | 1,126 | 671,208.95 | 768 |

On the simultaneous event, **any** N surviving signs
require at least these many vertices at every prime in
a complete screen using their grouped ladders. Thus even
discarding a direction immediately after its last strike
cannot beat these floors. The probability statement bounds
the event of both supplying the quota and doing so on fewer
vertices. It does not condition on the quota being supplied.

## Conditional service floor

Count only primes $q=1+2^{25}t$ between $Y=2^{73}$ and X.
For the cyclotomic field of conductor $2^{25}$ the degree
is $d=2^{24}$ and log discriminant $24d\log2$. Assuming
GRH for this field, use the [degree-one bound](gfn_family_square_sign.md#conditional-bound-for-the-deterministic-product).
Each unramified prime in the progression contributes d
degree-one ideals. The ramified prime cancels in the
difference. With $v=86\log2$ put

$$
E=(v/(2\pi)+2)24d\log2 +d(v^2/(8\pi)+2+v).
$$

The number of joins is at least
$(X-Y-(\sqrt X+\sqrt Y)E)/(dv)$.
Rounding upper errors outward, the checker gets
**50,107,017,384,964,055** required prime positions.
No estimates of composite gate traffic enter this floor.

The [grouped schedule](gfn_family_four_sign_recount.py)
forms $(a\pm b\sqrt2)^{2^{22}}$ separately per direction
and an inverse power per scale. Grant free inversion and
use just 22 squarings for each scale. For D directions and
A scales charge $18\cdot22(2D+A)$ word-product units per
prime at the [unit convention](gfn_family_four_depth.md#what-if-setup-is-free).
Give the service model $40\cdot64\cdot2\cdot10^9$ units
per second at full utilization. Divide by 31,557,600
seconds per year. This is a lower cost within that
schedule and tariff. A method sharing powers across
directions, using smaller seeds, or screening selected
entries with a different algorithm requires a new count.

## Deployment frontier

Use the published decimal charges as comparison constants,
in conditional T4-years. The scalar model total is
$B=92111.947095$, its late screen is
$S=1475.350246+74.197121$, and $C=B-S$ covers everything
else. Take f as the fraction of C exposed to the paired
timing ratio R. Keep $(1-f)C$ intact, including any common
fixed fees. Let U be the signed late screen charge with
the same $25/16$ reserve multiplier on timed service. Set
A here to any other net change, including setup, differences
in proof generation, verification and retries. To beat a
target T requires

$$
(1-f)C+fC(N/J)R+U+A<T,
\qquad
R<\frac{J}{N}\frac{T-(1-f)C-U-A}{fC}.
$$

Enter the service floor for U and set A to zero for the
table. The last column changes only the spending ceiling
to [93,490.705158](gfn_family_intervals.md#recount-of-the-existing-schedule).
The model keeps the scalar plan's other expenses on the
left. The actual prices of the signed screen, filters,
incident recovery, two-curve proof and independent replay
would need separate validation.

| y | Axes used | Raw years | Reserved years | R ceiling vs B | vs B with 10% fixed | vs working ceiling |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | All pass | 1,017.94 | 1,590.53 | 1.011394 | 1.011343 | 1.026799 |
| 1 | Dynamic | 4,494.46 | 7,022.59 | .950702 | .943907 | .966107 |
| 1 | Fixed projection | 5,611.87 | 8,768.54 | .931194 | .922232 | .946599 |
| 1 | All raw axes | 31,827.52 | 49,730.51 | .473527 | .413713 | .488932 |
| .99 | All pass | 1,037.71 | 1,621.42 | 1.000938 | 1.000850 | 1.016189 |
| .99 | Dynamic | 4,584.35 | 7,163.05 | .939641 | .932742 | .954891 |
| .99 | Fixed projection | 5,823.59 | 9,099.35 | .918223 | .908944 | .933474 |
| .99 | All raw axes | 31,827.52 | 49,730.51 | .468792 | .409576 | .484042 |

Except for the 10% fixed column these use $f=1$. The
full raw case drops unused scales. At equal per-job
charges, $f=1$ and nominal yield, the dynamic and fixed
projection schedules must become at least **2.6903×**
and **3.3592×** cheaper respectively, even before charging
the omitted work. At .99 yield these factors become
4.1982× and 5.3330×. They divide the reserved floor by
$B-CN/J$. Priority goes to reducing the number of ladders
shared across primitive directions before enlarging this
particular screen. A speed gain common to both primary
implementations alone supplies no family advantage.

## Reproduction

The [checker](gfn_family_four_sign_margin.py) tests every
nonempty subset of a six-edge inventory against both
degree inequalities. It tests seven sizes and three
within-pair couplings on the excess bound. The checker
rounds each radical up before summing overload estimates.
A separate Decimal computation checks the chosen vertex
thresholds and both sides of each timing tie at distance
$10^{-12}$. The original M4 geometry and fixed-table
comparison used .71 CPU / .77 wall seconds. The complete
replay with dynamic removal took .78 CPU / .81 wall
seconds with 33,521,664 peak resident bytes. Both used
published counts and offline CPU arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B gfn_family_four_sign_margin.py
~~~
