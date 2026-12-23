# Does the 189-term transform have enough usable candidates?

## Protocol before the inventory · December 21, 2026

Take the [quadratic terminal price](gfn_discovery_odd_check.md#small-odd-lengths)
at r = 189, s = 13 and 15 fields. The optimistic calculation
allows 21.6910 or 23.1647 ordinary products per field word for
the two linear maps and other missing work. Test the candidate
and price constraints before building those maps.

* Use the [signed permutation](gfn_discovery_odd_twist.md) for
  N = (2^u v^189)^(2^k) + 1. Allow every positive v and every
  unit u from 1 through 188. Use the 100 million digit floor
  and 333,192,839-bit ceiling. First bound the pooled supply
  for k ≥ 17 with free survival. Compare to 1,600,004 primary
  tests. For k = 16 compare Arb intervals with independently
  bounded integer powers at both endpoints of each band.
* Enumerate the primes through 1,103,626,241 congruent to one
  modulo 16,384. Cross-check the previous sieve with FLINT
  and the quadratic splitting criterion with the separate
  prime powers 27 and 7. Compare the largest fifteen eligible
  fields, the restriction to −1 modulo 27, and the restriction
  to −1 modulo 189. Also check the sixteenth field as a fallback.
  For each panel count exact raw supply, the full half-radix
  relaxation, and the .99 parity lift with the two-sweep
  digit allowance. Check nearest failed guard endpoints. Count
  primitive bases coprime to three using the conservative
  odd-part test, and show where a base-three witness applies.
* Enumerate the k = 16 progression through 32 bits, check the
  compatibility condition, and compare the product of local
  survival fractions with the nominal deep supply requirement.
  A product is a diagnostic. Only explicit screens supply labels.
  Keep the existing 42-bit holdout reserved.
* Price against the current parity budget at both wide-product
  tariffs, allowing a free odd map first. Include the additional
  progression positions, full and optimistic gate-only fees,
  fixed and optimized depths, and the minimum relative map
  headroom for a gain. The calibrated parity rates and prime
  probabilities are assumptions for the odd layout. Keep all
  results as sensitivities until equivalent proof, recovery,
  deep supply and sustained device cost have direct support.
  Run offline with one low-priority CPU thread.

## Price protocol after the field count

The top fifteen fields are all −1 modulo 27 and ±1 modulo 7.
Use the existing staged [carry](gfn_discovery_direct_gain.md#work-and-validation)
of 71 wide and 47 ordinary products, replacing the older
113 wide and 45 ordinary products in the odd study's reference.
Keep the common 504 + 528 + 83 ordinary and 72 wide transform
products per sixteen values per field. Test each of the
following at both prices of a wide product.

1. Give both odd maps, the twist and the additional carry work
   away, as an optimistic comparison. Test 15 and 16 fields.
2. For 15 fields count one additional wide product per field
   word to incorporate the correction into a paired twisted
   carry. Charge a radix-three estimate of 42 fixed multipliers
   per length 27 in each direction, plus seven per length seven.
   Count three ordinary products per fixed multiplication.
3. Grant instead 34 multipliers for the 27-point map and
   six for the length-seven map. Treat this as an optimistic
   cost target, even if the normalizations or interpolation
   cannot realize it. Determine the break-even price per
   field word beyond the free-map case.

Use the current S budget, 81.773 bits, 1,600,004 jobs, all
prior fees and the stressed late rate per 2²² positions.
Keep early work through 2⁴⁸ positions fixed. Scale the entire
remaining nonscreen budget by the arithmetic ratio and the
inverse depth, generously including proof and transfer charges.
Also test changing only the arithmetic at the original quota
and scaling the whole nonscreen bill for quota. For both,
grant free extra candidate supply at reduced depths. Optimize
over [70, 81.773] bits by the stationary condition and check
a direct grid independently. Test full per-position fees and
the idealized compatible fraction 304/567 with free gate and
full fee reduction on skipped positions. Check the .99 prime
density scenario with its own original quota and fees.
A gain in this calculation alone cannot earn a timing credit.

An independent desk analysis also proposed applying the two
odd maps together. Price the 403- and 355-constant estimates
per direction as additional scenarios, charging the same
twist. They require separate feasibility and correctness tests.

## Grid protocol before counting actual products

At k = 16 bound the integer product join with one common u by
charging each edge to its larger endpoint as in the [sparse
bound](gfn_discovery_odd_supply.md#a-supply-bound-even-for-sparse-products).
For multiple shifts, test a different obstruction. Allow an
unlimited number of keys of the form 2^a x^189 with a ≥ 0,
x odd and coprime to three, and the same for y. Impose only
that both odd roots are at most the square root of the largest
unrestricted root at shift zero. Grant all sums a+b that fit
the 15-field .99 guard. Count all distinct admissible (u,v)
by a multiplication table and verify agreement by an independent
divisor or row-based count. Check the same bound with a 10%
larger root cap. Compare even free shallow survival to the
4,542,956 and 4,588,851 survivor targets, correcting the latter
from the price formula if needed. This bound concerns these root
caps. Asymmetric axes and complementary powers need separate work.

Also test the alternative k = 15 giving the best phase at u = 71
and the same 15 fields. Determine its guard interval, the
full-period survival product through 32 bits, and available key
counts before committing to a complete two-axis test. Use those
pilot calculations only for geometry. Freeze the grid, seed price
and rejection criteria before opening any new candidate labels.

### Follow-up before screening the wider table

The 11,190 odd-root cap gave 4,204,138 raw candidates. At
12,310 the upper count rose to 4,926,174. Screen that entire
larger set by the first compatible primes through 2²⁴,
stopping if fewer than 4,542,956 remain. Use direct powers
and a second check on a reproducible sample for both hits
and misses per shift. Count each removed position once.
Use at most one low-priority CPU, temporary arrays and no
deeper outcomes. Retire the capped join on a shortfall under
the stated retention rule.

At k = 15 the compatibility product of .34792 includes the
prime 65,537. Since 2 is a square modulo that prime, for
nonzero x and y the product v = xy survives it exactly when
the two quadratic signs agree. Count a sign-matched geometry
using the [previous prime index partition](gfn_discovery_odd_fifteen_supply.md#protocol-before-screening--december-21-2026)
above 31, extending the seed cap through 12,000. Allow either
common sign. Use no candidate outcomes beyond this prescribed
condition for key selection.

## Fixed k = 15 test before the joint screen

For each side keep the first 2,675 keys with negative quadratic
sign modulo 65,537 by (largest seed, value) among the smallest
representatives of each private signature with that sign.
Use the k = 15, u = 71 interval from the .99 guard. Pin both
ordered axes before any further prime checks. Search through
2³², keeping every collision including repeated key values.
Check every hit with a direct modular power, every diagonal
decision independently, and all final masks by a reverse join.
Control the first divisor by reversing the sign on one side.
Require at least 4,588,851 survivors at 32 bits to pass both
nominal and .99 diagnostic quotas. This threshold grants
the historical conditional retention .90 × 32/b only.

For a high-position work estimate use the earlier 25 × 2⁷⁸ + 1
control, R = 2⁸⁷ and prefix sharing over sorted prime factors.
Require all 5,350 keys to match independent modular powers.
Use p⁷ to start the forward seed, then three cubes, then 15
squares. Inverse seeds use the direct small-prime adjustment
and a ten-product chain to 189 before those squares. Attach the
common −2^(71 × 2¹⁵) to the first factor on the forward axis.
Compare to 15,364 products as a reference and also use an
optimistic uniform fee. Repeat the full price sensitivity with
the doubled progression work at k = 15. For a favorable bias
charge zero added products for the small lift correction by
granting free selection of precomputed signed multiples. Reject
a standalone implementation if it loses under the two-unit
wide tariff even at the compatible-only rate. Include the
exponent decomposition and supplementary proof costs.

## Reusing small products before a second assembly count

The pinned axes passed the independent mask check. Sorted
prefixes required 17,705 products per compatible position.
Try commutative pair sharing on precisely the same keys and
initial powers. Include the signed scale as a formal factor
on the first axis. On each side first collapse a pair appearing
in the most distinct rows, tie by the lexicographically least
pair. Merge all its occurrences in the affected rows. Once no
pair occurs in two rows finish each row in ascending order.
Give different decompositions of the same integer one cached
value. Require equality with all 5,350 high-position powers
and every formal key product. Compare with the sorted
prefix and the old 15,364-product reference. Count the
remaining products above the number of distinct nonseed
outputs, including any space for intermediate values.

Calculate the compatible-position product budget that ties
the current parity campaign at the optimistic 355-constant
map with free lift and two-unit wide tariff. Test even a
free intermediate graph retaining only the initial powers
and one product per distinct output. If this loses, retire
additional tuning of that graph as a standalone route.
These gates use an optimistic proportional tariff with
no charge for candidate generation, lookups or new storage
beyond inherited fees.

## Field and size results

The [inventory](gfn_discovery_odd_189.py) found 6,655 primes
through the cap with 16,384 dividing p−1, via two independent
prime checks. Of those, 69 split \(z^{189}-2\) over the
quadratic extension. Modulo (27, 7) the counts by sign are
62 (−,−), 5 (−,+), 2 (+,−). The test for each coprime
prime power d is \(p=-1\bmod d\) or \(p=1\bmod d\) with
\(2^{(p-1)/d}=1\bmod p\). This agreed with the [whole
polynomial criterion](gfn_discovery_odd_check.md#exact-criterion-for-r-general-products).
The top fifteen are

~~~text
1098760193 1083277313 1064697857 1055408129 1036828673
1030635521 1024442369 1018249217 1002766337  999669761
 993476609  977993729  976224257  962510849  959414273
~~~

Their product Q has log₂ Q = 448.84880732410926. All are
−1 modulo 27. Requiring −1 modulo 189 removes the last
prime and adds 943,931,393. Each has 16,384 dividing p−1.
Any 32-bit Montgomery implementation must use the actual
inverse of p modulo 2³² when the shortcut 2−p fails.

Let \(r=189,\ s=13,\ n=2^{k-s},\ b=un,\ t=2b\bmod r\).
At each shift use \(D=v^n2^{\lfloor b/r\rfloor}\) and
\(H=2^s(2r-1)\). The [two-sweep digit allowance](gfn_discovery_odd_twist.md#simultaneous-carries)
adds H+2 to half the local radix. Solve the sufficient
coefficient inequality

\[
 100(r+t-1)\,2^{s-1+\lfloor 2b/r\rfloor-2\lfloor b/r\rfloor}
 (D+2(H+2))^2 < 99Q .
\]

Each term is positive and the left side is increasing in v,
so repeated integer square roots give the exact last v under
this inequality. Both neighbors were checked. The relaxation
uses half radix and the whole Q. These bounds allow a
mathematically exact carry. A cheap limited-precision
implementation remains an assumption.

At k = 16 all 108 unit shifts together contain 531,029,430
raw v before the field bound. The size intervals computed
using Arb agree with the independent integer enclosure for
k = 16 and 17. The count before the guard falls to 24,066,
117, 4 and 1 at k = 17 through 20 respectively, then zero.
At k ≥ 29 even base two exceeds the height ceiling. Pooling
all higher k thus gives only **24,188** raw positions.
The primitive column removes multiples of three and every
v whose odd part is one or a proper power. This conservative
filter guarantees that the complete base has coprime valuations.

| Bank at k = 16 | Relaxed | Guarded | Coprime to three | Primitive and coprime |
| --- | ---: | ---: | ---: | ---: |
| Top 15, also top 15 at −1 mod 27 | 49,983,524 | 44,158,702 | 29,439,135 | 29,436,291 |
| Top 15 at −1 mod 189 | 30,502,003 | 24,689,415 | 16,459,610 | 16,458,015 |
| All three 16-field choices | 531,029,430 | 531,029,430 | 354,019,621 | 353,986,019 |

## What can the shared screen reach?

For \(q=1+2^{k+1}j\) prime let \(g=\gcd(189,j)\).
The [root count](gfn_discovery_odd_supply.md#local-factors-and-conditional-survival)
is zero unless \(2^{(q-1)/g}=1\bmod q\), then \(2^k g\).
Among 3,126 primes through 32 bits at k = 16, 1,644 pass
this condition. The product of the local survival fractions
is .706064788. At k = 15 the corresponding figures are
6,186, 3,303 and .347919240. For an optimistic estimate of
screen work, average \(1/\gcd(189,a-1)\) over all 108
units a modulo 189. This gives 304/567, assuming equidistribution
and the indicated power probabilities at large primes.

The [product-table check](gfn_discovery_odd_189_grid.py)
found two distinct limitations at k = 16.

* With fixed u and integer keys, the complementary odd
  valuations give \(v=Cxy\) with constant C for each endpoint.
  If the v band is [A,D], the large endpoint can have at most
  \(m=1+\lfloor(D-A)/\sqrt D\rfloor\) partners when charged
  only the edges on which it is larger. At most
  \(m-\lfloor m/3\rfloor\) avoid three. The maximum m was 70,
  giving at most 251,450 raw jobs with 5,350 keys.
* Allow arbitrary shifts, unlimited keys \(2^a x^{189}\)
  and \(2^b y^{189}\), with a,b nonnegative and x,y odd,
  coprime to three. A candidate in the shift-u band is
  available exactly when the odd part of v appears in the
  x by y multiplication table. Indeed \(v=2^jxy\) requires
  \(a+b=u+189j\), which can always be assigned. One method
  marks the two unit classes modulo six and shrinks the bands
  successively by two. The second marks triangular products,
  removes multiples of three and propagates every double.
  Every band count matched after correcting the last partial
  residue class of the compressed table.

At the equal root cap 11,190 there were **4,204,138** distinct
positions. Raising both caps to 12,310 gave 4,926,174. The
first nine compatible primes through 16,384,001 removed
393,613 distinct positions from that larger table. Direct
powers of the first and last hits and misses per band all
agreed. The remaining 4,532,561 are 10,395 short of the
nominal diagnostic even with free survival to 32 bits.
This rules out those capped joins under the prescribed
retention. Unequal caps and complementary non-power keys
can have different coverage.

## Sign-matched grid at k = 15

The [frozen screen](gfn_discovery_odd_189_screen.py) uses
u = 71, giving t = 1. The inclusive v interval is
10,808,893,283,177,355 through 10,966,921,813,215,546.
The shared axis interval is 103,965,828 through 104,723,072.
The two negative-sign lists offered 12,497 and 12,864
distinct private signatures. The chosen keys range from
103,966,016 to 104,722,442 and 103,965,848 to 104,722,799.
The largest guarded ratio is .989931707112. Prime signatures
above 31 are squarefree and disjoint across the two pools.
They recover both keys from the product, giving 7,155,625
distinct candidates. At least one odd valuation of v is one,
so the common divisor of the valuations of the base is one.

For q = 65,537 the exponent \(2^{15}\) is exactly
\((q-1)/2\). Two has positive quadratic sign and 189 is
odd. The sign of \((2^{71}(xy)^{189})^{2^{15}}\) modulo q
therefore equals the product of the two signs. Matching
them prevents this divisor on the entire grid. Reversing
one sign forced the divisor on all 2,675 diagonal controls.
This eliminates a known small factor during generation.

For each compatible prime the two-axis join checked
\(-2^{71\cdot2^{15}}x^{189\cdot2^{15}}\) against
\(y^{-189\cdot2^{15}}\). All 2,591,088 hits passed direct
checks and 2,178,319 were distinct. **4,977,306 survived**
through 32 bits, 69.55795% of the grid. All 2,675 diagonal
decisions agreed, including 1,816 survivors. A separate
implementation enumerated smooth and private parts, rebuilt
the keys, and matched the inverse x against direct y at all
6,186 progression primes without the compatibility shortcut.
Its diagonal check caught a scale error before the completed
rerun. The corrected independent replay reproduced every
count and the complete mask digest. The following digests
are the little-endian 64-bit axes, then the 335-byte rows
with y-index zero in the low bit.

~~~text
f5dc01d29a1a1e4806cdb6dbfb5019102de11a0af8fde8ecd6d1a2e5421f2a08
c1a1f79e3a669b1dfe7e454b8984e0e251c6be02eb1d0ed5d7c60a1e5df1cbd2
88c0aaeaa212f019b8890b542d08fe8ea228a6e54ec1b7e59981c39b3352c970
~~~

The nominal retention diagnostic gives 1,752,979.75 positions
at 81.773 bits, above both quotas. No deep survivor or prime
rate follows from this calculation. Conditioning on the
65,537 sign needs to be respected in any future calibration.

## Assembly and proof costs

For the forward seeds encode \(p^7\) once, cube three
times and square 15 times, using 22 Montgomery products.
The common signed power of two needs 16 more. On the inverse
side use the small-prime adjustment from the [15-term
replay](gfn_discovery_odd_fifteen_supply.md#price-of-the-progression),
then powers 2, 3, 6, 7, 14, 21, 42, 63, 126 and 189 before
15 squares. There were 13 initial reductions. The new graph
merges pairs across rows regardless of their order. Each
positive node is indexed by its integer product. A negative
index carries the single shared signed scale. Two negative
nodes never combine. The key identity is checked before
replay, and every output of each graph matched a direct
modular power on the high control.

| Axis | Initial products | Prefix total | Shared total | Shared intermediates |
| --- | ---: | ---: | ---: | ---: |
| Forward, 101 seeds | 2,238 | 8,731 | 8,043 | 3,130 |
| Inverse, 97 seeds | 2,425 | 8,974 | 7,925 | 2,825 |
| Both | 4,663 | 17,705 | 15,968 | 5,955 |

This saves **9.810788%** of the products on these axes,
or 1.108780× on that count. It still costs 3.931268% more
than the [15,364-product historical screen](gfn_group_seeds.md#work-and-storage).
The comparison grants free indexing, gate tests, additions,
scheduling and cache access. The 5,955 intermediates count
all distinct values created, regardless of when storage
can be recycled.

For deterministic verification let \(M=N-1\). For each
distinct odd prime p of v take the least \(w_p=p^e\ge2^{42}\)
and set \(W=\prod w_p\), \(U=\prod(w_p/p)\). All p are
between 5 and 1,171. The first 13 primes starting with 5
have product 102,481,630,431,415,235, exceeding every v here.
Thus there are at most twelve sides, \(W<2^{636}\),
\(U<2^{504}\) and \(2W\mid M\). A candidate prime is
5 modulo 12, so three has negative quadratic sign. Compute
\(z=3^{M/(2W)}\) and require \(z^W=-1\) and
\(z^{W/w_p}\ne-1\) for every p, all modulo N.
The [order argument](gfn_order_remainders.md#a-deterministic-order-bound)
applies because the two-part F of M is at least
\(2^{2326528}\), \(U^2<N\), and \(U<F^2\).
A failed side alone can leave a prime unresolved.

Each of at most thirteen terminal powers has at most 636
bits. Charging two modular operations per bit gives at most
16,536 per copy or 49,608 for three. At the inherited
11.020750 ms product price this adds a sensitivity of
29.896887 T4-years across 1,725,707 jobs if charged entirely
on top of the original allowance. This is separate from
the main exponent and the independent long verification.

## Which arithmetic cost would break even?

The [price reader](gfn_discovery_odd_189_cost.py) uses the
same alternating-layer conventions as the odd study with
the current direct parity carry. At wide-product price w the
reference is \(2^{21}[11(1115+72w)/16+71w+47]\).
Replacing the old dense carry changes the two reference
counts from 2,042,757,120 / 2,383,544,320 to
1,958,871,040 / 2,211,577,856. The free-map 15-field
counts are 1,538,998,272 / 1,845,559,296. A provisional
cost of C fixed multipliers per direction adds
\(6C\cdot15\cdot2^{13}\) ordinary products, plus the
specified twist scenario. This is a source-level proxy.

The candidate estimates below are arithmetic targets. The
largest counts \(42\cdot7+7\cdot27=483\) come from 14
three-product quadratic rotations per length 27 and the two
cyclic length-three convolutions of a length-seven map.
A second target uses \(34\cdot7+6\cdot27=400\). Combining
independent axes within the rotations suggests
\(10\cdot3\cdot9+7\cdot7+4\cdot3\cdot7=403\).
The more optimistic product of diagonal channel counts gives
\(41\cdot9-7\cdot2=355\). These targets grant the necessary
integer combinations, normalization and register space for
free. They received no implementation or timing credit.

Use the [nominal and .99 S budgets](gfn_discovery_cadence.md#conditional-costs)
of 99,215.691838 and 100,183.012247 T4-years, respectively.
The original stressed screen has early and late charges
74.035672 and 3,269.102867. Write \(B=81.773\),
\(W(b,k)=\lceil2^{b-k-23}\rceil\), and
\(c=.278581776(1.25)^2(5350/5300)/31557600\) years per
window. For original nonscreen cost D, arithmetic A, ratio
x and relative fee g evaluate

\[
 T=74.035672\ldots+[D+A(x-1)]B/b+
               gc\,(W(b,k)-2^{26}).
\]

Also test A = D to favor improvements. The continuous
minimum balances the derivative of the reciprocal term
against the exponential. The reader checks the two adjacent
window ends and both depth endpoints. The separate .001-bit
grid agreed within .001 T4-year. An independent stationary
calculation reproduced the nominal k = 16 thresholds. The
reader now prices the selected integer window directly to
avoid a possible one-window rounding artifact.

At the original depth, full late charges rise to
104,640.26 years at k = 16 and 209,281.45 at k = 15.
Even granting g = 304/567, the charges are 56,103.42 and
112,207.34. The following entries give **additional T4-years**
against nominal parity after depth optimization and applying
the ratio to arithmetic alone. Negative entries are conditional
savings. Only the k = 15 case has a demonstrated shared grid
meeting the shallow diagnostic. The k = 16 protocol includes
one additional wide product per field word, while k = 15
grants free small-lift selection.

| k | Relative fee | Constants each way | Wide 1 gap | Wide 2 gap |
| ---: | --- | ---: | ---: | ---: |
| 16 | 304/567 | 483 | +2,682.012 | +6,346.642 |
| 16 | 304/567 | 403 | −284.616 | +3,720.813 |
| 16 | 304/567 | 355 | −2,065.378 | +2,144.724 |
| 15 | 1 | 355 | −849.405 | +2,541.112 |
| 15 | 304/567 | 483 | +2,815.992 | +5,615.897 |
| 15 | 304/567 | 403 | −188.963 | +2,955.753 |
| 15 | 304/567 | 355 | −1,992.750 | +1,359.048 |
| 15 | (304/567)(17,705/15,364) | 355 | −1,734.897 | +1,625.634 |

At k = 15 the 355-count, two-unit case still has a
**1,431.394322 T4-year deficit** with the new shared graph,
at 75.816578 bits. At .99 density the deficit is
1,459.725632. Hold the 4,663 initial products fixed. Even
with all intermediates free the 5,350 distinct formal outputs
require at least 10,013 total products under this assembly
convention. The table uses g = (304/567)(products/15,364).

| Density | Cost scaled by the ratio | Largest winning product count | Gap at 10,013 |
| --- | --- | ---: | ---: |
| 1 | All nonscreen costs | 8,065 | +397.155 |
| 1 | Arithmetic alone | 7,370 | +562.532 |
| .99 | All nonscreen costs | 8,002 | +415.461 |
| .99 | Arithmetic alone | 7,312 | +582.417 |

Retire this 189-term proposal under the specified tariffs
and fixed seed ladders. The integer bound applies to these
formal outputs and construction rules. The proportional
pricing, late survival, higher-coordinate independence,
prime calibration, full-word arithmetic and proof verification
times all need separate evidence for a campaign estimate.
Credit zero new elapsed saving. No device allocation.

## Reproduction

Use the [one-thread low-priority prefix](gfn_discovery_survival.md#reproduction-and-resources)
in the project directory with the following arguments.

~~~text
gfn_discovery_odd_189.py
gfn_discovery_odd_189_grid.py
gfn_discovery_odd_189_screen.py
gfn_discovery_odd_189_screen.py --screen
gfn_discovery_odd_189_cost.py
~~~

The independent reverse join used a separate implementation
and a 2.84 CPU / 2.88 elapsed second M4 run with 17,661,952
bytes peak. Its complete development and rerun used 3.67
CPU seconds. The earlier screen with sorted prefixes alone
took 5.42 CPU / 5.44 elapsed seconds. The cap and geometry
replay used 1.71 CPU / 1.73 elapsed seconds, peak 322,945,024
bytes. The corrected price replay used 1.23 CPU / 1.30
elapsed seconds, peak 72,482,816 bytes.

The final bank check took .44 CPU / .56 elapsed seconds with
51,347,456 bytes peak. The final combined graph and screen
replay matched the independent hashes, totals and diagonal
in 5.41 CPU / 5.44 elapsed seconds, peak 73,105,408 bytes.

### Follow-up on the k = 16 price

Transfer the zero-product twist assumption to k = 16 as an
additional optimistic sensitivity. Retain 355 constants and
the two-unit wide price. Before excluding other geometries
under this model, compute the required screening work relative
to 15,364 products at both densities with and without scaling
fixed costs. Apply the same gate and depth calculations. A
favorable fee threshold merits a new grid only if it can
also support the required shallow quota.

With the free twist, pricing 15,364 products per compatible
position adds 75.420943 and 90.572314 T4-years respectively
when only arithmetic scales. The largest winning counts are
14,742 and 14,627. Scaling all nonscreen costs instead saves
89.162948 and 75.583115 T4-years, with ceilings of 16,132 and
16,006 products. This optimistic reversal concerns a hypothetical
uncapped grid. Neither tested k = 16 join met the nominal supply
diagnostic. The final sensitivity replay took 1.24 CPU /
1.31 elapsed seconds and 72,581,120 bytes peak.
