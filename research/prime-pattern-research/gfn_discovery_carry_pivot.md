# Equal coefficients in the first carry conversion

## Protocol before the graph search and compiler runs · December 22, 2026

Can we select the five variable scales to turn several multiplications
into narrow additions in each square? A pilot obtained one constant
row on each of the two public benchmark radices. A constant row
consumes all ten pair equalities. Test whether distributing them
across the six rows does better. Use the same candidates, fixed
field order, draws, accepted guard, and number of proof steps.

- For each of d = 484 and 538 find the maximum number of disjoint
  equal-weight pairs, counted separately in each row and summed.
  Use positive integral basis multipliers, the necessary quadratic
  characters and the signed-word bounds from the existing carry.
  Break ties by smallest weighted radius and then lexicographically.
  As a control also try the best single full row. Check the five
  archived edge fixtures for arithmetic transfer. No new labels.
- Verify the new inverse scales, the division by S, the parity
  tag, carry output and checkpoint round trips. Include guard
  edges, negative wrap, wrong parity, both output multipliers,
  and connected short-ring squares. Test the effect of retaining
  the old parity rule when some multipliers are even.
- Compare the paired and ordinary five-product rows with the
  regrouped rows on the same scales. Compare against the original
  paired carry and plain dots on its original scales as well.
  Test both multipliers and both benchmark radices. Count the full
  carry loop and its setup at one PTX visit per site, and again
  charging each wide product one extra visit. Check virtual live
  words. Require savings at both prices against the faster matched
  control to advance. Check compatibility with the previously
  studied double-even basis if the radius permits.
- For an advancing proposal verify a full-width host trajectory
  with an independent arithmetic reference, boundary faults and
  regenerated scales. Recheck the complete generated schedule.
  Report limits on savings separately from timings. Device
  performance, prize odds and campaign time require stronger
  evidence than virtual counts. Preserve all prior controls.
  One low-priority host thread. No GPU, Colab, new screen or search.

## Triple follow-up before compilation

The graph search gave four disjoint pairs in each benchmark,
including two in each of two rows for d = 538. A separate
construction gives two equal triples, ABC and CDE, in distinct
rows. Refine the inverse bound with the actual last root to check
whether three inputs fit. In addition to the paired, plain and
equal-pair arms, try both plain triple dots and the hybrid using
AB and DE as the two shared products. The ABC row then needs
the DE pair and one multiplication for ABC, and vice versa.
Compare the hybrid to paired dots with the same permutation.
Use the cheapest radius among feasible two-triple choices.
Independently bound equal and small shift-ratio groupings by a
cycle test. Check arithmetic and the entire schedule for a hybrid
that beats the original matched paired arm on both prices, even
if an unpaired control wins a separate price. Only the original
all-controls gate qualifies a proposal to advance.

## Exact graph search

Put \(q_i=1+2^{19}a_i,\ p_j=1+2^{19}b_j,\ S=\prod q_i,\ T=\prod p_j\),
\(C=dS,\ N=2^{21},\ R=2^{32}\). All five \(a_i\) lie below the
six \(b_j\). Keep the fixed cofactors \(D_j=\ell_jT/p_j\) of the
[parity carry](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
Choose \(U_i=k_iS/q_i\), now allowing even multipliers.
For the new variable input scale require

\[
  (N/8)\sigma_i^2 U_i=R \pmod {q_i}.
\]

Since 2 is a square, \(k_i\) must have the quadratic character
of \(S/q_i\). Generate the smaller positive root and regenerate
all output constants. The first conversion uses centered weights

\[
 W_{ji}=\frac{R^2 k_i}{q_i D_j}
       =\frac{R^2 b_j}{D_j}\frac{k_i}{b_j-a_i}\pmod {p_j}.
\]

Indeed \(2^{19}b_j=-1\) modulo \(p_j\). For a raw coefficient c
the inverse words give \(r=\sum U_i u_i=c\bmod S\). Retag the
first difference using \(c\) XOR only the \(u_i\) with odd \(k_i\).
This transmits the low bit of \((c-r)/S\) because S is odd.
The [checkpoint decoder](gfn_discovery_parity_bridge.py) continues
to divide out the scale and use the ordinary \(S/q_i\).

For \(L_i\) from the original inverse range proof use
\(\rho=\sum k_i L_i/q_i\). The two contributions to the lift are
bounded by \(.995+\rho(C+1)/T\). The [search](gfn_discovery_carry_pivot.py)
reserves another .000067 for reciprocal and high-dot error and
requires \(3T/C\) times the lift bound strictly below 10,800,827
to reuse the existing carry bound. Use exact rational comparisons.
For the double-even comparison use .000068 and 10,801,057.
The program checks the actual estimation, level and emission
bounds separately. These conservative allowances define the
optimization domain.

Within that domain \(2\max k_i\max(b_j-a_i)<\min p_j\). Thus
equal absolute weights on an edge \(i,h\) force the rational
equality \(k_i/(b_j-a_i)=k_h/(b_j-a_h)\). Opposite signs cannot
arise for positive k. Each such edge has just one possible row.

Start from each singleton and attach one vertex at a time in any
row. If the prescribed new value is \(u/v\) in lowest terms,
multiply the old primitive vector by v and append u. This gives
the new primitive integers since their common divisor divides
both v and u. Primitive cost never decreases. Every connected
solution has a spanning tree and occurs in this growth process.
At each component keep the least positive multiplier having
all required characters. Removing a factor of two preserves them.
An extension can change character conditions, so the pruning rule
uses only the primitive cost. For each occupied subset and number
of pairs retain the least cost, breaking ties lexicographically.

A partition into components gives an additive count of disjoint
pairs in each row. New equalities between components can only
raise the attainable count since
\(\lfloor(x+y)/2\rfloor\ge\lfloor x/2\rfloor+\lfloor y/2\rfloor\).
Conversely, the actual connected components of every optimum
are represented, with their contributions and no larger cost.
The subset recursion therefore finds the optimum. Every answer
is checked against the actual modular matrix.

| d | Primitive states | Maximum pairs | Chosen k | Weighted radius |
| ---: | ---: | ---: | --- | ---: |
| 484 | 6,598 | 4 | 176, 224, 1012, 1311, 1518 | 3134.4702 |
| 538 | 6,371 | 4 | 28, 45, 49, 126, 210 | 345.8685 |
| 344 | 3,741 | 4 | 33, 60, 96, 90, 99 | 278.8907 |
| 448 | 10,836 | 4 | 82, 115, 205, 492, 1312 | 1956.2039 |
| 512 | 12,467 | 4 | 82, 115, 205, 492, 1312 | 1956.2039 |
| 640 | 3,766 | 4 | 143, 182, 936, 3003, 2288 | 6137.9500 |
| 662 | 1,823 | 3 | 11, 14, 121, 1, 176 | 282.9565 |

The best constant rows on the two benchmarks use k equal to
(340, 391, 2907, 3876, 4488) and (1008, 1722, 1911, 4557, 7707).
Their bounds including lift error are .997784021 and .999261227.
The other five rows in each case have no equal pairs.

## Independent upper bound and signed triples

For either benchmark, allow ratios 1, 2 or 1/2 up to sign.
Cross-multiplication is still exact by the stronger bound using
three times the maximum product. In a row group all vertices
with equal odd parts of \(k_i/(b_j-a_i)\), removing every power
of two in the numerator and denominator. Each eligible grouping
is contained in such a class. Connect each class by a tree.
A cycle in the resulting multigraph must have at least two
colors since a single row contains a forest. Contract consecutive
same-color steps in a simple cycle, including across its start.
The remaining cycle has distinct adjacent colors and at least
two vertices. Multiplying the rational equalities of odd parts
cancels every k. This forces equal products of the odd parts of
the gaps on the two sides of the cycle.

The [independent enumeration](gfn_discovery_carry_triples.py)
rejected all 150, 1,200, 9,450 and 37,440 possibilities of lengths
2 through 5 on **each** benchmark. The union is a forest and
has at most four edges. Thus even grouping more than two inputs
cannot save over four of thirty ordinary products by this route
on these fixtures. The argument makes no population-wide claim.

For the actual last inverse join the first root in the transform
bank has order four. Write \(w^2=-1\bmod q,\ z=\mathrm{round}(Rw/q)\).
The rounded high product at input x produces
\(xw-q\,\mathrm{round}(xz/R)\), bounded by
\(q/2+|x||Rw-qz|/R\). The two choices of root give equal absolute
residual. Keep the existing plain-branch bin bounds and every
earlier stage. With this tighter last product the largest sum
of any three variable magnitudes fits signed 32 bits at both
benchmarks. This refinement is used for narrow operands only.

Exhausting the 450 assignments of common vertex, complementary
pairs and two distinct row colors gave 11 and 10 feasible patterns,
respectively, counting each by its least allowed scalar.

| d | Chosen k | Zero-based triples | Sum bounds |
| ---: | --- | --- | --- |
| 484 | 266, 323, 3135, 4180, 4840 | 234, 012 | 1,892,155,389 and 1,903,663,831 |
| 538 | 224, 360, 396, 1407, 2457 | 012, 034 | 2,013,261,889 and 1,990,132,921 |

The hybrid uses two shared products, four ordinary paired rows
of three products and two special rows of two products. For
example the ABC row evaluates

\[
 w(u_A+u_B+u_C)+(u_D+w_E)(u_E+w_D)-u_Du_E-w_Dw_E.
\]

The other special row uses the AB complement. The resulting
18 wide products improve on the original 20. In this partition
model, any row of two products needs a triple, costing two
of the four forest edges, or a larger class. One product needs
all four edges. Thus with both shared products charged the
18-product construction attains the lower bound. It also
keeps both cross-products live separately and spends extra
operations forming the complementary terms.

## Arithmetic checks

The pair winners and five feasible constant rows passed 144
short signed squares and 50,688 synthesized inverse words over
seven fixtures. Retaining every source bit in the tag would have
given 2,697 mistakes among 5,376 positions. The two triple plans
passed 24 additional squares and 8,448 words. The old tag was
wrong at 430 of 896 positions. At the two benchmarks these tests
also covered 216 ordinary imports and 384 redraws in all.

The [host replay](gfn_discovery_carry_pivot_chain.py) compared
the generated conversion with the paired formula on every actual
inverse in each of three runs at d = 484. It also checked the
hybrid on every call of the triple run. Each basis received its
own initial image, witness, restart decoder and signed range
limits. The independent dense reference checks the original
polynomial shape, carried digits and second square in integer
arithmetic. The larger radius enters the drift bound for the
nearest-only negative control.

| Basis | Guaranteed nearest-only misses | Observed misses | Inverted tags detected |
| --- | ---: | ---: | ---: |
| Pairs | 633,439 | 636,304 | 5/5 |
| Two triples | 627,973 | 636,304 | 5/5 |
| One pivot | 628,450 | 636,301 | 5/5 |

Each run matched 92,274,688 inverse and emitted words at
length 2,097,152. The first square followed the 142-epoch
cooperative schedule with multiplier one and the second
used the independent exit with multiplier three. Six restarts
checked 25,165,824 ordinary words each and rejected three
parity faults each. Both witness wrap cases passed for all
three bases under Clang undefined-behavior sanitization.
These are short trajectories at full width.

## Compiler comparison

The [offline sm_75 probes](gfn_discovery_carry_pivot_work.py)
count the 65,536 regular warp visits, seed paths, sign path
and idle work. The second price adds one extra unit for each
wide multiply or multiply-add, including 64-bit low products,
address arithmetic and setup. Both output multipliers agreed
at each fixture. These are virtual instructions. The table
reports both prices for the entire isolated carry.

| First rows | d = 484 unit | d = 484 extra wide | d = 538 unit | d = 538 extra wide |
| --- | ---: | ---: | ---: | ---: |
| Original paired | 32,603,655 | 40,602,183 | 32,734,727 | 40,733,255 |
| Original plain | 31,686,215 | 40,340,423 | 31,817,287 | 40,471,495 |
| Pair scales, plain | 31,357,767 | 39,749,703 | 31,423,879 | 39,815,815 |
| Explicit pairs | 31,292,199 | 39,684,135 | 31,358,311 | 39,750,247 |
| One pivot, grouped | 31,554,983 | 39,946,919 | 31,489,479 | 39,881,415 |
| Triple scales, plain | 31,555,015 | 39,946,951 | 31,620,551 | 40,012,487 |
| Explicit triples | 31,358,311 | 39,750,247 | 31,423,847 | 39,815,783 |
| Triple hybrid | 32,341,831 | 40,209,223 | 32,407,367 | 40,274,759 |

The hybrid lost to plain dots on the same scales at both
prices. It raised peak live virtual words to 43 from 39 for
the original and the explicit groupings. The compiler already
shared products in the plain versions with repeated coefficients.
Pair scales with plain dots cost 128 wide sites per loop,
the same as explicit pairs and four fewer than original
plain dots. Spelling out the narrow pairs saved one site
per regular or seed warp and reduced peak virtual words from
46 and 43 to 39. The combined result includes changing the
basis, parity rule and arithmetic.

## Complete schedule

The interval below includes the actual transform columns, middle,
142-epoch dispatch, idle work, seams and final exit. It uses
1,583 internal steps and a final step with multiplier three.
The grid synchronization is a stub. The unit is a Clang PTX
warp instruction visit.

| Implementation | d = 484 | d = 538 |
| --- | ---: | ---: |
| Original paired K | 298,297,707,929 | 298,505,194,905 |
| Original plain | 296,843,665,129 | 297,051,152,105 |
| Pair scales, plain | 296,324,013,993 | 296,427,990,905 |
| Explicit pairs | 296,220,153,793 | 296,324,130,705 |
| Constant row, plain | 296,947,175,193 | 296,843,548,417 |
| Constant row, grouped | 296,635,594,593 | 296,531,967,817 |
| Two triples, plain | 296,635,711,305 | 296,739,454,793 |
| Two triples, permuted paired | 298,297,474,505 | 298,401,217,993 |
| Two triples, hybrid | 297,882,033,705 | 297,985,777,193 |
| Two triples, grouped | 296,324,130,705 | 296,427,874,193 |
| Earlier double-even | 296,324,264,400 | 296,428,007,888 |
| Double-even, plain | 294,766,361,400 | 294,870,104,888 |
| Double-even with pair scales, plain | 294,558,524,288 | 294,662,267,776 |
| Double-even with explicit pairs | 294,454,664,088 | 294,558,407,576 |

Explicit pairs reduce visits versus K by .696470% and .730662%.
Against the ordinary products on K's scales the reductions are
.210047% and .244746%. On the same new scales the incremental
reductions are .035050% and .035037%.

Doubling both sets of cofactors retains exactly the same first
matrix. It restores the earlier direct parity path. Both pair
winners meet the original .995 guard after doubling. Their lift
bounds including error are .996987195 and .995293414. They passed
24 more short squares. In the isolated comparison both multipliers
agreed, with 30,240,551 and 30,306,087 visits, or 38,632,487 and
38,698,023 with the wide surcharge. Live words are 40 for each.
The combined savings versus K are 1.288325% and 1.322184% in
the complete interval. Compared with the earlier double-even plan
the savings are .630931% and .630710%. Compared with plain dots
on that earlier basis, they are only **.105744% and .105707%**
(1.001059× and 1.001058× in visit counts). On the same new
scales the last explicit regrouping saves .035260% and .035247%.

The doubled pair run at d = 484 matched another 92,274,688
inverse and emitted words. The guaranteed nearest-only miss
count was 630,712 and the actual count 636,304. Five congruent
aliases survived, five flipped parity bits failed, and both
restarts and witness draws passed.

## Decision and reproduction

Retire additional equal-pair searches on these two fixtures.
Four direct products is the sharp grouping ceiling and the
18-product hybrid lost the matched comparison. Keep the
double-even explicit pairs for a possible matched native
comparison against the earlier double-even paired and plain
versions. The [earlier native experiment](gfn_discovery_dot.md#arithmetic-result)
shows why the number of dependency waits and encoded spacing
matter. Compare decoded values across scales, verify register
pressure and measure sustained time including setup, restarts,
verification and independent replay before giving elapsed credit.
The fixture results leave population coverage and amortized
coefficient selection costs open.

The [42-bit reference](gfn_discovery_prefix42.md) remains
95,750.485438 modeled T4-years for .500088989126348 conditional
delivery. Its 1,591,069 jobs, 3,169,437 retry grants and
322,930,246,719 screening windows still rely on modeled deep
survival, prime calibration, incident ceilings and throughput.
This experiment measures arithmetic correctness and compiler
counts. The prize search requires a complete candidate and proof.

Use the [pinned offline environment](gfn_discovery_prefix42.md#reproduction)
on one low-priority thread. The trajectory runs also need the
existing Clang, UBSan and GMP host setup.

~~~sh
python -B gfn_discovery_carry_pivot.py
python -B gfn_discovery_carry_triples.py
python -B gfn_discovery_carry_pivot_work.py
python -B gfn_discovery_carry_pivot_chain.py
python -B gfn_discovery_carry_pivot_chain.py --even
~~~

The five reported M4 runs used 3.48, 1.54, 47.38, 51.20 and
23.27 CPU seconds. Peak resident memory was 351,862,784 bytes.
Development and independent checks are additional. No GPU or
Colab time. The deeper screen and reserved tags stayed sealed.
