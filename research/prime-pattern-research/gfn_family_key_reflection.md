# How many screening keys can the 13-prime trick merge?

The shared six-rotation mask more than doubled the speed of one
[ordinary-prime search](prime_thirteen_neighbors.md). On the prize
grid, **six fixed reflections can reconstruct at most 203 of 5,350
lookup values** if each step must land on another value in the list.
A larger set connects 3,520 of the values. **Every one of those
3,520 still has to appear in a comparison** when screening the
planned prefix directly. Moving both ends of a comparison together
saves zero further keys after the 22 already empty rows are removed.

Retain **93,490.705158 conditional T4-years** for modeled probability
0.500089126765061 of discovery and proof delivery, assuming the
[existing supply, timing and error model](gfn_family_intervals.md).
The late screening kernel accounts for 1.650% of the total.
This study uses no new device timings.

## Which comparisons could be shared?

The candidate is \(b^N+1\), \(b=xy\), \(N=2^{21}\). A column x
is a product of three field primes. A row y comprises two field
primes times an even multiplier d in 458 through 638. Each
admissible pair uses five distinct fields. The [lookup code](gfn_discovery_grid_reference.py)
multiplies both sides by a common unit, including the powered
cube of the product of 54 column fields and a representation
scale. Divide it out at prime q. We now compare \(x^{-N}\) with
\(-y^N\). Their equality is precisely the divisibility test.

Grant free grouping by second or sixth powers, with the original
signs, rotations and final confirmation available for free.
This gives labels \(a^E\) for \(a=1/x\) or \(a=y\), \(E=2N\)
or \(6N\). Collisions of these labels alone are insufficient
to certify a divisor. A reflection exchanges z with \(H/z\).

### Why preserving both endpoints matters

Any common sequence of nonzero scalings and inversions acts as
\(z\mapsto cz\) or \(z\mapsto c/z\). It preserves a ratio or
inverts it. As a rational identity on the folded labels the ratio
therefore determines \(b^E\) up to inversion. Positive rational
bases have unique positive E-th roots. Two column labels or two
row labels cannot realize this ratio. Before taking powers their
larger-to-smaller ratio is below \(2^{90}\), while every admissible
b exceeds \(2^{158}\). Another column-row pair must give exactly
the **same b**. This argument permits arbitrary intermediate
values. It concerns identities holding over the rationals. At a
single modulus different powers can coincide.

The [coverage audit](gfn_family_key_coverage.py) restored the 6,324,871
raw positions for 5,801,814 original owners. Because every field
is a prime larger than d, the unordered five fields and d identify
b exactly. At each d we grouped all positions by 58-bit masks
and independently by combinatorial ranks of sorted indices.
The first occurrences agreed position by position with the saved
owners. Both methods agreed on every unique presentation. The
[42-bit inventory](gfn_discovery_prefix42.py) reproduced the mask
and the price-ordered cell digest
<code>549197ac2cb4168e067531d3a58cd11f990bc6b5581ecf2963b9418248ca378b</code>.

| Distinct bases | All positions | One position | Two | Three | Four | Required columns / rows |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3,603,715 | 3,927,959 | 3,288,344 | 306,584 | 8,701 | 86 | 2,675 / 2,675 |
| 3,418,894 | 3,734,502 | 3,112,028 | 298,210 | 8,570 | 86 | 2,675 / 2,653 |

Each single-position base forces both endpoints. Every column in
the prefix has at least 687 such bases. In the full list, each
column has at least 791 and each row at least 1,041. The only
optional rows in the prefix have zero positions even after allowing
all alternative representations. Reconstructing the entire prefix
from the mandatory keys alone required no reassignments. Under the
linear sensitivity model below, dropping these empty rows alone
would be worth 6.342052 T4-years, 0.006784% of the total. They are
a consequence of the rank cut. All 3,520 keys in the large component
below, including its redundant generators, are forced in both lists.

### Even choosing the jobs in hindsight

Allow any 1,582,313 distinct primaries from the public survivors,
chosen anew at each modulus. Require one native row-column comparison
per chosen base. Count even duplicate presentations in a rectangle's
capacity. Write A for the full 2,675 by 2,675 binary matrix of
3,927,959 live positions and \(U=2A-\mathbf1\), subtracting one at
every entry. Dot products of signed rows equal 2,675 minus twice
their Hamming distance. The maximum absolute Gram row sums on the
two axes were 323,069 and 328,781. Both gave
\(\operatorname{tr}((UU^\top)^2)=102{,}684{,}049{,}745\).
The square of the largest Gram eigenvalue is at most this trace,
so \(\|U\|_2^2\le320{,}444\) after rounding upward.

If k keys are present, their maximum rectangle area is
\(s=\lfloor k^2/4\rfloor\). Applying the norm to the two indicator
vectors gives capacity at most
\[
\min\left(s,\left\lfloor(s+\sqrt{320444s})/2\right\rfloor\right).
\]
At 3,036 keys the bound is 1,581,814 positions. At 3,037 it is
1,582,715. Thus **at least 3,037 keys** are required even here.
The two measured CPU ratios would allow only 2,407 or 2,584
keys under linear scaling, with capacities at most 1,064,843 and
1,200,318. This argument leaves open other tests that avoid
presenting some pairs, for instance by separate sign information.

## Counting individual values that can be reconstructed

### Fixed rational pivots

For a permanent reflection edge between two labels the pivot
equals the E-th power of their rational product. Three cases
are disjoint by factorization in the large field primes.

* Two reciprocal triples allow at most 10 unordered partitions
  of six labelled occurrences. Repeated primes can reduce this
  count. Two rows give at most three partitions of four fields
  times four ordered factorizations of their small multiplier
  product, hence at most 12.
* In a mixed product \(y/x\) without cancellation the reduced
  fraction fixes both keys. With one cancellation, the surviving
  row field and d are fixed. The maximum number of partners at
  that d is 15, improved to 13 by counting actual products.
* With two cancellations the product is \(d/w\) for the remaining
  column field w. Indexing the triples by their contained pairs
  gives a maximum of 34. An independent GCD enumeration of all
  mixed products reproduced the counts and components.

With each edge required to land on a represented key, six pivots
buy at most the sum of the six highest multiplicities. The five
pivots d = 614 with zero-based field indices 10–14 give 34 edges
each. The sixth, (610, 9), gives 33. These 203 edges form a forest
on 268 touched keys in 65 components. Keeping one value in each
component attains **203 reconstructions**, 3.7944% of all keys.
Direct rational substitutions matched every edge. All 61 × 54
choices of \(d/w\) together give 1,046 nonempty pivots, 10,922
edges, a single 3,520-key component and 1,830 isolated keys.
Two graph traversals agreed. This last partition is specific
to the two-cancellation pivots. The six-pivot maximum allows
paths via existing labels only. Products of arbitrary chains
via unrepresented values would enlarge the available actions.

### Accidental coincidences and one adaptive pivot

All late primes are larger than \(2^{70}\). For distinct positive
rational quantities with ratio \(A/B\), \(A,B<2^h\), coincident
E-th powers imply \(q\mid A^E-B^E\). The nonzero absolute difference
is less than \(2^{hE}\), so at most \(\lfloor hE/70\rfloor\)
different late primes qualify. All denominators are units.
Direct equality uses widths 90, 160 and 70 for two columns, a
mixed pair and two rows. Reflection with H = 1 compares pair
products to one with widths 180, 90 and 140. No positive rational
pair product is exactly one here.

To let H adapt to q, first collapse direct equalities, choosing
one representative per value. Suppose the involution then removes
f more values in disjoint nontrivial pairs. A single rational
product occurs at most M times. Use the initial conservative
M = 54, allowing any column field as the one cancellation. At
least \(f(f-M)/2\) unordered pairs of those edges have different
rational products that agree after powering modulo q. A negative
lower bound is harmless. For type i counting columns in an edge,
there are \(n_i=\binom{2675}{i}\binom{2675}{2-i}\) choices.
The ratio between products of types \(i\le j\) has width
\(70(2-i)+90j\). Sum the integer bound over all pairs of edges,
using \(\binom{n_i}{2}\) within a type and \(n_i n_j\) across
types. Charging even the slots with identical rational products
in this sum only increases the budget D for unequal products.

| E | Direct coincidences | H = 1 extra | D | Mean f ceiling at plan depth |
| --- | ---: | ---: | ---: | ---: |
| 2N | 102,888,428,058,000 | 107,163,159,369,975 | 1,349,374,568,952,762,276,575 | 235.727 |
| 6N | 308,665,294,906,100 | 321,489,485,265,550 | 4,048,123,758,051,681,744,100 | 386.504 |

With P a lower bound on the number of primes, the second moment
inequality gives
\[
\bar f\le\frac{M+\sqrt{M^2+8D/P}}{2}.
\]
This is an average over primes, allowing a different H on each.
For six fixed pivots from rational pairs use instead the loose
accidental edge budget
\(\binom{5350}{2}(\lfloor160E/70\rfloor+6\lfloor320E/70\rfloor)\).
At 6N it allows fewer than 0.08492 extra removals per prime on
average at the chosen depth. The bound holds uniformly over fixed
menus because each unequal ratio obeys the same height bound.

## Gate population and time sensitivity

Write \(q=1+2^{22}k\). The adopted late range starts at
\(k=2^{48}\) and stops just before \(442688211600\cdot2^{22}\).
A second experiment covers every stop from \(5\cdot2^{58}\)
through \(2^{61}\), using the shortest prefix for the prime
lower bound and the longest for the composite upper bound.
Both samples draw \(2^{20}\) raw k uniformly with replacement.

At primes, \(q\equiv1\bmod8\) ensures the base-two Euler test
passes. Count passing composites even before the small-prime
mask and grant them the entire lookup free. For observed count
r and candidate mean m, invert the one-sided Chernoff bound with
exponent \(m-r+r\log(r/m)\ge27\), using m when r is zero.
The four bounds together have failure probability at most
\(4e^{-27}<7.52\cdot10^{-12}\) under iid uniform sampling.
The resulting price statements depend on this sampling assumption.

| Seed | Observed primes in prefix | Composite passes | Mean bounds | Prime floor P | Composite cap C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20261223971 | 36,979 | 0 | 35,583 / 27 | 62,999,146,794,620,352 | 47,803,079,095,488 |
| 20261223972 | 23,214 | 0 | 22,112 / 27 | 48,618,866,581,962,752 | 59,366,380,142,592 |

Spread the late kernel price equally over its passing gates and
linearly over all keys, granting free grouping and recovery.
A prime removal fraction bounded by u at P gives a total bound
\((uP+C)/(P+C)\). Both u and the composite allowance shrink
as the true prime count increases. Every other job, check, retry,
proof, batch and earlier-screen charge stays in the calculation.
The fixed late fee in T4-years is
\[
442621102736\cdot0.070374079\cdot1.25^2/31557600
=1542.271733424.
\]
Copying the observed CPU ratios literally would save 848.252 or
797.181 T4-years. Even a sixfold kernel improvement would save
1,285.226, or 1.375% of the campaign. Here are the mathematical
ceilings under the linear assignment, rounded up. The last
column uses the longest tariff with the simultaneous bounds.

| Allowed merging | Chosen depth, T4-years | Any supported stop, T4-years |
| --- | ---: | ---: |
| Equality, 2N | 1.169843 | 2.336642 |
| Also inversion, 2N | 1.170333 | 2.337430 |
| Any one pivot per q, 2N | 69.072478 | 96.786773 |
| Equality, 6N | 1.170784 | 2.338155 |
| Also inversion, 6N | 1.172254 | 2.340519 |
| Any one pivot per q, 6N | 112.505571 | 158.227064 |
| Up to six preselected pair pivots, 6N | 59.669307 | 74.962069 |

The adaptive 6N limit is 0.12034% at the chosen depth and at
most 0.16925% of the incumbent cost in incremental savings
across the menu. Both clear the predeclared retirement test.
For a larger fixed menu, sum the largest multiplicities and
replace each below 15 by 15. Add the accidental budget linearly
per pivot and treat every edge as useful. Even this relaxation
needs **at least 98 or 91 pivots** to permit the respective
55.00015% or 51.68874% kernel reductions, at either price bound.
Neither the graph nor these prices demonstrate a device speedup.

## Reproduction and controls

Use the [offline environment](gfn_fourth_partial.md#reproduction)
with Python 3.12, NumPy 2.5.5, gmpy2 2.3.2 and python-flint 0.9.0,
one thread with low scheduling priority. Keep assertions enabled.

~~~sh
python -B gfn_family_key_reflection.py
python -B gfn_family_key_reflection.py --menu
python -B gfn_family_key_reflection_check.py
python -B gfn_family_key_palette.py
python -B gfn_family_key_coverage.py
~~~

* The [gate replay](gfn_family_key_reflection_check.py) reconstructed
  both byte streams using rejection sampling, classified primes
  before checking Euler residues, and matched both SHA-256 digests
  pinned in its source. The [first pass](gfn_family_key_reflection.py)
  uses GMP for Euler and the replay uses FLINT. Both use FLINT
  for primality. Independent counting and a rounded integer
  discriminant check agreed on the price limits.
* On reduced grids 514,960 nonzero pivots at 478 gates agreed
  with explicit orbit counting. Setting the multiplicity to one
  broke the inequality once. At eight public 41-bit prime gates,
  direct plus extra inversion reductions were 465 + 445 at 2N
  and 984 + 917 at 6N. At eight synthetic primes per width
  71–83 all four counts were zero over 556,400 input labels.
  For those controls d became 5d, outside the candidate strip.
  The [six-pivot test](gfn_family_key_palette.py) recovered all
  21,112 expected edges over 104 primes and rejected 624 damaged
  pivots. The control panels illustrate the mechanism only.
* The five reported M4 processes used 22.65, 4.60, 9.12, 4.62
  and 12.86 CPU seconds, with wall times 25.86, 4.85, 9.32, 4.65
  and 13.58 seconds. The final coverage run peaked at 505,036,800
  resident bytes. The earlier coverage pilot used 12.02 CPU
  seconds and peaked at 544,030,720 bytes. No GPU, Colab,
  43-bit candidate outcomes or reserved five-set outcomes used.

## Protocol before looking at the key coincidences · December 23, 2026

The [ordinary-prime computation](prime_thirteen_neighbors.md)
used one modular reduction to identify all rotations choosing a
composite member in a given row. Most of the arithmetic was then
common across six choices. For the [prize grid](gfn_discovery_parity_screen.md)
the same sort of saving would need systematic relationships between
the final modular lookups. Start with exact equalities, then allow
all sixth roots of unity, inversion, and a freely chosen reflection
pivot at **each** prime. This is a grant of free recognition and
decoding, including any necessary distinctions for confirmation.

* Keep all 2,675 columns and 2,675 rows, all late windows through
  82.6875 bits, the 42-bit ordering, 1,582,313 primaries, 3,152,037
  recovery grants and all existing charges. Use the
  [93,490.705158 conditional T4-year plan](gfn_family_intervals.md).
  Compare the late kernel fee with literal transfer of the two
  observed mask ratios and a perfect sixfold price. Include both
  25% reserves. Leave batches, proofs, independent replays and
  the earlier screen in the price. Do not credit a timing without
  replicated device evidence.
* Normalize the keys by their common unit. Treat a class of equal
  sixth powers of the keys as one lookup. Also test second powers.
  On each resulting set, merge each value z with H/z, first for
  H = 1, then allowing an arbitrary common nonzero H per modulus.
  Bound all savings across the late primes using the sizes of
  differences of powered positive integers. Bound the number of
  occurrences of one exact rational pair product separately.
  For adaptive H count collisions between *two pairs* before
  averaging with the second moment. Check the capacity proof by
  independent counting, and each inequality by exhaustive pivot
  search on reduced panels.
* Check direct and fixed-reflection merges on public controls at
  41 bits. For each bit width 71 through 83, use the first eight
  primes in the first late window of that width, using synthetic
  5d outside the original candidate strip. Require agreement of
  normalized powers with a separate power computation and complete
  equality counts. These panels illustrate scaling. Use no real
  high-column hit outcomes in either the panels or the bounds.
* Count prime gates conservatively. Use 2^20 uniform raw k in the
  late interval with replacement from Python 3.12 Random(20261223971).
  Check the base-two Euler test before the small mask, certify
  prime passes with FLINT and charge every passing composite a
  completely free join. Use one-sided Chernoff likelihood bounds
  with exponent 27 on the prime and composite counts. Verify by
  another implementation and check the sample digest. The
  probability statement assumes iid uniform draws. Keep the
  deterministic prime-key limits separate.
* Give the merges time proportional to the number of all lookup
  keys removed, even for stages that retain all their work.
  Retire this mechanism if even a free adaptive reflection with
  six rotations under that tariff saves less than 0.25% of the
  fixed campaign. Reassess whether the upper bound justifies
  repricing depth. The conclusion concerns these specific
  equivalences and work model. Use one low-priority M4 thread,
  sealed 43-bit and five-set outcomes, no GPU or Colab.

## Extension to the supported depth menu

The first fixed-depth calculation gives a saving limit under
0.121% with an arbitrary pivot. Bound the *incremental* work
saved at **every** cutoff from k = 5·2^58 up to k = 2^61
using one event for all prefixes. Every list contains the
shortest prefix and lies in the longest. Sample 2^20 uniform
positions over the full interval starting at k = 2^48 with
seed 20261223972. Take a lower Chernoff bound for primes in
the shortest prefix and an upper one for passing composites
in the complete interval. Use independent gate classification
and a second calculation of the bounds and price. The
comparison keeps the same candidate list before and after
folding at each depth, preserving its delivery probability.
No favorable new supply or sorting credit.

For the finite pivot audit, enumerate every nonzero pivot
at progression primes between 257 and 2,048, with small powers
and two- and six-way folds. Compare representative counting
against direct orbits. Test the product multiplicity exception
and the per-prime energy inequality, and check the integer
bounds on the global sum. Keep the initial cap of 54 in
the price comparison.

## The repeated product found in the bound

Two different cancellations give the same rational product
34 times at d = 614 and field index 10, and also at 11.
Refine the one-cancellation bound using incidences per
multiplier and field. Verify the exact largest repeated
product by a separate integer check. Freeze a menu of up
to six distinct pivots, each the powered value of an actual
pair product, held fixed as a rational across all primes.
Allow a lookup to be reconstructed from another by a chain
of these involutions and free rotations. Determine the best
permanent saving by ordering the pivots by multiplicity and
checking an acyclic spanning set. Count additional accidental
edges modulo q by the integer height bound over all primes,
uniformly in the preselected menu. Test the graph independently
by explicit rational closure and at the 104 synthetic high
controls, rescaling the input rows by five for those checks.
Include a damaged pivot. Price the result at fixed depth and
using the uniform prefix bounds. Keep the original adaptive
single-pivot price with cap 54 as the prior decision test.

Each step in the graph joins two existing keys. A path can
reuse intermediate labels already required by the screen.
Counting an arbitrary product of several pivots as one free
lookup would enlarge the menu. The bounds here charge one
edge per recovered key and allow the six pivot constants
and all reconstruction operations for free.

## What would be needed to reproduce the measured speedup?

The two-cancellation census gives a maximum of 34 and a top
six total of 203. The other multiplicities are at most 15.
For an arbitrary menu size, upper-bound permanent merges by
the sum of the largest product multiplicities, assuming all
edges are useful. Substitute 15 for every smaller group as
an upper relaxation. Charge all accidental pair-to-pivot
coincidences exactly as for six, growing the budget linearly.
Find the first menu size for which this upper bound permits
each observed mask saving as a fraction of the entire late
kernel at fixed depth. Repeat with the simultaneous prefix
allowance. Separately measure how much of the graph can be
recovered using all 61 × 54 choices d divided by one field.
Do not infer that disconnected components in this subgraph
are disconnected for other pivot types. Replay components
with a second traversal and confirm the precise permanent
six-pivot result.

## Does one large component let us skip the lookups?

There is one connected component of 3,520 keys. Test whether
moving **both endpoints** of a required comparison together
via fixed rational reflections and scalings can move it to
another distinct candidate. Measure on all 3,603,715 public
42-bit survivors and on the 3,418,894-rank campaign prefix.
Allow every existing presentation of each base. Count unique
presentations, how many keys are mandatory there, and how many
such keys lie in the large component. Check by two independent
ways of matching five-sets within multiplier and verify the
frozen public mask, owner ranks and consistency at the two cuts.
If any key is optional, determine whether every remaining key
suffices simultaneously.

Even grant the policy the ability to choose any 1,582,313
final primary jobs in hindsight at each gate, preserving
their direct two-axis comparisons on some presentation.
Use the plus/minus-one incidence matrix, all duplicates
included for an upper bound on capacity. Bound its operator
norm with both absolute Gram row sums and the trace of
the fourth power. Check the trace by both axes. Determine
whether the minimum number of direct keys already rules
out the two measured mask gains. The restriction here is
to moving a comparison intact to another native pair.
Allowing a new comparison function or a candidate-specific
shortcut changes that restriction. Keep late labels sealed.

## Why are 22 rows optional?

The rank prefix needed only 2,653 rows using every presentation.
Count separately how many of those 22 unused rows have native
owners in the prefix and how many have any admissible presentation
at all. Check the mandatory sets by a second procedure using
five-set ranks and total owner multiplicities. Count distinct
first owners requiring reassignment, then reconstruct a full
mapping from the retained keys to all ranks. Compute the
incremental gain over just dropping empty native rows. Price
both kinds of removal only as a sensitivity test.
