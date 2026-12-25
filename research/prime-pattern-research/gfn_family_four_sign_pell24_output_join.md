# Can a three-product destination share a 22-product output?

## Protocol · December 24, 2026

Use the [same full signed box](gfn_family_four_sign_pell24_output_shared.md)
and the uniform necessary level bound $T\le2615$. The five output
destinations may choose different pivots. Give them arbitrary field
coefficients and allow overlap within and across rows. Price explicit
preparation after the arithmetic test. Primary threshold is at most
22 wide products in the output. The two viable patterns have at
least one three-product row with a different row taking four or
fewer, or at least three four-product rows. Start with the first
and reuse the complete set of 174,462 partially specified vectors.
Include every positive completion and all 11 lead choices. Allow
single-product savings even when all five tail inputs are needed.

Project out the unspecified coordinate. For three tail terms use an
exhaustive signed-minor table to recognize a subspace. Distinguish
a relation imposing a single value on the missing coefficient from
an entire family left free. Require an independent check of projection
coverage, positive and negative controls, and original cofactor
replay on improving results. Record omissions and counts at each
stage. Challenge any improvement with range checks, preparation,
pivot costs and the existing comparison with scalar. Price the
complete discovery process only with evidence of a net gain. Use
one low-priority local CPU thread without GPU or cloud work.

## Extension before testing three four-product rows

The initial search left seven near misses and excluded an eight-cut
schedule containing any three-product row. The second necessary
pattern requires at least three rows costing four. In a preliminary
ratio count there were 54 assignments with three such disjoint
rows. Requiring only two disjoint four-product rows leaves 124,178
primitive component states with 49,746,586 completions before
deduplication. For every one of those states, admit arbitrary
overlap in the remaining rows. Test for any third four-product
row first. Recover the exact cost of every survivor with the full
rank routine and all six pivots. Use 22 products as the threshold
again. Include the case of two more four-product rows with one
six-product row. Recheck that the 54 disjoint assignments pass
the filter. This leaves zero or one disjoint four-product row as a
separate case if the test succeeds in excluding eight savings.

## A necessary pattern for 22

Under the stated guard, **a row costing three products rules out
22 overall**, even with arbitrary overlap in the other rows.
The same holds when two destinations each admit a disjoint
four-product formula. This closes both classes, including all
choices of positive scales up to the sum guard. The remaining
case has at least three four-product rows and at most one that
can reach four disjointly. At least two rows therefore need
overlapping preparations. The global overlap optimum remains open.

## Two simultaneous equations

Write $M=2^{18}$, $p=1+2MP$ with destination parameter $P$.
Use the previous [six offsets and scales](gfn_family_four_sign_pell24_output_global.md#full-envelope).
At pivot $h$ the normalized tail on slot $i$ is

$$
z_i=\frac{\lambda_i(t_i-t_h)}{M(t_i-P)}\pmod p.
$$

Retain a leading word with shift $s=0$ or one signed coordinate.
Eliminate the head from any remaining head words. Each difference
is a legal tail, and independent tails extend to rank three by units
if fewer than three suffice. A four-product representation exists
exactly when $z-s$ belongs to a space spanned by three short words.
All its coordinates are nonzero. Each primitive word has absolute
sum at most three and squared norm at most five.

The [Python census](gfn_family_four_sign_pell24_output_spaces.py)
and [C++ solver](gfn_family_four_sign_pell24_output_join.cpp)
enumerate the 187,460 triples of the 105 primitive words up to sign.
All three-column determinants have absolute value below 12. The
ten signed complementary minors form a skew matrix whose nonzero
rows span the annihilator of the three words. A nonzero minor
establishes the rank in every field. Proportionality of the lists
also lifts by the small bound on cross products. Dropping triples
with a zero column gives **28,100** different rank-three spaces.

Move the single unspecified multiplier to slot zero of the tail.
If the first row of the skew matrix is nonzero, take it as a
primitive normal $a$ with $a_0=0$ and any independent second normal
$b$. Then $b_0\ne0$. If that first row vanishes, both normals
avoid the free position. The independent table reconstructs the
original complementary minor list from its chosen $a,b$.

| Projection on four known slots | With parallel columns | Without | Total |
| --- | ---: | ---: | ---: |
| Rank three, a unique completion in the field | 13,816 | 13,872 | 27,688 |
| Rank two, the free slot drops out | 364 | 48 | 412 |

For the first group only 1,036 different projected normals occur.
The second group also uses these normals. On any first match solve

$$
a\cdot(z-s)=0,\qquad
b_0\frac{t_0-t_h}{M(t_0-P)}\lambda_0 =
b\cdot s - \sum_{j=1}^4 b_j z_j\pmod p.
$$

Use the same lead in both equations. Keep a nonzero solution only
within the remaining positive budget. When $b_0=0$, a match leaves
every value possible. If the free multiplier is the chosen pivot,
all five tails are already known. Isolate one of them, demand its
actual value, and propagate any success across all completions.

The accelerated test represents a residue $z$ by
$\lfloor2^{32}z/p\rfloor$ modulo $2^{32}$. For a successful
normal $a$, the distance to zero on this circle is bounded by

$$
\lVert a\rVert_1 + 2^{32}\lVert a\rVert_\infty/p.
$$

The first part covers every rounding error and the second covers
the signed lead. Four coordinates and Euclidean norm at most
$\sqrt{125}$ give a bound below 80. For the five-coordinate
rank-four check the norm is at most 25 and the bound is below 160.
With entries through two on five coordinates a bound of 20 suffices.
Test every hit in the original field.

## A three-product row anywhere

Start with the [three-product seeds](gfn_family_four_sign_pell24_output_three.cpp).
Their 174,462 five-tuples have 141,268,095 completions with
multiplicity and 141,267,700 distinct six-tuples. Check every
other field at every pivot until the result covers the entire
remaining interval. Five seeds allow all their completions. Exactly
11,857 completions admit another row of length at most four,
giving **11,856 distinct settings**. One vector occurs from two
three-product rows. No seed at any completion has two other rows
of length at most four.

As a control, rerun the join with the independent Python table.
Reverse the order of the other slots and change the isolated
coordinate when all are known. Evaluate $\lambda_i(C_h-C_i)/(MC_h)$
from the full cofactors modulo the destination and explicitly
subtract each allowed lead. This mode uses integer residues for
every test. The sorted settings and destination masks matched
byte for byte.

The [unique double crossing](gfn_family_four_sign_pell24_output_shared.md#a-unique-double-crossing)
costs 24 even with unrestricted short words. For every other
possible improvement the three untouched rows must each save one.
Test them in increasing order of $P$, skipping the two matched
destinations. The [rank test](gfn_family_four_sign_pell24_output_shared.cpp)
uses 114,236 admissible normals. A second pass with direct modular
tests and cofactor substitution returns the same list.

| Condition | Distinct settings left |
| --- | ---: |
| A three-product row and another costing at most four | 11,856 |
| First remaining row costs at most five | 133 |
| Second also costs at most five | 7 |
| Third also costs at most five | 0 |

The seven finalists lie on four primitive directions. The rows below
list products in order of $P=2070,2067,2049,2015,2010$. The
multiples column records only the settings reaching this stage.
Other settings can tie at 23 products by failing an earlier
condition and recovering a saving in a later row.

| Primitive direction | Multiples | Products |
| --- | --- | --- |
| 32,1840,324,230,51,44 | 1 | 3,4,6,5,5 |
| 95,208,243,200,340,220 | 1 and 2 | 3,4,6,5,5 |
| 105,120,243,164,105,77 | 1, 2 and 3 | 3,6,4,5,5 |
| 150,232,567,175,20,55 | 1 | 3,6,5,4,5 |

## Two disjoint four-product rows anywhere

A disjoint two-cut schedule requires either a unit triple or two
disjoint equal or doubled pairs. Each imposes two rational ratios
on the multipliers. The [component search](gfn_family_four_sign_pell24_output_global.cpp)
combines the 870 patterns per field for every pair of fields and
reduces the connected components separately by their gcd. This
leaves 123,995 states with two components and 183 with three.
Keep one pair of destination labels for each state. Every
completion preserves both rows, so a third must be outside this
pair even when more than one label assignment produced the state.

Enumerate positive multiples of the heavier components. For
45,987,066 completions the last component is a single slot. Apply
the projected test to the entire remaining interval. For the other
3,759,520 completions use an adaptive first normal on all five
known slots. For each plane consider normals obtained by forcing
one coordinate to vanish. Choose least support and absolute sum,
preferring a normal through the first slot on ties. The exact
list has 332 first tests, including 60 pair tests. Every plane
keeps an independent second test.

Of the 49,746,586 completions with multiplicity, **336 distinct
settings** admit a third four-product row. Exactly 54 admit three
disjoint rows, matching the earlier direct three-pattern check.
Recompute all 10,080 pivot and field minima by the full rank test,
with every field allowed arbitrary overlap. There are 7,303
six-product rows, 1,765 five-product rows and 1,012 four-product
rows at fixed pivots. The optimal totals are 24 for 313 settings
and 23 for 23 settings. Thus at most one of the required four-product
rows in a 22-product solution could be realized disjointly.

## Input conversion needs at least 21 products

The [input conversion bound](gfn_family_four_sign_pell24_output_bridge_bound.py)
improves the earlier floor of 20 for the same bridge. The uniform
guard and $T\ge6$ imply $S\le2235$. Use the
proof of rational membership and private primes (local notes in `gfn_family_four_sign_pell24_overlap.md`)
for every destination of cost at most three. Call such a row cheap.
A forced row is one with a listed private prime missing from its
multiplier. Its three-space contains the corresponding coordinate
axis. The prior two-axis test (local notes in `gfn_family_four_sign_pell24_overlap.md`)
and exact tests of the outliers (local notes in `gfn_family_four_sign_pell24_overlap.md`)
exclude four cheap rows when two of them are forced. They also
exclude a two-term row with two further cheap rows if either of
the latter two is forced. At most one destination admits two
terms by the two-term intersection (local notes in `gfn_family_four_sign_pell24_lift.md`).

For the remaining cases represent a positive cone in a plane by
its two nonnegative primitive boundary rays $U,V$ after multiplying
the coordinates by their field gaps. Each boundary is found by
setting one coordinate to zero. Let $g$ be the gcd of all two-column
minors. Every positive integer point is $(xU+yV)/g$ with $x,y$
positive integers by Cramer's rule and Bézout. All minors vanish
modulo $g$, and a Bézout combination of the entries of $V$ equals
one. Thus $U=-cV$ modulo $g$ for a unique residue $c$, and
$y=cx+gw$. Intersect the resulting integer basis with the private
prime requirements by ordinary congruences. For a cheap row, each
four-coordinate projection must have a short-word normal. Relax
the projected inputs to all signed words of absolute sum at most
four. The check uses all 30,836 primitive non-coordinate normals
from their triples and evaluates the rational targets exactly.

* A two-term destination with two further unforced cheap rows
  leaves 761 primitive candidates under the marks. If destination
  zero is available for the latter two, only one other marked
  destination is required initially. None passes the projected tests
  for two additional rows.
* Four unforced cheap rows leave 220 candidates. With exactly one
  forced row, remove one forced coordinate and use the two-dimensional
  cone on the other four. There are 111 projected points and 851
  completions, with 847 distinct tuples including their other labels.
  The required projection tests exclude all cases.

With one two-term row the best remaining profile is bounded by
$2+3+4\cdot4=21$. Otherwise the best is bounded by $3\cdot3+3\cdot4=21$.
Each use of a weighted term counts separately. Apply the
[earlier input first-fork bound](gfn_family_four_sign_pell24_output.md#operation-count-and-limits)
to the two shortest rows. With $B$ products, row lengths $r,s$ and
at least $10-r-s$ binary preparations, the saving over 16 updates
is at most $16(30-B)-8(10-r-s)$. Maximizing this relaxation gives
**112** wide product equivalents, down from 128. Attainment of
21 products remains open.

## Joint preparation and operation price

Consider the explicit weighted level and a single output row saving
$e$ products. The model charges one binary join for each new
integer-linear word, allows unrestricted reuse, and counts the
materialized pivots and two signed extraction shifts separately.
The group graph can use the completed pivots and the level. Its
other sources are the six independent digits and the parity bit.
Require correctness of the level and taps modulo $R=2M$ on the
entire digit and parity box. Charge any other preparation inputs.
The proof uses a separate bridge, explicit pivots, and integer-linear
joins outside those designated extraction and pivot operations.

Cut the graph at the $r\ge1$ completed pivots read by this row.
Prune to the level and its $6-e$ actual taps. For $g$ remaining
binary joins, the number of outgoing uses above one per source
and gate is $g+(7-e)-(7+r)=g-r-e$. Count outputs as uses. Every
digit reaches the low level since its multiplier is nonzero modulo
$R$. We need at least four distinct first forks of the five tail
digits, and five if $r=1$.

To see this, write $\ell\equiv\lambda\cdot v+M\beta$ modulo $R$
with centered level $\ell$. Relative to pivot $h$, every completed
pivot satisfies $L_z=L_h+2(t_z-t_h)\ell$. After this substitution,
the raw digit coefficients of any tap differ from its short target
coefficients by a multiple of $\lambda$ modulo $R$. This also
follows from equality as functions on the box. A zero discrepancy
$cL_h+d\beta+w\cdot v$ has $w=0$ modulo $R$. Indeed, for small
positive and small negative digit sums, toggling parity changes
$L_h$ by $-q_h$ and $+q_h$ respectively. Hence $2cq_h=0$ modulo
$R$ and $M$ divides $c$. Since $L_h\equiv\beta$ modulo two,
varying unit digits with zero parity gives the claim.

If tail digits $i,j$ merge before either forks, their low-level
and tap coefficient columns factor through one common linear
combination. Consequently $\lambda_i a_j-\lambda_j a_i=0$
modulo $R$ for every tap with short coefficients $a$. The multiple
of $\lambda$ cancels. The integer cross difference has magnitude
at most $3\cdot2615<R$ and vanishes exactly. The same conclusion
holds if both digits lack a path to the taps after cutting the
pivots. Weighting the taps in the destination field would force
$(t_i-t_h)/(t_i-P)=(t_j-t_h)/(t_j-P)$, impossible for distinct
offsets and $t_h\ne P$. Thus at most one tail can lack such a
path and the others have distinct first forks. With only one
completed pivot read, even one missing path is impossible. Its
coefficient in each tap is then an even multiple of the digit
scale from the pivot conversion. On head taps this forces the
allowed coefficient $0,\pm1$ to be zero. On pure tails the
pivot coefficient is zero modulo $M$ by the discrepancy argument,
so these coefficients are zero as well. That would omit a nonzero
field weight.

This proves $g\ge6+e$ in both cases. For total savings $E$,
the new narrow count $N$ therefore satisfies
$N\ge6+\lceil E/5\rceil+1+2$. Count all five fields when
applying the pigeonhole bound. Under the
[earlier tariff](gfn_family_four_sign_pell24_output_global.md#operation-ceiling),
the ceiling is $112+15(7+E)-7.5(N-9)$ out of 2,475.990955.

| E | Minimum N | Ceiling | Percent | Max N to reach elapsed | Max N to reach CPU |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 10 | 284.5 | 11.4903 | 6 | 8 |
| 6 | 11 | 292 | 11.7933 | 8 | 10 |
| 7 | 11 | 307 | 12.3991 | 10 | 12 |
| 8 | 11 | 322 | 13.0049 | 12 | 14 |
| 9 | 11 | 337 | 13.6107 | 14 | 16 |
| 10 | 11 | 352 | 14.2165 | 16 | 18 |

Even seven cuts with freely reusable groups fall below the **12.414%**
elapsed diagnostic at fixed transform costs. The gap is only 0.015
percentage points, so this is a model decision. The **11.952%** CPU
diagnostic remains open at seven cuts. Prices can change with
different fusion, extraction costs, implicit levels, non-linear
operations, or device timings. In particular no timing conclusion
about other GPU implementations follows from the arithmetic ceiling.

## Reproduction and implications

Run from the research directory with assertions, C++17 and
Python 3.12. Here the shell variable names the output study stem.
Use a fresh temporary directory for the executables and the tuple
streams. The generator and the verifier also retain their earlier
command-line modes.

~~~sh
stem=gfn_family_four_sign_pell24_output
work=$(mktemp -d)
for part in three global join shared
do
  nice -n 19 clang++ -std=c++17 -Wall -Wextra -O3 "${stem}_$part.cpp" -o "$work/$part"
done
nice -n 19 python3 -B "${stem}_bridge_bound.py"
nice -n 19 python3 -B "${stem}_spaces.py"
nice -n 19 python3 -B "${stem}_spaces.py" --table > "$work/planes"
nice -n 19 "$work/three" --seeds > "$work/seeds"
nice -n 19 "$work/join" --tuples < "$work/seeds" > "$work/joins"
nice -n 19 "$work/join" --control "$work/planes" < "$work/seeds" > "$work/control"
cmp "$work/joins" "$work/control"
nice -n 19 "$work/shared" --joined < "$work/joins" > "$work/fast"
nice -n 19 "$work/shared" --joined-direct < "$work/joins" > "$work/direct"
cmp "$work/fast" "$work/direct"
cat "$work/fast"
nice -n 19 "$work/global" --pairs > "$work/components"
nice -n 19 "$work/join" --pairs < "$work/components" > "$work/third"
nice -n 19 "$work/shared" --pairs < "$work/third"
~~~

The combined check including builds, both join methods, both
remaining-row tests, the second panel, the bridge test and old
tuple regressions took 55.49 CPU seconds, 56.34 elapsed and
158,859,264 bytes peak RSS on one low-priority M4 thread. The
table export matched the Python function output byte for byte.
The extended price calculation and table export were rerun separately.
Exploratory runs consumed additional CPU. No GPU, Colab or prime
labels were used.

Retire attempts to reach 22 with a three-product destination
or two disjoint four-product destinations under this model. Next
classify the mandatory overlapping four-product spaces by the number
of required prepared inputs. Allow shared words and shifted heads,
and test the cases $N\le12,14,16$ at eight, nine and ten cuts
before broadening the multiplier search. A different hardware
price or arithmetic representation needs its own comparison.

Credit 0% additional discovery savings, 1×. Retain the
conditional estimate (local notes in `gfn_family_four_classmean24.md`)
of 91,887.629500 nominal T4-years at .5000893166957486 modeled
delivery or 92,799.768669 at .99 yield and .5000892344554952.
These include generation, screening, incidents, retries, proof and
independent replay. Supply, dependence, field GRH and sustained
device rates are assumptions. The [December 24 EFF review](https://www.eff.org/awards/coop/rules)
applies.
