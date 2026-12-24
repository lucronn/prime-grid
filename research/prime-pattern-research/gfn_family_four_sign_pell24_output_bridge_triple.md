# Can the six Pell input rows cost 21 products?

## Decision recorded before the triple census · December 24, 2026

Use the previous 21-product floor for the input conversion,
the full signed input box, positive multipliers of sum at most 2,235,
and arbitrary weights, including overlapping preparations. A cheap
row costs at most three products. A total of 21 requires either a
two-product row plus one cheap row or three cheap rows. All remaining
rows must cost four. The first case is a separate two-plane search.
For the second, cover all triples by how many rows have a private prime
missing from its multiplier. Use the prior two-forced-row census,
project one forced axis for the single-forced case, and vary one
coordinate freely after the other four satisfy all three projected
tests in the unforced case. Restore all possible coordinates before
full membership tests. Reduce common scales by homogeneity.

Check any surviving directions against an independent implementation
using the actual destination fields. Charge the four-product cases
in the fields, since the three-product rational lift does not cover
four. Use the most optimistic surviving input cost with the output
preparation bound to compare to the fixed-transform CPU and elapsed
diagnostics. No search credit until actual discovery costs improve.
Keep the computation to short low-priority local CPU runs.

## The 5 to 8 pattern

[Try the 42 settings](https://lucronn.github.io/prime-grid/pell/#ratio).
Exactly 42 primitive settings make at least three rows cheap.
The same rows win every time. They are 2105, 2097 and 2081.
In row 2097 the weights on inputs b and c are $B/30$ and $C/48$.
All 42 have $8B=5C$, which makes these two weights equal.
There is always a third input that joins them.

| Group multiplied once in row 2097 | Settings |
| --- | ---: |
| $a+b+c$ | 38 |
| $b+c+e$ | 3 |
| $b+c+2e$ | [1](https://lucronn.github.io/prime-grid/pell/#ratio-28) |

For example, $63/27=70/30=112/48=7/3$. The first three terms
become $(7/3)(a+b+c)$. Two other products finish that row.
Four settings with $(A,B,C,D)=(63,70,112,90)$ also save one
product in row 2090. Their E values are 142, 213, 284 and 852.
The six row counts in the order used on the page are:

| Count | 2105 | 2102 | 2097 | 2090 | 2084 | 2081 | Total |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 38 | 3 | 5 | 3 | 5 | 5 | 3 | 24 |
| 4 | 3 | 5 | 3 | 4 | 5 | 3 | 23 |

Row 2090 has the exact relation
$3(63/20)+90/75=852/80$. For each E in that order use
$(s,u)=(2,0),(1,1),(1,0),(0,1)$, so $3s+u=852/E$.
Use b and c individually and form

$$
(63/20-sE/80)(a-3d)+(E/80)(sa+ud+e).
$$

The coefficients on a, d and e are exactly the required weights.
Even the word $a-3d$ fits since $2070+3(2015)=8115\le8191$.

### Change one input

[Change B by one](https://lucronn.github.io/prime-grid/pell/#ratio-5-b-plus)
or [change D by one](https://lucronn.github.io/prime-grid/pell/#ratio-5-d-plus).
The 420 one-step changes were chosen after seeing the ratio.
All 462 settings including the originals are distinct. Recompute
every minimum, allowing entirely new groupings after each change.
Changing B or C by either sign costs one extra product in row 2097
in all 168 cases. Changing D preserves its three products in all
84 cases. The latter follows directly from the displayed groups.
Changing A or E sometimes breaks the link to the third term even
when B and C still have ratio 5 to 8.

| Extra products across all six rows | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Changes | 4 | 39 | 183 | 191 | 3 |

The ties move a saving between rows. For example, in
[setting 27](https://lucronn.github.io/prime-grid/pell/#ratio-27-e-plus)
changing E from 406 to 407 costs one product in 2097 and saves one
in 2084. The total stays at 24.

## The input optimum is 22 or 23

Let $P=(2070,2067,2049,2015,2010)$ and let $t$ run through the six
column headings of the first cost table. Put $p_i=1+2^{19}P_i$,
$q=1+2^{19}t$, $U=\prod p_i$ and $d_i=t-P_i$. For positive
$\kappa=(A,B,C,D,E)$ of sum at most 2,235 the target at each
destination has entries $2\kappa_i U/p_i$ modulo q. Up to a
nonzero common scale these are $\kappa_i/d_i$ since
$p_i\equiv-2^{19}d_i\pmod q$. Divide all five scales by their
gcd without changing any row minimum.

Count one wide multiplication for each weighted word in each
destination. Permit arbitrary field weights, repeated use of the
same prepared words and every overlap. A word w is an integer
linear combination safe on the entire centered signed 32-bit box.
Its exact condition is $\sum |w_i|P_i\le8191$. Up to sign and common
scale this leaves 225 primitive words including the units. Their
squared lengths are at most ten. A single word cannot cover five
nonzero coordinates. Unit words always give an upper bound of five.

* The [pair search](gfn_family_four_sign_pell24_output_bridge_pair.cpp) finds exactly 106 primitive
  directions with a two-product row and another row costing at most
  three. Fourteen need 24 products and 92 need 25.
* The [triple search](gfn_family_four_sign_pell24_output_bridge_triple.cpp) gives the 42 directions
  above, all costing at least 23.
* Outside these two sets, one two-product row forces the other
  five to cost at least four, giving $2+5(4)=22$. Without a
  two-product row at most two rows cost three, giving
  $2(3)+4(4)=22$.

This proves the floor under the given model. A 22-product example
would have to have lengths $(2,4,4,4,4,4)$ or $(3,3,4,4,4,4)$
up to permutation. The four settings at 23 prove the upper bound.

### Exact coverage through three products

The [lift certificate](gfn_family_four_sign_pell24_overlap.cpp) checks every one of the
1,011,740 independent full-support triples W of admissible words.
For each destination it constructs two independent integer normals
to the rows of $W\operatorname{diag}(d_i)$, checking
$2235\max_i|n_i|<q$. Thus $n\cdot\kappa=0$ modulo q forces
integer zero. This proves rational membership. The converse follows
because a nonzero three-column minor of W has magnitude at most 30
and each gap is nonzero modulo q. A shorter representation can be
extended with independent units in multiple ways. Intersecting the
resulting three-spaces recovers the shorter rational space.

The [common geometry](gfn_family_four_sign_pell24_output_bridge_common.h) enumerates all 862 two-word
planes meeting the strictly positive orthant. Scale each coordinate
by its gap and take the primitive nonnegative boundary rays X,Y.
Let g be the gcd of their two-column minors. Every positive integer
point in the cone is $(xX+yY)/g$ with positive integer x,y by
Cramer's rule. Primitivity of Y and the vanishing minors modulo g
give $X=-cY\bmod g$ for some c. Hence $y=cx\bmod g$ is necessary
and sufficient for integrality. The pair search visits 1,058,794
points with multiplicity across the six fields, including 709,074
primitive occurrences, then tests each different destination.

For three products, dropping any coordinate leaves at least one
normal on the four retained coordinates. Generate all such normals
from three allowed words with that coordinate zero. Lower projected
rank extends by unit words. Clear the gaps' denominators and test
the dot product. As a filter, any part of a denominator coprime to
the other denominators must divide the product of the corresponding
normal entry and multiplier. For the exact test collect all normals
that work for each omitted coordinate. A true three-space supplies
at least two independent normals across these lists, since a common
direction vanishing at every slot would be zero. Require two such
normals whose simultaneous kernel contains three independent words.
These words certify the representation.

### How to cover all triples without six billion full tests

At a destination, a prime r dividing just one gap $d_i$ forces
either $r\mid\kappa_i$ or the three-space to contain axis i.
Indeed, if deleting i preserved rank three, solve for the three
weights on independent remaining columns. The certificate checks
that every nonzero three-column minor is coprime to every listed r.
The weights would therefore have denominators coprime to r, which
cannot produce $\kappa_i/d_i$ if $r\nmid\kappa_i$.
The marks used, with zero-based slots, are:

| t | (slot, r) |
| ---: | --- |
| 2105 | none |
| 2102 | (2,53), (3,29), (4,23) |
| 2097 | (3,41), (4,29) |
| 2090 | (1,23), (2,41) |
| 2084 | (1,17), (3,23), (4,37) |
| 2081 | (4,71) |

A forced row is missing a marked divisor. Cover all twenty triples
of destinations by three cases.

1. At least two forced rows. Delete one forced axis per row,
   enumerate its positive projected planes, and restore the axis.
   The [intersection checker](gfn_family_four_sign_pell24_overlap_verify.cpp) stacks
   the two equations from each row and uses complementary minors.
   It checks the rank-deficient cases separately by two free integer
   coordinates. The 14,597,929 plane pairs include 511 rank defects
   and yield 15,431 distinct primitive rays. Four pass three exact
   row tests.
2. One forced row. Delete one forced axis. Its remaining plane
   uses the same two-ray enumeration as the pair search. Enforce
   the other two rows' marks on the retained coordinates. For each
   projection satisfying both other rows' normal tests, restore
   every allowable positive multiple in the omitted coordinate,
   checking the missing divisor and the full ranks. This brings
   the distinct total to 42.
3. No forced rows. Enforce all marks and leave coordinate zero
   free. It has no marked divisors. Test every other four-tuple
   satisfying the sum bound and restore that coordinate only when
   all three projected tests pass. This adds zero new settings.

| Forced rows | Projected tuples | Completions before filtering | Passing projections | Primitive restores checked |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 987,507 | 19,112,567 | 1,653 | 124,391 |
| 0 | 14,602,802 | 6,317,541,488 | 653 | 322,470 |

The counts include multiplicities. For one forced row the raw
completion count precedes the missing-divisor check. All arithmetic
is integer. The filters preserve all solutions by the rank and
denominator arguments above.

### Four products in the actual fields

Four independent admissible words have a primitive integer normal
of squared norm at most $10^4$ by Hadamard. Their rank survives
in the field. The [catalog](gfn_family_four_sign_pell24_output_bridge_four.cpp) reflects coordinates
to make normals nonnegative. A zero position admits its unit word
and can be dropped before the other words are enumerated. This
leaves 141,112 absolute normals or 2,182,552 signed directions. Test
them on the original cofactors using an exact modular join of two
and three slots. If none matches, the field needs all five products.

An [independent Python check](gfn_family_four_sign_pell24_output_bridge_lattice.py) instead searches
the radius-100 ball in the lattice of normals to each individual
field target and tests the rank of orthogonal words directly.
The two implementations agree on all 888 decisions for the 148
primitive settings. A separate original-cofactor replay also
confirmed all 338 cheap rows by solving for their field weights
and substituting every coefficient.

### Cost implication

The count concerns a conversion within a test. In the existing
16-update operation model, if B is the input product count and
r,s are the two shortest lengths, the optimistic input credit is
$16(30-B)-8(10-r-s)$. This charges at least $10-r-s$ binary joins
on the input. Using $B\ge22$ lowers the ceiling from 112 to 96.
For E output cuts and N narrow output operations the corresponding
total ceiling is $96+15(7+E)-7.5(N-9)$ out of 2,475.990955 wide
equivalents. With an explicit level, materialized pivots, two
extraction shifts and $N\ge11$, the ceilings are:

| E | Wide equivalents | Maximum reduction | Max N for 12.414% elapsed | Max N for 11.952% CPU |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 291 | 11.752870% | 8 | 10 |
| 8 | 306 | 12.358688% | 10 | 12 |
| 9 | 321 | 12.964506% | 12 | 14 |
| 10 | 336 | 13.570324% | 14 | 16 |

These diagnostic comparisons hold transform costs fixed. Even
eight output cuts fall short of the elapsed threshold. The remaining
elapsed cases would need nine or ten cuts from overlapping groups
at the displayed narrow budgets. The measured campaign credit is
zero. The 5 to 8 ratio describes the arithmetic implementation.
Primality of a 100-million-digit number still requires its own proof.

## Reproduce

Use Python 3.12 or later and a C++17 compiler with 128-bit integers.
Run in this directory with assertions enabled. The map checker
compares all 462 sets of six row counts with the HTML.

~~~sh
c++ -O3 -std=c++17 gfn_family_four_sign_pell24_overlap.cpp -o lift
c++ -O3 -std=c++17 gfn_family_four_sign_pell24_overlap_verify.cpp -o axes
c++ -O3 -std=c++17 gfn_family_four_sign_pell24_output_bridge_pair.cpp -o pair
c++ -O3 -std=c++17 gfn_family_four_sign_pell24_output_bridge_triple.cpp -o triple
c++ -O3 -std=c++17 gfn_family_four_sign_pell24_output_bridge_four.cpp -o four
nice -n 19 ./lift
nice -n 19 ./axes --rays > rays.txt
nice -n 19 ./pair > pairs.txt
nice -n 19 ./triple < rays.txt > triples.txt
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_bridge_map.py ./four pairs.txt triples.txt
cat pairs.txt triples.txt | nice -n 19 ./four > catalog.txt
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_bridge_lattice.py pairs.txt triples.txt > replay.txt
cmp catalog.txt replay.txt
~~~

A combined local rerun including builds, both axis modes, the
additional cofactor replay and a second map check under the
undefined-behavior sanitizer used 26.69 CPU seconds, 28.36 seconds
elapsed and 206,045,184 bytes peak RSS on an M4 at low priority.
No GPU or cloud compute was used for the search.
