# Can overlapping output words improve on 23 products?

## Protocol · December 24, 2026

Start with the [complete disjoint seven-cut panel](gfn_family_four_sign_pell24_output_global.md).
Freeze all 151 primitive assignments and include every positive
multiple under the uniform level guard, giving 193 assignments.
Use all six possible pivots per row, the original signed box, and
arbitrary field weights. Allow a coordinate to occur in more than
one prepared input. Find the exact minimum number of products
per row for these assignments. Require a concrete modular witness
for every new optimum and test any improvement independently by
substitution into the original cofactors. Compare primitive and
nonprimitive cases because the leading coordinate has fixed weight.
Test the previous minima and perturb coefficients as controls.

The full box outside this panel admits two routes to eight cuts.
One row can use three products, or at least three rows must use
four products. Classify the ways to achieve the former, including
a leading level word containing one signed tail. Investigate the
latter by the sets of coordinates in short words. Require a rigorous
cost assessment with explicit level recovery, preparation reuse,
different pivots, and range checks before further scaling. The
earlier thresholds are 11.952% CPU and 12.414% elapsed carry
reduction at fixed transforms. Keep these separate from discovery
forecasting. One low-priority thread, no GPU or cloud search.

## Two exact panels

Allow repeated use of a digit within any row. **23 products**
remains optimal on the 193 settings with seven disjoint savings.
A second panel of 2,887 settings starts with six savings when
only three-product rows may use overlaps. With overlaps everywhere,
**28** of those settings reach 23 products. The smallest of those
28 sums to **378**, below 472 for the smallest disjoint example.
The search for 22 in the rest of the box is open.

| Panel | Fixed field and pivot cases | Six products | Five | Four | Three | Improved at fixed pivot |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 193 disjoint optima | 5,790 | 4,081 | 1,321 | 385 | 3 | 749 |
| 2,887 selected by three-product improvements | 86,610 | 60,463 | 23,042 | 217 | 2,888 | 16,504 |

The [rank search](gfn_family_four_sign_pell24_output_shared.cpp)
replays a minimum-length witness for each of the 92,400 cases
using original cofactors. Two of the selected leading words on the
first panel and 40 on the second contain a signed unit tail. These
counts depend on tie breaking. The first panel retains seven savings
everywhere after optimizing pivots. The second has 2,859 settings
saving six and 28 saving seven. All quantities refer to the five
output rows.

## Exact short-word test

Use the [same notation and signed box](gfn_family_four_sign_pell24_output_global.md#full-envelope).
Scale the head coefficient to one, leaving the five nonpivot entries

$$
z_i=\lambda_i(t_i-t_h)/[M(t_i-P)]\pmod {1+2MP}.
$$

One word bearing the head is mandatory and its remaining part $s$
is zero or a signed unit. Negate other head words if necessary and
subtract the selected one from them. Each difference is a legal tail
word. After absorbing signs and common factors into weights there are
105 nonzero tail words of absolute sum at most three. The residual
$z-s$ has no zero coordinates. At least two tails are necessary.

Every rank-four space spanned by short words has a primitive normal
of Euclidean length at most $(\sqrt5)^4=25$ by the Gram determinant
bound. The same bound ensures the small minors preserve rank in every
field. Enumerate absolute sorted coordinates, keep normals whose
kernel contains four independent words, then restore permutations
and signs modulo global sign. Ignore coordinate normals since the
residual has no zero. Support sizes 2, 3, 4, 5 give respectively
60, 760, 10,200 and 103,216 normals. A match tests $n\cdot z=n\cdot s$.
Every match yields a representation with at most four tails.

For a space spanned by three independent words, pick three independent
columns of their three-by-five matrix. Adjoin a coordinate unit on
either one of the other two columns. This gives two distinct rank-four
extensions with normals each supported on at most four coordinates.
Thus a rank-three representation is detected by two independent
matching normals for the same lead, with three independent short words
in their common kernel. Independence of normals lifts since the
two-by-two minors have absolute value at most 625. Any lower rank can
be extended by units. Finally test every compatible lead for an exact
two-word span by solving a nonsingular two-by-two minor and checking
the five entries. Unit words give the fallback for full rank.
The verifier reconstructs all six coordinates by field elimination
on the actual head and tails, including the signed shift.

## All three-product rows under the guard

Two words covering five nonzero slots have disjoint supports of
sizes three and two, or two triples meeting in a single slot. The
first shape needs a unit triple and a pair of equal or double
magnitudes. The second needs two exclusive equal-magnitude pairs
and a shared coefficient equal to a signed sum of their weights.

A shifted position cannot participate in any such pair. The
[small-coefficient test](gfn_family_four_sign_pell24_output_shared_types.py)
clears denominators for all 1,800 ordered cases. The only case passing
the size and gcd tests would require
$|1472x\pm3654y|=9437186$ with $x+y\le2611$. The smallest sum is
3,322 at $(527,2795)$. A separate enumeration checks every allowed
shifted multiplier by direct field division. Consequently only the
intersection of the two triples could receive the shift. Include all
three choices there.

The [three-product census](gfn_family_four_sign_pell24_output_three.cpp)
enumerates primitive pair ratios and the positive scales of both
pairs under the sum bound. With the two scales fixed, solve the
shared position directly modulo the destination field for each
choice of signs and shift. The 369,231 scale combinations give
63,885 overlapping patterns and zero with a shift. The disjoint
case supplies 112,245 patterns. These counts include multiplicity.
Deduplicate to 174,462 partial vectors with one free pivot coordinate.
Join different pivots on the other four fixed slots and keep one
owner per completion. Start with the disjoint score on the five
fixed entries. Only a new pair involving the free entry or a joined
three-product row can change it. This gives 5,190,702 explicit events
covering 141,267,700 distinct completed vectors including the
constant intervals.

Permit all three-product rows and require disjoint groups elsewhere.
Relative to a fully disjoint schedule, 89,652,231 settings tie,
51,615,468 gain one and exactly one gains two. The three seven-saving
settings already saved seven disjointly. Among strict improvements
the maximum is six, attained 2,887 times. These are the second
panel above. This selection is exploratory. It omits settings starting
below six, which could also benefit from newly permitted overlaps.

## A unique double crossing

Only $(836,816,324,230,51,44)$ admits two three-product rows.
At P = 2070 use pivot A, and at P = 2067 use B. Normalize by
the respective head weights in each field. Both rows use d twice.

$$
\begin{aligned}
D/C_A &= L_A + 316710(b+d+e) + 397440(c+d+f),\\
D/C_B &= L_B + 272844(-a+d+f) + 223236(c+d+e).
\end{aligned}
$$

The [direct quotient check](gfn_family_four_sign_pell24_output_cross.py)
enumerates every two-word span and all eleven leads without using
the support classification. At A = 835 the second crossing disappears.
At D = 229 both disappear. Under the restricted model with three-product
overlap only, the three totals are 24, 26 and 26. Under unrestricted
short words they are 24, 25 and 26. In particular the A = 835 control
has a four-product alternative on row 2067. The unique double crossing
cannot reach eight savings. Any such result must have one three-product
row and at least one four-product row, or at least three four-product
rows.

## Smaller coefficients and costs

The smallest newly found seven-saving example uses scales
$(95,176,81,10,5,11)$, with the following representative.

| P | Pivot | Grouped words, omitting singletons | Products |
| ---: | :---: | --- | ---: |
| 2070 | A | $b-d-e$, $b+c+f$ | 3 |
| 2067 | C | $2b-f$ | 5 |
| 2049 | A | $c-e$, $2c+f$ | 5 |
| 2015 | A | $d+2f$ | 5 |
| 2010 | B | $2a-d$ | 5 |

The [independent replay](gfn_family_four_sign_pell24_output_shared_replay.py)
uses Cramer's rule on the original integer cofactors for one supplied
schedule at each of the 28 settings. It verifies the remaining entries
and the signed word bounds, and tests the projection and accumulator
bounds on six geometries with both bit factors. Arbitrary kernel bases
gave zero strict passes in the initial exploratory run. Preferring units
and shorter words, then fewer group preparations at equal product count,
gives 28 projection passes and 15 full strict passes. The smallest example
passes with worst corrected bound $0.940792\,p\,2^{32}$ rounded up.
The largest across the selected schedules reaches $1.283257\,p\,2^{32}$.
Failing this sufficient condition leaves safety unsettled.

Apply the [explicit binary price](gfn_family_four_sign_pell24_output_global.md#operation-ceiling)
to the supplied schedules. Count distinct nonsingleton tails, terms
required for the level, distinct pivots and the two extraction shifts.
Grant the leading shifts for free. Compute the level minimum over
group and unit atoms with up to eight prepared groups, otherwise
grant two atoms since no one group spans six nonzero entries.
All 28 representatives cost at least 15 narrow instructions. The
smallest example costs at least 18. Thus these schedules save at most
$128+15(7+7)-7.5(15-9)=293$ out of 2,475.990955, or **11.834%**.
This falls below both diagnostics. Other bases and pivot ties
remain unpriced. No additional discovery credit.

## Four-product filter and next experiment

In the absence of an equal or doubled pair, every pair of columns
of a three-word solution is independent. The
[complementary-minor enumeration](gfn_family_four_sign_pell24_output_shared_types.py)
checks all 187,460 triples. It gives exactly 13,920 labeled spaces
in 15 signed permutation classes. Of these, 12,960 admit a normal
on three coordinates of absolute type 111, 112 or 122, and the
other 960 admit a four-unit normal. These give a first filter of
40 + 120 + 120 + 40 = 320 tests. Paired with a second normal
from the same space they use 880 different normals overall.

Next test three-product seeds with one fixed and one free
coefficient relation for a four-product row. Where the free pivot
coefficient is present, the first relation fixes at most one value
per lead. Test the second at that value with the same lead. Include
the separate case of a matching pair. Reject only by a necessary
condition. A 22-product schedule will also need cheap group and
level preparation to survive pricing.

## Reproduction

Use the 151 sorted or unsorted primitive tuples from the
[disjoint enumeration](gfn_family_four_sign_pell24_output_global.md#reproduction-and-next-test)
as /tmp/pell-components.txt. Run from the research directory.
The Python programs use the standard library and the earlier
output modules.

~~~sh
nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra gfn_family_four_sign_pell24_output_three.cpp -o /tmp/pell-three
nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra gfn_family_four_sign_pell24_output_shared.cpp -o /tmp/pell-shared
nice -n 19 /tmp/pell-three
nice -n 19 /tmp/pell-three --tuples > /tmp/pell-three-panel.txt
nice -n 19 /tmp/pell-shared < /tmp/pell-components.txt
nice -n 19 /tmp/pell-shared --three < /tmp/pell-three-panel.txt
nice -n 19 /tmp/pell-shared --witnesses < /tmp/pell-three-panel.txt | nice -n 19 python3 -B gfn_family_four_sign_pell24_output_shared_replay.py
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_shared_types.py
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_cross.py
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_neighbors.py < /tmp/pell-components.txt
~~~

The final check used clang++ at -O3 and again at -O2 with
-fsanitize=undefined -fno-sanitize-recover=all, plus Python 3.12.
Both builds matched on the census, all 2,887 tuples and the frozen
panel. The optimized expanded run supplied 28 schedules and the
sanitized expanded run reproduced the counts. Cost including builds
and four Python checks was 32.48 CPU seconds, 33.43 elapsed,
181,600,256 bytes peak RSS on a low-priority M4 thread. Exploration
and browser checks used additional local CPU. No GPU or Colab.

The [public map](https://lucronn.github.io/prime-grid/pell/#savings-23)
shows the 193 disjoint optima and their 2,316 one-step neighbors.
An [independent subset check](gfn_family_four_sign_pell24_output_neighbors.py)
matches every displayed cost. There are ten direction-dependent
costs in 1,158 paired comparisons. The first occurs at
[setting 39](https://lucronn.github.io/prime-grid/pell/#savings-23-39).
Changing F from 32 through 34 gives 27, 23 and 26 products.
The plus direction acquires $2e+f$ in row 2049.

Keep the conditional reference (local notes in `gfn_family_four_classmean24.md`)
of 91,887.629500 nominal T4-years at .5000893166957486 delivery
or 92,799.768669 at .99 yield and .5000892344554952. This includes
generation, screening, incidents, retries, proof and independent
replay. Supply, dependence, field GRH and device transfer remain
assumptions. The [December 24 EFF review](https://www.eff.org/awards/coop/rules)
applies. Measured campaign savings credited here are 0%, 1×.
