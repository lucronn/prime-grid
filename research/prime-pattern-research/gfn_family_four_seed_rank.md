# How many independent powers does a surviving grid need?

## Protocol · December 23, 2026

The [grouped screen](gfn_family_four_prune_group.md) issues
96 starts on either grid. Test unrestricted formal monomials,
allowing arbitrary shared rational products, inverses and
a common change of scale. Retain the [inventory floor](gfn_family_four_prune.md)
of 3,640,000 distinct products from the original 4,093,353
or from the selected 3,672,287. A subset can take individual
products, change their grid assignments and use all aliases.
The leverage pilot put the affine dimension at least in the
low seventies on the full grid. The first 300 surviving right
partners of the trimmed left key 805000 gave a full integer
lattice. Repeat that check and verify the products directly.

* Certify a lower bound for every subset by weighting the rows
  of prime exponents. Check inverse errors and trace inequalities
  with integer arithmetic. Try to exclude two 32-lane batches.
* To improve the bound, view the accepted products as edges of
  the original bipartite grid. A linear constraint on all kept
  products forces a common label over each connected component.
  Bound the vertex weight outside the largest component using
  expansion or edge capacities. Test whether its weighted row
  leverage excludes eight lost dimensions. Compare to the known
  [seven-prime deletion](gfn_family_four_seed_floor.md) and a
  full-rank trimmed grid. Check small cases by exhaustive
  enumeration.
* Charge no speedup for a count of independent powers. Use the
  released 40-bit inventory on one low-priority host thread.
  Keep the terminal model and campaign costs fixed.

## Result

Among all selections meeting the floor, the minimum is
**75 independent monomial powers** from the full grid and
**82** from the trimmed grid. Both require at
least three 32-lane batches if each independent power uses
one lane. Even with free recovery the 96 starts can fall by
at most 21.875% or 14.584%, respectively, in this model.

The [two-curve pilot](gfn_family_four_dual_norm.md) compared
a separate power per coordinate with a grouped calculation.
The [fourth-power screen](gfn_family_four_prune_group.md)
already reuses 82 forward powers plus 14 inverse starts
across 4,896 trimmed keys. Its existing timed comparison
against 159 starts is the appropriate control for that change.
The [89-start bound](gfn_family_four_seed_floor.md) uses
additional restrictions on the sizes of inverse groups.

### What a power means here

For $P_z=(4z^4)^N+1$, $N=2^{21}$, write $v(z)$ for the 82
prime valuations of z. Count arbitrary shared powered monomials
from which all selected $2^{2N}z^{4N}$ can be recovered
by products and inverses up to one common scale. Ratios to
any reference product remove the common scale and give
exponent vectors $4N(v(z)-v(z_0))$. Their dimension over
the rationals equals the affine rank of the retained rows.
Each independent starting monomial supplies at most one
dimension. This argument allows any new pairing or assignment
of the original products.

The bound concerns formal identities with unrestricted
multiplicative recovery. It leaves open modulus-specific
shortcuts, additive circuits and other representations.
It gives no bound on elapsed GPU time or the long power
chains for the full primality tests.

### Every admissible selection has a large component

Let the two original axes of the grid under study have n
vertices each. Each distinct live product carries 2,520
weight units, split equally among all its addresses. The
largest observed multiplicity is at most nine. Give every
vertex its weighted degree $d_i$. For a retained subset,
keep **all** edges representing a retained product. Even
if a procedure uses just one address, all addresses have
the same valuation sum.

Write M for the total edge weight and B for the maximum
deleted weight $M-2520\cdot3640000$. A union of components
of the retained graph cuts weight at most B. For any such
union of $k\le n$ vertices, the two following numbers
lower-bound its cut. Let $D_k$ sum the k smallest degrees
and $f_k=\lfloor k^2/4\rfloor$.

$$
D_k-2\cdot2520 f_k,\qquad
M-2520(n^2-nk+2f_k).
$$

The first subtracts twice the internal edge capacity from
the incident weight. The second subtracts the maximum
capacity inside both sides of the cut. Let K be the largest
k passing both bounds. In each grid $2K\le n$. If every
component had size at most K, combining components until
the first size above K would contradict these bounds.
Consequently one component contains all but at most K
vertices, by applying the same test to its complement.

### Loss of dimension

Let U have rows $u_i=(1,0,v(x))$ for left keys and
$(0,1,v(y))$ for right keys. Each relation
$c+\beta\cdot v(z)=0$ on retained products makes
$-\beta\cdot v(x)$ and $c+\beta\cdot v(y)$ equal on each
retained edge. Their common value t on the largest
component is linear in the relation. Therefore
$(t,c-t,\beta)$ belongs to the nullspace of U restricted
to this component. The map is injective, so the number
of independent relations is at most that nullity.

For positive integer weights $w_i$ use
$G=U^\top\operatorname{diag}(w)U$. The weighted rows
$\sqrt{w_i}u_i G^{-1/2}$ have outer products summing to
the identity. Project onto the orthogonal complement of
the span of the largest component in these coordinates.
Only the outside rows contribute. Taking traces bounds the
nullity by the sum outside of

$$
h_i=w_i u_i G^{-1}u_i^\top .
$$

The [replay](gfn_family_four_seed_rank.py) starts at
$w_i=2^{24}$ and repeats
$w_i\gets\lceil84 d_i/((\sum_j d_j)u_i G^{-1}u_i^\top)\rceil$
ten times on the full grid and three on the trim. This
targets leverage proportional to degree. Any positive
weights certify a bound. Each exact inverse numerator times
G equals the denominator times the identity. The unrounded
scores sum to the number of columns.

Round each $S h_i$ up to $s_i$ for $S=2\,520\,000\,000$.
For a outside left keys and b outside right keys with
$a+b\le K$ the sum of outside degrees is at most
$T=B+5040ab$. Reject a split if even the cheapest degrees
exceed T. For each integer price p from 0 through 40, add
$pT$ to the sums of the a largest left and b largest right
values of $s_i-pd_i$. Each price bounds the outside score
from above. Minimize over prices, then maximize over splits.

| Grid | K | Possible splits | Worst split | Integer bound | Bound divided by S | Minimum rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 448 | 85,822 | 132 + 174 | 20,073,402,779 | 7.965637 or less | 75 |
| Trim | 23 | 300 | 0 + 20 | 1,964,925,744 | .779733 or less | 82 |

Thus at most seven independent affine relations can hold
in the full case and zero in the trimmed case.

### Sharpness and checks

Omitting multiples of 379, 397, 401, 409, 419, 421 and 431
leaves 3,685,369 distinct live products with at most 75
prime coordinates. Direct division of every 4,096th
original product gave 899 retained examples of affine
rank 75. The trimmed upper bound follows from its 82
prime coordinates. In either case start with $2^{2N}$
and $p^{4N}$ for each other prime. Squaring the first
also gives $2^{4N}$, so the claimed counts suffice with
free multiplicative recovery.

The trimmed key 805000 has 1,693 surviving right partners.
For the first 300 the rows $(1,v(y))$ have integer Hermite
form with an identity of order 83 and zeros below it.
Translation by $v(805000)$ preserves that span. On a
four-by-four example with one duplicate, exhaustive testing
of all 1,941 subsets of at least eleven products attained
the predicted minimum affine rank four.

An independent address check sorted the full rectangles,
used binary searches for all spans and enumerated all splits
up to the half-size bound with Python integers. Using the
same leverage routine gave both integer bounds above in
7.97 CPU / 7.99 wall seconds.

## Reproduction

Use the [40-bit inventory](gfn_family_four_even_census.md#replay)
with the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_seed_rank.py live.bin
~~~

The complete replay used 6.73 CPU / 6.76 wall seconds on
one low-priority M4 thread, peak RSS 391,610,368 bytes.
Pilot and independent runs are additional. No GPU or cloud
time. The prior campaign estimate remains 93,490.705158
conditional T4-years at .500089126765061 modeled delivery.
