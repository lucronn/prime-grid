# Can different prime tests share the work of squaring eight coefficients?

The [13-member family](gfn_family_power.md) permits shared
instructions on different inputs. Test the arithmetic of those
inputs over each small field in the [parity grid](gfn_discovery_parity_grid.md).
The [ordinary terminal](gfn_skip_middle_cut.md) uses 36 input
products and four fixed wrap weights per eight coefficients.
The existing [cost comparison](gfn_discovery_terminal_pairs.md)
also charges reductions, shift work and the sibling join.

## Study design · December 23, 2026

The [independent scalar check](gfn_family_octet_check.py) already
passed with 2,540 products across 256 representative cases. It
used ordinary interpolation at separate points. The following
test uses a different, factored interpolation with a short
transform and a high coefficient. It is an arithmetic test on
known fields, without new prime outcomes.

* For every small field and primitive root class, test the exact
  minimum product count by a matching construction and lower
  bound. Check whether allowing distinct inputs from any number
  of jobs in one linear combination can improve the bound.
* Use the 2k roots of one value v in each nonscalar factor, pairs
  of extra nodes as needed, and the leading coefficient when
  k is even. Compare every quadratic coefficient with direct
  squaring and exercise two independent jobs, root changes,
  Montgomery scaling, and odd outputs divided by two. Require
  changed inputs to the interpolation to be detected.
* Price the linear stages as well as mixed products. Give the
  short transform free root tables and free data movement in
  a favorable test. Check the largest possible savings from
  omitting some of the linear work. Compare with the two
  existing local controls using wide weights 1 and 2. Advance
  a schedule to native testing only if the local cost is
  competitive. Report the product inventory of the shared
  13-member fixture and both public job lists.
* Use one low-priority M4 thread. Keep the conditional cost at
  93,490.705158 T4-years until an integrated comparison including
  range, recovery, and independent checks supports a change.

## Mixed products

At fixed odd prime q write ν for the exponent of 2 in q−1.
After 18 splits of the polynomial modulo X^(2²¹)+1 there are
2¹⁸ octets modulo X⁸−w. Each w has order 2¹⁹. The eight roots
of X⁸−w all have order 2²². Frobenius has orbit length
d = 2^max(0,22−ν) on them, since each squaring of q doubles
the power of two dividing q−1. Equivalently, split at each
available square root of w and repeat. The 8/d irreducible
leaves have the form Xᵈ−c. For d = 1 just square the coordinate.

For d = 2k write the reduced input as A + XᵏB with both parts
of degree below k. Its square has a representative of degree
at most 3k−2,

\[
H=A^2+2X^kAB+cB^2.
\]

For any t with \(s^2=t^{2k}-c\), one product suffices for

\[
H(t)=[A(t)+(t^k+s)B(t)] [A(t)+(t^k-s)B(t)].
\]

With 3k−1 such distinct points, interpolate and reduce modulo
X²ᵏ−c. One point can be infinity for k ≥ 1, since the highest
coefficient is \(2A_{k-1}B_{k-1}\). Below, explicit finite
witnesses address the availability of the points.

| Degree d | Leaves per octet | Products per leaf | Products per octet |
| ---: | ---: | ---: | ---: |
| 8 | 1 | 11 | 11 |
| 4 | 2 | 5 | 10 |
| 2 | 4 | 2 | 8 |
| 1 | 8 | 1 | 8 |

## Why batching cannot beat these counts

Allow arbitrary linear maps on the input, products of pairs
of linear forms, then arbitrary linear maps on those products.
All scalings by constants are free in this part of the argument.
Let the algebra be a product of m even-degree fields and s scalar
slots over the same base field. Let E be the total dimension of
the even-degree factors and n = E+s. The dimension bound alone
gives n products since polarization against 1 spans every output.

Choose n independent output columns of a proposed circuit.
Select at most m of their dual rows whose restrictions together
meet every even-degree field. A generic linear combination λ
of these rows is nonzero on each such field. One may take
indeterminate coefficients over the base field. This kills at
least n−m of the product columns. The bilinear form λ(xy)
has rank at least E, since for nonzero x on a field, multiplication
by that component of x is invertible. The determinant of each
such block is a nonzero polynomial, as seen by specializing to
one row meeting the field. Each surviving product contributes
rank at most two by polarization. Thus the total number is at
least \(n-m+E/2\). The table achieves this even when we include
all the octets of several unrelated jobs.

At equality any dual row meeting an even field meets just that
field. A row meeting two would shorten the cover by at least
one, and including a scalar would raise the required rank to
at least E+1. Apply the argument to every possible output basis.
The primal bases split the same way, so each nonzero output
column belongs to one even field or to the scalar sector.
Every such sector must attain its own minimum by restriction.
In a degree d even field, put any one column in a local output
basis and take its dual row. At most d/2 products survive. The
rank-d polar form forces their d input forms to span precisely
the dual of this field, with no dependence on the other inputs.
Individual scalar slots can still mix, for example via x² and
(x−y)(x+y). This proves a limit for the given arithmetic model.
Shared constants, SIMD, fused operations and a different
representation have their own costs.

## Short interpolation and coverage

Choose g of order 2¹⁹ in the base field. Every terminal has
w = g^(r+8j) with r in {1,3,5,7} and 0 ≤ j < 65,536. Set
U = β gʲ. Replace the input f by f(UX) and the modulus by
X⁸−gʳ/β⁸, then undo the eight output powers of U. The entire
calculation only needs one representative for each (q,r).
The [short transform](gfn_family_octet.py) and the
[independent checker](gfn_family_octet_check.py) use different
representatives, nodes, splitting and reconstruction.

For d ≥ 4 choose β so 1−c is a square for every leaf of that
representative. This worked with β ≤ 256 in all cases. For
d = 1 or 2 use β = 1. At each split X²ʰ−b² evaluate the two
halves as A±bB. Recombine child results P and Q as P+Q and
(P−Q)/b. This doubles the scale at each join.

* For d = 2 form AB and (A+B)(A+cB). Subtract (1+c)AB from
  the latter to get the constant. The linear term is 2AB.
* For d = 4 or 8 evaluate at all dth roots of unity with
  an unnormalized inverse. The first d products give
  L = dH mod (Xᵈ−1). Write dH = L + (Xᵈ−1)T. The desired
  scaled leaf is L+(c−1)T. For d = 4, T is the single high
  coefficient \(2d A_1 B_1\).
* For d = 8 the quadratic coefficient of T is \(2d A_3 B_3\).
  Pick u with u⁸ ≠ 1 and u⁸−c a square. The search through
  256 succeeded in each case. Two further products at ±u
  give \(T(\pm u)=(dH(\pm u)-L(\pm u))/(u^8-1)\).
  The sum gives the constant after removing the quadratic
  term, and the difference gives the linear coefficient.
  Thus the 11 products use one length-eight interpolation,
  a pair of evaluations and the high coefficient.

Each mixed product includes the signed division by R = 2³²
in the field. The output correction divides by the accumulated
scale, Uⁱ and a further two on odd coefficients. The scale
before this correction is (8/d) times d for d ≥ 4, or 8/d
for d ≤ 2. The direct check uses every ordered pair of terms.

| Check | Short transform | Generic interpolation |
| --- | ---: | ---: |
| Representative octets | 256 | 256 |
| Unit and pair-sum probes | 9,216 | 9,216 |
| Dense squares in independent pairs | 1,536 | 2,048 |
| Single altered products detected | 7,620 | 10,160 |
| Wrong-root comparisons differing | 768 | — |
| Cross-job substitutions detected | — | 1,024 |

The eight units and 28 two-unit sums determine every quadratic
coefficient. The independent program uses its own prime list,
square roots, CRT projectors and polar matrix elimination. Each
representative reached rank eight in the contraction. Both
checks give 2,540 products on the representative set and by
scaling 166,461,440 products over all 16,777,216 terminals in
the 64-field inventory. An actual job uses eleven fields.

## Arithmetic price

The optimized calculation normalizes the orbit, delays common
scales to the output and uses only one finite point in quadratic
leaves. The following counts apply per eight coefficients inside
the resulting representative. Signs, moves, constant preparation,
loads and range repairs within the linear maps are free. Give the
conversion to and from the representative free as well, including
the odd row scale. Implementing the two outer diagonal maps
separately would take up to seven input and eight output constant
products per octet. Even after giving away both maps, this
implementation loses on every degree at both ordinary prices.

| d | Fields | Adds A | Constant products F | Mixed products M |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 7 | 48 | 24 | 8 |
| 2 | 9 | 48 | 24 | 8 |
| 4 | 21 | 66 | 32 | 10 |
| 8 | 27 | 100 | 54 | 11 |

At wide price w the [sibling control](gfn_discovery_terminal_pairs.md#masks-and-prices)
costs 256+83w per 16 words. Its alternative direct-16 costs
126+161w. For the new core count the last split and first join
at 120, outer folds at 60 and three root decodes at 3w. Each
constant product costs 2+w and each mixed product 3+w including
its signed finish. The price is

\[
180+3w+2[A+(2+w)F+(3+w)M].
\]

Even waiving the 60 and 3w charges, the cheapest degree costs
424 or 488, against **339 or 422** for ordinary sibling octets.
The floor here applies to this particular calculation and price.
It permits a different balance between wide and linear operations
in other circuits.

The [13-member fixture](gfn_family_power.py) uses **29,884,416**
mixed products per full terminal stage versus 103,809,024 with
triangular products. The two [public lists](gfn_family_repartition.md)
both range from 26,476,544 to 30,408,704. The mean on the
3,418,894-job prefix is 28,871,954.12, down 72.19%. Over
3,603,715 jobs the mean is 28,879,587.10. These counts apply
only to the pointwise stage. The earlier transforms, inverse
work and carry still have to run.

| Per 16 words | w = 1 | w = 2 |
| --- | ---: | ---: |
| Best existing control | 287 | 422 |
| Prefix mean, core | 657.41 | 760.44 |
| Lowest job average, core | 589.18 | 677.82 |
| Full-list mean, core | 657.63 | 760.71 |
| Prefix mean, extreme discount | 374.34 | 394.36 |
| Full-list mean, extreme discount | 374.46 | 394.49 |

The extreme discount charges just \(120+2(A+F+wM)\). Each
fixed product is one narrow operation and all mixed finishes,
folds and decodes are free. At w = 2 it gives an apparent
27.64 units of headroom on the prefix. Restoring just the three
ordinary finish operations per mixed product costs at least
48 units per 16 words, consuming that margin. An alternative
circuit would need to avoid a substantial part of the linear
work or combine it with existing transformations. Retire this
implementation before device testing. The product bound alone
provides zero measured reduction in the [conditional campaign
estimate](gfn_family_intervals.md#recount-of-the-existing-schedule).

## Reproduction

Use the [pinned run13 command](prime_thirteen_survival.md#reproduction).
The arithmetic tests run without a record file by omitting the
rows argument. For both job lists, supply the
[public export](gfn_family_repartition.md#reproduction) as follows.

~~~sh
run13 gfn_family_octet.py --rows "$my_tmp/rows.bin"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_octet_check.py
~~~

The two final checks used 2.37 and 0.39 CPU seconds on one
low-priority M4 thread. Peak resident sizes were 140,132,352
and 18,628,608 bytes, respectively. The first reused the public
record export with a digest check. Earlier development runs
included a less efficient version with separate scale corrections.
All prices are scalar arithmetic counts. Device timing, signed
range certification of a fused implementation, and proof of any
prize-sized candidate remain open.
