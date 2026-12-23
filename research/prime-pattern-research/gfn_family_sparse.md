# Squaring sixteen coefficients with a sparse input map

## Question and test plan · December 23, 2026

The [minimum-product interpolation](gfn_family_octet.md) lost
to the cost of the linear maps. Try the opposite constraint.
Each input to a variable product can use at most **two of the
sixteen words** at the last split. Allow any linear reconstruction,
including reuse of each product across several outputs.

The [current middle kernel](gfn_family_column_middle.md) uses
the [wrapping split and chained join](gfn_discovery_terminal_bridge.md).
Each of two child octets takes 36 variable products, giving 72 per
parent. Compare the new arithmetic directly with that schedule.
The older half-scaled octet count in the interpolation study
omitted changes in the deployed kernel.

* Prove a lower bound for any number of independent inputs and
  an explicit matching circuit. Verify the count with two different
  polynomial constructions. The first [coefficient verifier](gfn_family_sparse_check.py)
  already passed at 68 products using the parent basis. The new
  test works in both child bases and checks actual fixed-point
  encoding of the input forms, signed Montgomery products, both
  orientations and the combined inverse join.
* For each field and representative try the old square, one
  parameter with nonzero discriminant, and both zero-discriminant
  choices when available. Mix them independently across the four
  groups of four words. Require all 136 quadratic coefficients for
  the component circuits and a dense comparison for every mixed
  choice. Include a changed weight and coefficient as controls.
* Compute the exact price of forming the input directions using
  the existing wrapping encoder. Preserve the 48 products between
  groups. Credit any obsolete wrap and double. Try eliminating
  extra encodes by rescaling the four words together. Charge
  wide products at one and two. Compare first with the existing
  join and then allow arbitrary linear mixing, with an explicit
  bound on unfused additions. Scope any rejection to the operations
  actually charged. A lower variable-product count alone earns
  zero time credit.
* Count the effect of the different field types on the common
  13-member example and the public ranked list. Use one low-priority
  M4 thread, no device sessions or new candidate labels. Preserve
  the [conditional estimate](gfn_family_intervals.md#recount-of-the-existing-schedule)
  pending independent integrated timings.

### Follow-up before testing row-dependent scales

The 39,616-schedule pilot found a single possible strict gain
after granting changes of input scale and arbitrary linear
combination of the affected joins. It changes group 0 with
u² = ±w. The optimistic saving is at most three or two narrow
units per eligible terminal. Check whether an uncharged change
of scale actually permits the same cross products. If it requires
an eighth root of w, test the simpler control using that same
root to eliminate *all* eight wrap multiplications. Compare
charged inverse scaling and literal table payload with B. Check
every eligible field, the signed range, reversed orientations
and a direct polynomial oracle. Count eligible slots in the
public inventory and bound the opportunity on any filled list.
Preserve the same nominal full-test price.

### Follow-up before sharing the root table

A literal implementation of the untwisted control adds 28.5 MiB
per eligible field. Test a change of common input scale by t^s,
t⁸ = ±w. The forward encoding of h includes the nearest integer
to 2³²h/q. Reuse it for inverse multiplication by h by decoding
one rounded high product. Minimize the number of independently
stored two-word weights across both directions for each selector.
Check normal and reversed orientations separately and price the
additional decodes and any change in the number of unit outputs.
Compare with a table storing the full inverse products. Test
the actual signed words including all endpoint signs.

## Exact minimum with two coefficients per input

The minimum is **68** with arbitrary linear mixing, or **72**
if each product must go into just one of sixteen dots before
the final linear map. The 72-product implementation in B already
uses the unique minimizing output directions in this latter
model. The 68-product formula saves 5.56% of the input products
in this stage. Its extra work consumes the saving in the
implementation below.

Let \(A=\mathbb F_q[X]/(X^n-T)\), with n = 16, T = w² and w
of order 2¹⁹ in one of the 64 odd fields. The inputs are the
coefficients of f. Permit a product of two linear forms, each
using at most two coefficients, to contribute any fixed output
vector times its value. A square counts twice for input incidences.

At input \(X^i\) the derivative \(y\mapsto 2X^i y\) is invertible.
A product contributes rank at most one to this derivative since
its output vector is fixed. Thus at least n distinct products
touch coordinate i. At least one uses i on both sides to supply
its square. Counting the two sides separately gives at least
n+1 incidences at i, and each product has at most four. This
gives \(M\ge n(n+1)/4\). It adds across any number of independent
jobs over this field even with mixed inputs and shared outputs,
since each individual coordinate derivative still has rank n.

### Stability under partial replacement

Pair each i with its antipode j = i+n/2 modulo n. Call i exposed
when an input form combines i with a coordinate outside this pair.
Let \(r_i\) count touching products, \(d_i\) those using i twice
and \(h_i\) occurrences of singleton forms at i. Dropping zero
products gives

\[
 4M-n(n+1)=\sum_i(r_i-n+d_i-1+h_i).
\]

An unexposed i pays at least one from \(h_i\) if positive.
Otherwise every form containing i also contains j. The derivative
at i restricted to the two coordinates i and j has rank two.
Each contributing product must have j on both sides, since the
opposite side must contain either i or j. Charge one unit of
\(d_j-1\) to i. The antipode map is injective so these charges
are disjoint. If e coordinates are exposed, then

\[
 M\ge n(n+2)/4-e/4 .
\]

A saving of δ products over 72 needs at least 4δ exposed
coordinates and at least 2δ distinct cross-pair input directions.
With the ordinary split retained, just generating the new
directions takes at least 2δ binary linear operations, even with
free scalars. A replacement of the entire split needs its own
comparison.

### Sixteen independent dots

The outputs span A by polarization against 1. Thus if products
are partitioned among sixteen dots and the final map is linear,
that map is invertible. Each dot is a nonzero contraction λ
of the square. Its polar matrix has entries
\(2\lambda(X^{i+j})\). Every row has exactly as many nonzeros
as λ. Each input coordinate must occur somewhere in this dot,
so at least four products are necessary. Four use all sixteen
available positions just once, and cannot produce any diagonal.
Then λ vanishes on the eight even powers. At most eight
independent dots can do that. The cost is at least
\(8\cdot4+8\cdot5=72\).

At equality all dots use at most five products. At least one
coordinate occurs only once in each dot, so its polar row has
at most two nonzeros. A singleton λ would give rank sixteen,
exceeding ten. For two nonzeros separated by b, the polar
matrix up to invertible multiplication is a binomial in the
twisted shift X. Indeed use the nonsingular pairing that takes
the constant coefficient of a product. The nullity equals the
degree of the gcd of that binomial with \(X^{16}-T\). It is
at most \(\gcd(16,b)\), since ratios of common roots satisfy
both powers. Nullity at least six forces b = 8. The roots have
eighth powers ±w, so the two coefficients of the contraction
have ratio ±w in increasing degree order. These are exactly
the two standard child outputs at each of eight positions.
This also rules out an improvement from arbitrary mixing after
the same sixteen independent accumulations.

## Construction at 68 products

Write \(Y=X^4\) and \(f=\sum_{i=0}^3 X^i F_i(Y)\). Each pair
of different groups uses four ordinary products at each of
\(Y^2=\pm w\). This gives 48 products and all sixteen ordinary
split directions. Each group square will take five more products.

For \(F=a+bY+cY^2+dY^3\), pick nonzero u such that \(u^4-T\)
is square, allowing zero. Define

\[
 A=a,\quad B=ub,\quad C=wc,\quad D=uwd,\quad z=w/u^2 .
\]

The five products are

\[
\begin{aligned}
 G&=(A-zC)^2-(z^2-1)C^2,\\
 H&=(B-D/z)^2-(z^{-2}-1)D^2,\\
 L&=(A+C)(B+D),\\
 M&=(A+B)(C+D),\\
 N&=(A+D)(B+C).
\end{aligned}
\]

G and H each split into a **single** product of two linear
forms by differences of squares, since −1 is square and
\(z^2-1=(T-u^4)/u^4\). Their discriminants vanish together.
At \(Y^2=\sigma w\) the constant and linear coefficients are

\[
 G+\sigma z H+(z+\sigma)(M+N-L),\qquad
 \begin{cases}
 2L/u &\sigma=1,\\
 2(N-M)/u &\sigma=-1 .
 \end{cases}
\]

Indeed \(M+N-L=2(AC+BD)\) and \(N-M=(A-C)(B-D)\).
Multiply by \(X^{2i}\), wrap within each child and join.
This construction scales to n = 4m with \(Y=X^m\) under the
same field conditions, taking \(5m+8\binom m2=n(n+1)/4\).

## Checks at the physical sizes

Write \(w=g^{r+8j}\), g of order 2¹⁹, r in {1,3,5,7}.
The substitution \(f(X)\to f(g^j X)\) reduces T to \(g^{2r}\).
Undo the powers after the square. The parameters for arbitrary w
also follow by multiplying the representative u by \(g^{4j}\).
Thus the 256 representatives supply witnesses for all 16,777,216
w values and 8,388,608 distinct parent twists across the inventory.
Only the representative tests and sampled shifts were executed.
The diagonal substitution serves to prove coverage, with no
assumption that a physical kernel performs it for free.

The [independent check](gfn_family_sparse_check.py) interpolates
the four parent coefficients directly. Its smallest successful
nonzero-discriminant u was at most eight in each representative.
It checked 552 circuits, including 148 each with \(u^2=w\)
and \(u^2=-w\). All 75,072 quadratic coefficients and 8,832
full-rank polar projections agreed. Each coordinate touched
16 products in 17 incidences. It compared 1,656 dense squares
to ordered products, rejected every wrong twist and detected
37,536 separate single-product errors.

The [child-basis replay](gfn_family_sparse.py) uses descending
parameters, a two-limb wrapping encoder and signed Montgomery
products. The encoder gives a centered representative of any
two-term form by the [terminal error bound](gfn_discovery_terminal_bridge.md#exactness-on-the-last-split).
The combined output has gain 2/R for R = 2³². Swapping the
halves and using the reciprocal weight at the split gives a
further factor \(w^{-2}\). FLINT polynomial squares checked
109,888 unit and pair-sum probes including the ordinary control,
4,848 dense orientation checks and 39,616 dense comparisons
with independently selected modes in four groups. All 4,848
inverse-sign and 3,312 coefficient mutations differed. These
tests cover field identities. The alternative mixer uses
unbounded integers for the weighted linear combinations.

## Price of constructing the input words

Keep the [B cross terms](gfn_discovery_middle_reuse.py) including
their preweights and doublings. In each child every double of
indices 0 through 6 still occurs between groups. For i = 0 through
5 use the pair i,i+2, and for 6 use 6,7. Wrapped copies of 5,6,7
remain necessary in this layout. Only the copy at 4 is used
exclusively by its own diagonal. Credit **both** removals whenever
group 0 changes, even if a replacement still needs a weight.

Let p be the wide price. A stored pair of limbs encodes one
raw word by a rounded high and a low multiply-add, charged 1+p.
Each new direction formed from two such encodings costs 1+p
for a sum and a rounded decode. Count signs, constants, table
preparation and movement free. Grant arbitrary scalar coefficients
in the postmix for the addition bound below. Keep the sixteen
signed finishes and the same inverse normalization allowance.

* A zero-discriminant group reuses both diagonal directions
  and adds four cross directions. At the native input scales,
  the four new edges form a cycle. None is matched because
  \(u\ne\pm1\). At least two more encodings are needed.
* A nonzero-discriminant group adds eight directions. For each
  antipodal pair the original scale and the two new slopes are
  three different ratios up to sign. Indeed the two factors
  have nonzero sum and differ, and neither slope is ±1 in
  normalized coordinates. Obtaining three ratios takes at least
  four scalar encodings per pair, since three divided between
  two positions provide at most two ratios. Thus at least four
  extra encodings per group remain even with free input scales.

For m changed groups, b of them nonzero-discriminant, the
extra price at fixed scales before changing the join is at least

\[
 (6m+6b)(1+p)-mp-2(2+p)[0\text{ changed}].
\]

The favorable rescaling model replaces \(6m+6b\) with \(4m+8b\).
Only the two original wrapping encodes and a sum or difference
followed by a decode are allowed for each ordinary pair. This
limits the price claim to the specified arithmetic.

### Allowing arbitrary additions across the affected joins

For a linear map from r product values to n outputs, let D be
the number of distinct non-axis column directions and c the
number of components obtained by linking output coordinates
in each column support. A binary linear circuit needs at least
\(D+c-n\) additions beyond those that can fuse with producing
a product, even when each extra addition costs just one.

To see this, prune unused wires and consider z weak components
of the circuit. With A binary sums, transposition uses
\(A+n-r\) sums by counting outgoing edges minus one per
non-output node, with all copies and scalar weights free.
It must first generate D directions. At least c−z further
sums first connect separate groups of support components.
Their two inputs have disjoint nonzero supports at this first
connection and the result spans different components. No
required column has that support. At most r−z original sums
can fuse into product generation since each component needs
a first product. This gives the claimed bound.

Each changed group touches the joins at \(2i\bmod8\) and
\((2i+4)\bmod8\). Keep all untouched joins identical. The
ordinary chain computes the running total and then twice the
first subtotal minus that total. Charge four narrow operations
per join for the wide double and subtraction. The comparison
allows the alternative to replace this entire affected cost
by the lower bound on the corresponding submap. Normalize the
actual joined columns over each field and count their supports.
The table gives the smallest **extra** price among all choices
on fields admitting zero discriminants. A negative relaxation
identifies an open implementation question.

| Changed groups | Fixed scales, same joins, p=1 / 2 | Fixed scales, mix, p=1 / 2 | Free scales, same joins, p=1 / 2 | Free scales, mix, p=1 / 2 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 5 / 8 | 1 / 4 | 1 / 2 | −3 / −2 |
| 2 | 16 / 24 | 8 / 16 | 8 / 12 | 0 / 4 |
| 3 | 27 / 40 | 20 / 33 | 15 / 22 | 8 / 15 |
| 4 | 38 / 56 | 32 / 50 | 22 / 32 | 16 / 26 |

On the other 27 fields the fully relaxed minima with one
through four changes are 13, 32, 58, 84 at p = 1 and
22, 52, 89, 126 at p = 2. With four changes, allowing all
eight joins to change reduces the floor by twelve, since
each of the four untouched joins would then cost at least
one in the linear model against four in the chain. Even the
more favorable fields still cost at least **4 and 14** extra.

## Resolving the apparent gain at group 0

Exactly 296 choices at each price reach a negative relaxation.
All change group 0 alone and have \(u^2=\pm w\). Restoring
two additional encodes eliminates the apparent gain. To use
at most one, consider all six unordered pairs among a,b,c,d.
The required slopes up to sign are ratios of the four weights
\(1,u,w,uw\). The ordinary pair weights already match the
ratios inside (a,c) and (b,d). If the two common scales on
these pairs disagree after dividing by the required weights,
all four cross edges fail. One more encoding at a single
vertex cannot cover them. Thus the input scales on child
coefficients 4 and 0 have ratio ±u.

Keep the same unwrapped product placements and allow each
output row its own compensation. Up to sign the scale product
\(\lambda_i\lambda_j\) for every unchanged unwrapped term must
depend only on \(i+j\). This includes the cross terms involving
0 and 4. Normalize by \(\lambda_0\), write \(t=\lambda_1/\lambda_0\),
and compare 0+2 to 1+1, then 0+3 to 1+2. The scales at 2 and
3 become t² and t³. Comparing 1+4 to 2+3 gives t⁴ at index 4.
The sums 5,6,7 finish the progression. Hence \(t^8=\pm w\).
Charging neither arbitrary individual postweights nor the
cost of generating them would leave the −3 / −2 sensitivity
open. The argument here uses a single compensation per row
and the original unwrapped term scales up to sign.

For these geometric scales an ordinary sibling square already
has child twists ±1. It saves both weights at 4 as well.
Giving the same credit to the control raises −3 / −2 to
**+3 / +6**. The 68-product construction and all tested partial
replacements therefore fail the matched price gate. This
leaves other input encodings, product groups and output
compensations open.

## A simpler use of the change of scale

A field has the required t exactly when \(2^{22}\mid q-1\).
Seven of the 64 fields qualify. For a natural terminal use
the encoded input weights \(t^i,t^{i+8}\) up to signs at
i = 0,…,7. Use \(t^i,t^{i-8}\) on the swapped inputs in the
reversed case. This yields \(t^i(a\pm wb)\) or
\(t^i(b\pm a/w)\). The two child squares now need just signs
on wrapping. For a common extra power \(t^s\) multiply the
joined result at position j by \(t^{-2s-j}\) up to the
appropriate sign. The existing orientation gain is preserved.

The [integer replay](gfn_family_sparse_shift.py) tested both
signs, both orientations, unshifted and shifted tables, eight
endpoint sign patterns, zeros and dense data. All 3,920 square
comparisons passed and all 392 sign errors were detected.
For \(h=\lfloor q/2\rfloor\), each joined dot has magnitude
at most \(16h^2\), at most 3,985,967,145,199,599,616 in the
seven fields. The signed Montgomery finish is bounded by
\(H=\lfloor(16h^2+qR/2)/R\rfloor\), at most 1,427,177,472.
A floor product after the finish has pad at most \(Hh/R\),
within the existing inverse allowance. The next biased join
fits a signed word in every case.

### Cost of the table

The two original deep-root decodes and eight wraps disappear.
Fifteen output multipliers and one unit fold replace eight
multipliers and eight folds, costing seven extra operations.
Thus with all constants stored, the nominal saving is
\(8(2+p)+2p-7\), or 19 / 29 per eligible 16-word terminal.
There are 15 two-word forward weights plus a common unit, and
15 two-word inverse weights, against B's three deep words plus
the common unit. At 131,072 selectors that adds **28.5 MiB
per eligible field**.

An input weight h stores the nearest integer to Rh/q in its
high limb. Multiplying that limb by q and rounding after
division by R recovers h exactly. Share this limb for inverse
weights at price p per decode. Exponents can be compared
modulo 2²¹ when signs are free.

| Orientation | s | Forward exponents | Inverse exponents | Stored pairs excluding unit | Extra decodes | Arithmetic saving p=1 / 2 |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| Natural | −5 | −5,…,10 | −5,…,10 | 15 | 15 | 4 / −1 |
| Reversed | −2 | −10,…,5 | −11,…,4 | 16 | 14 | 5 / 1 |

To improve on 16 pairs, the forward interval of 16 distinct
exponents must contain zero. The finite enumeration in the
replay covers every such shift. These are the minimum pair
counts per selector among common power shifts. With half of
the selectors reversed the extra payload falls to **14 MiB
per eligible field**. At 320 GB/s a single transfer of the
extra table corresponds to 45.8752 microseconds per field.
This is a volume comparison. Caching, issue overlap, selector
divergence, register use and actual T4 time are unmeasured.

### Where it applies

The complete 68-product version takes 98,041,856 variable
products per full eleven-field terminal stage, down from
103,809,024. The shared [13-member line](gfn_family_power.py)
has five fields admitting zero discriminants. Even giving
away scale changes and optimizing the affected joins, all
eleven parents together cost at least 584 / 886 extra narrow
units for a full switch. Neither that line nor the d = 484
timing fixture contains any field eligible for the simpler
eighth-root control.

| Eligible fields per job | Public prefix | Public 42-bit list |
| ---: | ---: | ---: |
| 0 | 1,705,503 | 1,813,987 |
| 1 | 1,336,852 | 1,400,917 |
| 2 | 342,880 | 354,563 |
| 3 | 32,752 | 33,341 |
| 4 | 902 | 902 |
| 5 | 5 | 5 |

Take the smallest and largest counts first to bound the share
of eligible field slots in any filled list of 1,582,313 jobs.
On the prefix this gives 0 through 1,993,423 of 17,405,443
slots, at most 11.453%. The full list gives at most 2,006,284
slots. Later screening can restrict the feasible subsets.
At equal steps per job, if each saved unit at p = 1 removed one
of the [1,286 middle instructions](gfn_discovery_middle_reuse.md#results--december-22-2026),
even the largest prefix share projects about 0.0401% of middle
visits with the smaller table or 0.1692% with the literal table,
before new loads. These are sensitivities only. Defer this
layout. The much larger opportunity would be a way to remove
weighted products throughout the preceding layers while
keeping the same root storage and exact arithmetic.

## Reproduction

Use the [pinned run13 command](prime_thirteen_survival.md#reproduction)
and the [public record export](gfn_family_repartition.md#reproduction).
Omitting the rows argument skips the two list counts.

~~~sh
run13 gfn_family_sparse.py --rows "$my_tmp/rows.bin"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_sparse_check.py
run13 gfn_family_sparse_shift.py
~~~

The final checks took 6.83, 1.03 and 1.11 CPU seconds on one
low-priority M4 thread, with respective peak resident sizes
129,105,920, 20,447,232 and 79,233,024 bytes. Development
included a pilot and a separate table comparison. There was
no GPU or cloud run. No new candidate outcomes were used.
Keep the conditional 93,490.705158 T4-year estimate.

