# Can the affine geometric read skip the long middle?

## Protocol · 2026-12-19

On the [one-row sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md), hold the
short random variables fixed. Split the uniform intercept
as \(k=k_0+Y h\), \(0\le h<2^{250}\). Check whether
the nonzero geometric words after the low section can
be listed, or their cyclic translates spanned with few
field vectors. Include the variant which keeps the high
limbs but replaces the shared middle digits by a short
period. Charge any exceptional words or choices separately.
Use the actual rule for choosing one index from the
joint answer. Test both the four- and three-weight versions.
Reject a shortcut if even a free implementation with one
guaranteed successful proof for a selected prime cannot
reach half. Check the same claim when a small number of
exceptional positions can be corrected.

Compare cyclic rank by elimination with the order of
vanishing at one for toy vector words. Include periodic
and sparsely corrected controls. On miniature arithmetic
rows of widths six and eight check clipping, three- and
four-moment recovery, the sparse-list debit and the
maximum possible prime yield of an arbitrary predictor
constant on a dyadic progression. Use exact primality
and half-divisor parity. Verify the probability constants
by directed rational operations and test the no-wheel
case in the [gap average](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md).
This is a test of limited representations of the actual
answer, with no training or prediction on a holdout.

## Additional test before running

The [joint chart enumeration](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md)
leaves the high equation until the end. Check its actual
feasible triples and possible repeated charts at
\((U,D,B,n,q,W)=(32,64,32,4,25,17)\) and
\((128,256,4,2,1,65)\). Take \(Y=U/2\) and set the center to
\(6D((n-1)W+k)+5D-1\), with \(0\le k<2S\) and
\(S=(U/2)/(D/U)\). Verify a bijection with genuine
representations, support parity, the invariance of the
feasible set under \(k\mapsto k+S\), the exact mean per
chart and the count of repeated-point exceptions. Test
whether even an oracle that lists nonempty charts from
the low data would fit the cost. Reject any argument
which treats the average number of points as a pointwise
lower bound.

## The actual height response

Keep all short stride variables fixed. For each fixed
\(k_0=k\bmod Y\), the remaining \(h=\lfloor k/Y\rfloor\)
is uniform below \(L=2^{250}\). Define the vector
\(R(h)\) of all geometric responses in (1) of the
[affine calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md). These are actual
ordinary coefficient sums after taking field parity.
In scaled coordinates increasing \(h\) by one adds
\(qY\) to the endpoint of the same section. No change
to its mask, low residue, ordering or width is needed.
The index-selection rule uses just this word and
independent coins, with rejection if there is no match.

If a procedure lists all the nonzero vectors on such a
fiber, its conditional discovery probability is at most
the list length divided by \(L\). This is also true for
any low-data rule listing potential successful heights.
For example a cap of \(2^{74}\) entries gives at most
\(2^{-176}\) probability of success through the list.
Giving every remaining T4 second to a single list at
\(10^{15}\) entries per second permits fewer than
\(2^{74}\) entries. This upper even allows zero-cost
testing and proof. If the whole list is built on a
randomly chosen fiber before doing the individual read,
a half-success target needs expected length at least
\(2^{249}\). No prime-tuple assumption enters this count.

## A bound for periodic answers and arbitrary progression parts

Consider a partition of a height fiber into disjoint
arithmetic progressions. The proposed proof index or
its probability distribution is fixed on each part.
The partition can depend on the fixed data and even on
the complete answer table. At a fixed candidate index,
a part of length \(m\ge2\) and positive step \(\Delta\)
samples one progression of step \(Q=6DY\Delta\).
Here \(Q\le6DK<X/2^{31}\), so a nonunit residue only
gives composites. Otherwise the interval from one step
before its first label, open on the left, through its
last label has length \(mQ\). The interval
[Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
gives prime fraction at most
\[
     \min\left(1,\frac{6}{\log m}
              \prod_{\substack{p\mid\Delta\\p\ge5}}\frac p{p-1}\right).
                                                                  \tag{1}
\]
The same upper holds after averaging a fixed distribution
of proposed indices, even with an exact proof for free.
The scaled multiple used for computing the word is
irrelevant here since the proof uses the original label.

For dyadic steps take \(c=6\). For general steps in
this fiber take \(c=19.05\). Indeed \(\Delta<2^{250}\),
the product of primes five through 193 exceeds this,
and the product of \(p/(p-1)\) for five through 191
is below 3.175 by exact integer arithmetic. Taking
the smallest possible distinct primes maximizes that
ratio. These choices of \(c\) majorize the numerator
of (1). Put \(f(m)=m\) through \(e^c\) and
\(f(m)=cm/\log m\) thereafter. The slope drops by
\(1/c\) at the join and the second derivative on the
right is \(c(2-\log m)/(m(\log m)^3)\le0\).
Thus Jensen for \(R\) parts bounds the overall success
fraction by
\[
       \frac R L f(L/R)=\min(1,c/\log(L/R))                  \tag{2}
\]
with the trivial bound at \(R=L\). The conclusion holds
for randomized partitions by conditioning on their coins.
Equivalently with variable part counts one can apply
Jensen to the concave perspective \(R f(L/R)\) and
the mean number of parts. Covering only some heights
while rejecting the rest preserves the upper by monotonicity
of \(f\) and the same concavity argument.

For dyadic steps \(R\le2^{232}\) gives at most
\(6/(18\log2)<.481\). Arbitrary steps with
\(R\le2^{195}\) give at most \(19.05/(55\log2)<.5\).
For \(R=2^{74}\) dyadic parts the upper is **.049183**.
Arbitrary exceptions with total probability \(\epsilon\)
add at most \(\epsilon\). In particular an approximate
low-period calculation with .002 execution risk still
falls short on these dyadic bounds.

### Cyclic rank

Let \(T\) be the cyclic left shift of the table \(R(h)\)
and let \(r\) be the dimension of the span of its shifts
over the coefficient field. In characteristic two,
\((T+I)^L=0\). On this span the nilpotence index is at
most \(r\) for a nonzero word. Thus \(r\le2^b\) implies
\(T^{2^b}R=R\), also true for zero. The same implication
holds if each component has shift rank at most \(2^b\).
The table then uses at most \(2^b\) dyadic progressions,
so (2) applies to the prescribed one-attempt decoder.
In particular no universal rank bound at or below
\(2^{232}\) suffices for a 50 percent plan of this type.

One can also quantify the frequency of hard fibers for
the actual four-weight table. The [mixed bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymixed.md)
gives success above .6006609 before operational losses
under Dirichlet GRH. If a fraction \(a\) of fibers have
cyclic rank above \(2^{74}\), this success is at most
\(a+(1-a)\cdot.049183\). Consequently \(a>.579\).
This does not require fixing the prime moments separately
on each fiber. It concerns the complete cyclic orbit,
not the cost of evaluating one entry at a known height.

### The long middle of the address

Write \(B_0=2^{640}\). Instead fix \(h\), the low
\(k\bmod B_0\) and every stride variable. Now
\(j=\lfloor(k\bmod Y)/B_0\rfloor\) is uniform below
\(L'=2^{221489706}\). The scaled endpoint increases by
\(qB_0\) per step in \(j\), keeping its low digit
and the low carry thresholds fixed. Its top digit
changes at most \(q\) times. A period \(2^b\) in the
middle digit is also such a period in \(j\) modulo
\(2^b\). Even a separate periodic rule at every top
digit uses at most \((q+1)2^b\) dyadic parts. For
\(b=74\) this gives a bound below \(4\cdot10^{-8}\)
from (2), using the dyadic step \(6DB_0\,2^b\) in
label space, \(q<2^{206}\), and \(L'\) in place
of \(L\). The common middle may be processed once
and reused. Erasing it except for a short period
requires a different source of index information.

## The feasible charts alone are already too numerous

Use the [joint lattice algorithm](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md)
for the four-weight word. It represents all positives
\(a^2+6b^2=qN_i\), writing \(a=r+Uu,\ b=s+Uv\).
The relevant sizes are
\[
 \begin{gathered}
 U=2^{110994500},\quad J=U/2,\quad B=2^{55496386},
      \quad c_0=D/U=2^{496146},\\
 S=J/c_0=2^{110498353},\qquad H=K/S=2^{110992243}.
 \end{gathered}
\]
A chart consists of one of the \(U\) odd residue pairs
\((r,s)\) below \(U\) with \(r^2+6s^2=qA\bmod2U\).
The positive boxes have \(0\le u,v<B,\ 0\le i<n\).
The necessary lattice equation modulo \(J\) is
\[
          ru+6sv+3c_0 l i
            =(qA-r^2-6s^2)/(2U)\pmod J.                     \tag{3}
\]
Fix the stride variables, and let \(k\) vary. The
charts are fixed since \(2U\mid6D\). Increasing \(k\)
by one adds \(3q c_0\) to the right side. Thus the
**entire feasible set** of (3) depends on \(k\bmod S\)
only. At fixed low index there are \(H\) equiprobable
high lifts. Each triple in a given chart satisfies the
full norm equation at at most one lift, since \(qA\)
increases strictly. A list of \(R\) feasible points
based on the low data therefore covers at most \(R/H\)
of the draws. This counts all exact points, even ones
that would cancel in the field answer.

This argument can charge one unit per *chart*, even
if every feasible point within each chosen chart is
given free. For fixed \(v,i\) equation (3) modulo
\(c_0\) determines one class of \(u\) since \(r\)
is odd. Exactly \(B/c_0\) values are possible.
For each of these the rest of (3) fixes one low
\(k\bmod S\), since \(3q\) is odd. The mean number
of feasible points per chart over low draws is exactly
\[
                   \frac{B^2 n}{c_0 S}
                   =\frac{B^2 n}J=2^{-1700}.                \tag{4}
\]
Thus the full list has mean \(2^{110992800}\).
To get a success bound rather than just an expectation,
use the [homogeneous difference estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md).
Fewer than \(2^{110993200}\) charts can have any nonzero
bounded difference, independent of \(k\). Grant all of
these exceptional charts at once. By (4) their expected
feasible count is below \(2^{110991500}\). Dividing by
\(H\) gives probability below \(2^{-743}\) that any of
them supplies an actual point. Every other chart has at
most one feasible point at a fixed low index. Hence a
rule choosing at most \(R\) further charts using only
low data covers at most
\[
                          2^{-743}+R/H .                    \tag{5}
\]
The same argument permits free access to every low
feasibility result. A yes/no query stopped on first hit
only needs its all-miss path counted. If at most \(b\)
additional bits about the high lift may affect list
selection, union over the possible lists replaces \(R\)
by \(2^b R\) in (5). At \(R=2^{74}\) success of one half
requires at least **110,992,168 additional bits** in this
model. These bits are present in the input. The result
requires using them to select charts, or summing many
charts together. It gives no lower bound on a method
that does so. A second prime-researcher independently
checked the lifts, multiplicities and exception debit.

## Reproduction and next test

Run the [finite replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.py) with
Python 3.14.6 and -B on one low-priority Apple M4 core.
It used .18 CPU seconds, .22 wall, peak RSS 36,814,848
bytes. It confirmed both arithmetic product guards,
the two row prices at 1.011, the shorter variant at
1.006 and the unrestricted-stride price at 1.116.

All six 32-entry arithmetic tables had cyclic dimension
32 by binary elimination and the order at one. For a
vector polynomial \(P\) in the cyclic module use the
minimum vanishing order \(v\) across coordinates.
Its shift span has dimension \(L-v\), because
\(x^L-1=(x+1)^L\). The replay packs binary columns
of field coordinates. The same order is obtained by
testing the vector's finite differences over either
field. A single exceptional entry had dimension 32,
the repeated four-word control had dimension four.
Across 192 miniature heights there were 190 nonzero
words, 168 within capacity, and 160 within capacity
with a prime. All 36 optimal periodic-index checks
obeyed the unrestricted per-height upper, 30 strictly.
The small samples check exact identities only.

The first lattice box had 32 charts, 65,536 feasible
points over its low draws, 256 multiple cells and 208
true points over both lifts. The second had 128 charts,
2,048 feasible points, 384 multiple cells and 160 true
points. Both matched independent integer square-root
enumeration and the ordinary parity for every slot.
The small boxes deliberately include repeated points
per chart to test that part of the argument. The
production exception bound is analytic.

The next test should apply the high lift in the search
itself. After (3) divide the residual norm by \(U^2\)
and keep its exact dependence on the high index before
choosing a chart. Test whether both the low congruence
and high quotient can be imposed on blocks of charts
by a summed operator with a priced first value.
