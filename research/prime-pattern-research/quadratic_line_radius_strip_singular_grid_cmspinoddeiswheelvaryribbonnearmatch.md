# Reusing one theta progression across a full block

## Protocol · 2026-12-19

Take the [single-wrap run generator](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.md).
All pieces of one block have the same step. Test
whether completing the geometric theta series at
one piece and shifting to the others can remove
the individual pairings. Include rational functions
of the exponent variable, arbitrary finite corrections
and exactly the finite physical labels. Check whether
differences or ratios of differences repeat on the
whole physical law. Bound the number of coefficient
collisions in sparse combinations before claiming a
limit. Exclude neither a nonlinear evaluation nor a
jointly computed primitive filter by this argument.

Use every increasing triple and all six orderings
on the unrestricted multipliers 1 through 32 at
\(P=2^{26}\). Cross-check exact differences, reduced
ratios and the sparse-support counts on the first
eight small labels. Use \(P=2\) as a size control.
For the carry test use all intercepts at period 101,
lengths 9, 16 and 32 and all strides. Include the
small-step exceptions, coincidences of residues in
different pieces, sign reflections and equal exponents
from the immediate extensions of a piece. Test both
the ordinary concatenation and its boundary corrections
with exact integer exponents on small inputs. Reject
a general speedup without an acquisition price.

## Additional control after the first comparison

Test arbitrary degree-two masks, including those
using a different stride and scale in exponent space.
Can five matched terms occur off a line in the actual
slot/address diagram? At period 101 and length seven
take \(P=2^{26}\), local indices from zero through
six and multipliers \(5+6v_i\). Use strides
1, 2, 17, 33, 50, 51, 100 with intercepts 0 and
50. Fit the exact rational quadratic on every
ordered choice of three distinct output labels and
every increasing choice of three input indices having
room for two later ones. Check every pair of later
terms. Require affine address progression and
collinearity in the physical diagram. Test a
nonlinear four-point control separately.

## Boundaries and different residues

Use \(P=2^{166094356}\), period \(Q=q^{10}\) and
one step \(h,\delta\) from the [run construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.md).
The physical square root on a piece is \(L+jA\),
where \(A=6P\delta\) and \(L=1+P(b_*+6u)\).
For \(A\ne0\), let
\[
 B_L(t,x)=\sum_{j\in\mathbb Z}t^j x^{(L+jA)^2-2},\qquad
 H_L(t,x)=\sum_{j\ge0}t^j x^{(L+jA)^2-2}.
\]
At tag ratio \(t=z^{sh}\), length \(m\), the exact
polynomial after removing the initial tag is
\[
          H_L(t,x)-t^m H_{L+mA}(t,x),\qquad
 B_L(t,x)=H_L(t,x)+t^{-1}H_{L-A}(t^{-1},x).
\]
Both one-sided tails therefore matter in a bilateral
completion. These identities alone do not evaluate
a pairing with primitive counts.

For unit stride \(c\bmod Q\) and \(|\delta|>2h\),
different pieces have different \(L\bmod |A|\).
Otherwise at two positions \(i,j\) the address
difference is \(k\delta\) with \(|k|<Q/|\delta|\).
Since \(hc=\delta\bmod Q\), we have
\(i-j=kh\bmod Q\), hence exact equality by size.
The intermediate positions and addresses stay inside
the box by convexity and are on the same piece.
The reflected sign is impossible since all \(L\)
equal one modulo \(P\). Thus the complete supports
of the bilateral sums are pairwise disjoint. Failure
of these sufficient conditions has probability at
most
\[
      1/q+H(4H+1)/Q,\qquad H=\lfloor\sqrt{2(n-1)}\rfloor ,
\]
by a union bound over steps, each a unit modulo \(Q\).
This is below \(2^{-203}\) per block. The exceptional
seeds are still valid for discovery.

For fixed nonzero \(t\) these bilateral series are
even linearly independent over the rational functions
in \(x\). Clear denominators. Two distinct translations
of any series, or translations of two different ones,
can share only finitely many exponents. For unequal
shifts this follows from the finitely many integer
factor pairs of a fixed nonzero difference of squares.
At equal shifts use disjointness. Within a series
the reflection \(2L=0\bmod |A|\) is impossible.
Every nonzero polynomial multiple therefore leaves
infinitely many private coefficients. This holds
after arbitrary finite corrections. It addresses a
linear identity in the output variable, leaving open
common internal calculations and other extractions.

## Rigidity of the physical numbers

Write \(N_i=(1+Pi)^2-2\), now indexing by the actual
multiplier \(0<i<2^{2048}\). Then
\[
             (N_i-N_j)/P=(i-j)(2+P(i+j)).
\]
For a nonzero difference the value modulo \(P\)
first determines \(i-j\) by size, then the full
difference determines \(i+j\). Thus all nonzero
ordered differences are distinct.

More strongly, the ordered ratio
\((N_i-N_j)/(N_i-N_k)\) determines the ordered triple
of distinct multipliers. Suppose primed indices give
the same ratio. Cross multiplication modulo \(P\)
gives the exact equality
\[
             (i-j)(i'-k')=(i'-j')(i-k)
\]
since four times the difference of the two products
has magnitude less than \(P\). Cancel this common
nonzero factor. Compare the linear coefficients in
\((2+P(i+j))(2+P(i'+k'))\) and its counterpart by
subtracting four, dividing by \(P\) and reducing
again. This gives \(j-k=j'-k'\). The first equality
then forces a common translation of all three indices.
The quadratic terms give twice this translation times
\(j-k\) equal to zero. This proves the claim. A
prime-researcher independently audited this argument.

Any two distinct invertible affine images of subsets
of this family overlap in at most two exponents.
For \(t\) distinct images of sizes \(n_j\) with
nonzero coefficients, at least
\(\sum n_j-4\binom t2\) coordinates survive summation,
by retaining only those occurring once. For pure
translations the two becomes one, giving
\(t(n-t+1)\) for \(t\) shifts of an \(n\)-point mask.
A target of \(n\) distinct positions requires at least
\(\lceil(n-e)/2\rceil\) other affine images if \(e\)
target positions may be missed. These are exact
support results before folding exponents. Identical
maps must be combined before the count.

## Five matches force a line even for a new quadratic

Take a rational polynomial \(f\) of degree at most
two on integer arguments in an interval of span at
most \(2^{88}\). Suppose at least five distinct
physical labels of **one** sampled block occur among
its values, using a nonzero stride mod \(Q\). For
each matching argument \(j\), write \(f(j)=N_{b_j}\).
On any four of them the cofactors \(w_j\) of the
three columns \(1,j,j^2\) annihilate their quadratic
values. Each is a signed product of three index
differences, of magnitude at most \(2^{264}\). Hence
\[
            2\sum w_j b_j+P\sum w_j b_j^2=0 .
\]
The first term has magnitude below \(P\), so both
sums vanish separately. Interpolation on any three
arguments now gives polynomials \(B,C\) of degree
at most two taking the matched values \(b_j,b_j^2\)
on **all** matches. The polynomial \(B^2-C\) has
degree at most four and at least five zeros, hence
vanishes identically. Thus \(B\) is affine.

The sampled addresses \(v_i=(b_j-b_*)/6\) are affine
in \(j\) at these matches. For any three matching
points, the determinant of columns \(1,j,v_i\) is
zero. Reducing \(v_i=a+ci\bmod Q\) shows that
\(\det(1,j,i)\) is divisible by \(Q/\gcd(c,Q)\ge q\).
Its magnitude is at most \(2\cdot2^{88}2^{25}<q\).
So the slot \(i\) is also affine in \(j\), and all
matches lie on one line in the slot/address diagram.
The four-point control \(v=2j^2-7j+10\) at
\(j=0,1,2,4\) gives values \(10,5,4,14\) whose
squares also interpolate quadratically on those four
arguments. It demonstrates the limit of the
polynomial-square step.

**Cost of arbitrary short quadratic masks.** Write
\(K_2\) for the number of such masks needed to cover
all slot exponents in a block, allowing arbitrary
weights, surplus terms and cancellations. Each mask
meets the block on a line or has at most four hits.
Use \(N=n-1,D,T,h,z\) from the [line-cover proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.md)
and write \(P_1=h+z\). Classify the masks into
\(J\) parallel lines, \(R\) nonparallel lines and
\(E\) exceptional masks with at most four hits.
For \(R+4\ge N/T\) the total is at least \(\sqrt N-4\).
Otherwise every chord in
\[
            (R+4)hz/N<s<P_1-(R+4)hz/N
\]
has at least \(R+4\) points. If its parallel line
is absent, at least four points require exceptional
hits. These are disjoint between the chords. Thus
\(J+E\ge P_1-1-2(R+4)hz/N\). Minimizing after adding
\(R\) gives \(P_1-5\) or \(N/T-5\) as lower bounds
according to the sign of \(1-2hz/N\), exactly as
in the earlier argument. For \(z=0\) the following
bound is immediate. Altogether
\[
            \min(D,\sqrt N)-5\le K_2\le\lceil D\rceil .
\]
The upper bound uses the ordinary generated pieces.
For zero stride the diagram has only one distinct
label and the bound is trivial. The finite median
intervals therefore widen only to **5,249–5,254**
and **793–798** per block. Allowing unrelated short
quadratics preserves the square-root scale. The
argument is per block and cannot be summed across
blocks without further analysis. It gives no
runtime lower bound for calculating the final two
weighted answers directly.

## Reproduction

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearmatch.py
~~~

The [exact comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearmatch.py) found
no duplicate among 992 differences or 29,760 ordered
ratios, against 386 and 12,351 repeats at the small
base. All 255 translated-support tests attained the
singleton bound. In 30,603 block tests, including
303 zero strides, 23,230 passed the large-step
condition. All 7,532 repeated residues were on the
other cases. Both immediate tail terms on each piece
gave 219,006 checks. Only the zero strides had
overlap with those tail exponents. Of 29,400 rational
quadratic fits, all 406 five-point matches satisfied
both affine identities. No target-size powers, sieve
or prime labels were generated.
