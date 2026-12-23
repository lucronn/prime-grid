# Sparsity of the requested coefficient after dropping all other degrees

## Protocol · 2026-12-19

The [high-carry minor](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry.md)
retains all high coefficients through the target.
Bound the actual number of positive integer
solutions of \(r^2+6z^2=h^2-2t^2\) on the
[clipped sampling law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Can the mean be bounded by \(1.01n\) per
\(n\)-slot strip, counting every representation
before parity, with no prime-distribution
hypothesis? Aim for \(n\) if the constants allow.
Use the primitive projection after dividing out
the common content. For small content adapt the
four-chart Fourier completion, checking the
changed target even for an odd normalized digit.
Instead of summing all classes at every new wheel
prime simultaneously, use an even finite
inclusion-exclusion upper through degree eight.
Bound the large-content tail by the elementary
divisor method. Check all eight wheel sizes.

Test all positive centered locations at odd
heights below 256 in the admissible classes at
16 and three, with additional common factors of
both square types modulo 16. Compare primitive
copies with the normalized tilted product in
both height branches. Verify the dyadic change
of graph on every chart through four parameter
bits or a deterministic set of representatives
if full enumeration would be costly. Compare
the exact complete distributions under the
change and drop the correction term as a negative
control. Check the truncated sieve on small
subsets and the divisor bound through 2,048.
Use only low-priority integer arithmetic, reject
an identity on one failure and retain all
attempts. Report the cost of finding the support
separately from its cardinality.

### Follow-up after the rectangle bound

The full staircase upper gave 1.000106639 at
\(w=23\), also missing the \(n\) target for
\(w=20,21,22\). Replace its area in the numerator
by that of the smooth center actually retained.
The population still uses the full staircase.
Keep the same boundary error. Reprice every
wheel with an outward constant for the integral.
Check it independently using exact square-root
rounding on a fine partition. Reduce the sieve's
stored prime list in this second pass.

## An unconditional mean below one positive pair per slot

For one fresh uniform start let \(W\) count **all**
positive integer pairs \(r^2+6z^2=h^2-2t^2\)
over the retained slots. Then for every registered
wheel and width
\[
                       {\bf E}W < .999348\,n .                 \tag{1}
\]
The \(w=23\) bound before rounding up to (1)
is .999347476 per slot. Over the 172 preassigned
starts the expected total is below **8,383,045**
before parity. This includes all possible branches
as subsets of the root positions and counts each
original occurrence once. For example, if recovering
the nonnegative answers via unsigned arithmetic
modulo \(2^{33}-1\), the probability of even one
read reaching that size is below .000976 by Markov.
Other reader failures must fit the remaining .002
allowance. Exact binary arithmetic needs no such
overflow debit. None of these bounds find the
indices of the pairs.

### Reducing the common content

Set \(c=\gcd(h,t,z)\). Then \(c\mid r\) and
\((c,6M)=1\). Divide all coordinates by \(c\)
and normalize the new \(t'\) by the unique sign
with \(t'=1\bmod4\). Given \(c\), the original
sign is recovered by \(t=1\bmod4\). The new
positive pair has unit content, so the
[local count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyjoint.md) gives
exactly one raw tilted tuple. For an upper one
can now count all raw tuples. The reduced norm
condition is
\[
   N'=h'^2-2t'^2=(D-1)c^{-2}\bmod 2D,\qquad
       N'=1\bmod3,\qquad (N',M)=1 .
\]
Use the [two unimodular maps](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
with \(h'=3,1\bmod4\) respectively,
\[
 (x,y)=(h'+2t',h'+t'),\qquad(x,y)=(2t'-h',h'-t').
\]
They still give \(x=1\bmod4,\ y>0\) even.
The parities of the even and odd coordinates
follow from \(2h'\bmod8\), so the same sign
normalizations work for both square types of
\(c\bmod8\). Within each chart the raw
involution sending \(t'\) to \(-t'\) preserves
the symmetric domain, norm, wheel and condition
at three. The address is odd. Thus charge half
the unoriented count on each chart, including
both real signs. Summing over the complete
population of starts uses one occurrence per
original position by strip division.

### Transport to either dyadic target

For \(c\le 2^{2048}\) use the
[complete graph](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md) in
the original raw variables \((u,v,k,w_0)\)
where \(u,k=1\bmod4\) and \(v,w_0\) are
even. Here \(\Delta=x^2-2y^2\) must equal
\((1-D)c^{-2}\bmod 2D\). To transfer the
bound even when \(\Delta=9\bmod16\), choose
the dyadic unit \(\lambda=\pm c^{-1}=1\bmod4\),
take \(q=0\) or 2 as \(\lambda=1\) or 5
modulo eight, and choose \(p=1\bmod4\) with
\(p^2=\lambda-3q^2\). The latter is one
modulo eight. The linear map
\[
 (u,v,k,w_0)\longmapsto
 (pu+3qw_0,\ pv-3qk,\ pk+qv,\ pw_0-qu)                       \tag{2}
\]
has determinant \(\lambda^2\). In the tilted
coordinates it acts by
\((a,f)\mapsto(pa-3qf,qa+pf)\) and likewise
on \((b,g)\). Both \(h'\) and \(t'\) scale by
\(\lambda\), as do \(x,y\). It preserves the
odd orientations and permutes the four choices
of even residues modulo four. In the parameters
obtained after subtracting the chart offset and
dividing by four, (2) is an invertible affine
map. It carries the old graph to the new graph
and preserves character conductors on dual
frequencies. Thus the bound \(2^{9/2}Q^{-3/2}\)
holds at every nonconstant conductor \(Q\).
Every coordinate remains a valid pivot since
the four derivatives of \((\Delta-1)/8\) in
these parameters are odd. Only the complete
graph is transported. The real box is counted
in its actual coordinates.

### The real cut and local factors

Write \(U=T'/c\). Before orientation the area
in \((h',t')\) is at most \(U^2 C_*/2\) with
\[
 C_*=2\int_0^1\!\left(u-\sqrt{(2u^2-1)_+}\right)du
     =\frac{\log(1+\sqrt2)}{\sqrt2}.
\]
This follows from \(|2t'|<h'\) and
\(N'<U^2/2\), discarding the small lower
cut for the upper. The denominator of the
mean still has the staircase area
\(C=20928507/33554432\). On \(2^{16}\)
equal intervals use the left endpoint for
the increasing square root and round its
value down to the same mesh. This gives
\(C_*\le1338408429/2147483648\).

The [volume density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md)
in \((x,y)\) is \(\sqrt2\pi^2/3\) in the four
raw coordinates. Equivalently at fixed
\(2y=u^2+v^2+3k^2+3w_0^2\), \(x/y\) is
uniform on \([-\sqrt2,\sqrt2]\) from the
two-dimensional eigenspaces. Both chart
changes have Jacobian of absolute value one.
Use the [graph factors](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
\(1/64\) for the four residue charts,
\(4/D\) for the graph and \(8/9\) for three.
For the wheel the volume factor is
\[
 \delta L_+,\qquad L_+=
   \prod_{p\ {\rm split}\mid M}(1-\chi_p(-3)/p)^2
   \prod_{p\ {\rm inert}\mid M}(1-p^{-2}).
\]
At a field component of size \(Q\), each
nonzero norm value has \(Q-\chi_Q(-3)\)
representations, giving these factors. The
sign halving and two chart bounds cancel.
Divide by \(H=\delta T'^2 C/(9Dn)\). Before
endpoint and completion errors the resulting
upper for one \(c\) is
\[
       \frac n{c^2}\frac{\pi^2 L_+}{6\sqrt2}\,\frac{C_*}{C}.
                                                                    \tag{3}
\]

### Controlling the large wheel without completing all its classes

Impose the original wheel through \(2^{16}\)
in full. For each added split prime, its excluded
fraction in the raw residue box is
\[
 b_p=1-(1-1/p)^2(1-\chi_p(-3)/p)^2.
\]
Use the even Bonferroni sum through eight of
these exclusions at the actual integer points.
For the main terms CRT makes the intersections
products of the \(b_p\). With
\(\mu=\sum b_p<.4\), the excess over the
exact survivor product is at most the ninth
elementary symmetric sum, at most \(\mu^9/9!\).
Since the product is at least \(1-\mu\), the
relative excess is at most
\(\mu^9/(9!(1-\mu))\). The sum of absolute
weights for volume errors is at most
\(\exp(\mu)<1.5\). These subset sums are a
proof device. The replay computes only the
local products and the one sum.

For explicit uniformity let
\(b_0=K/2-\lceil(\log_2 c)/2\rceil\).
Cover the domain in each chart's four parameters
by the union of meeting cubes of side
\(A=2^{b_0-40}\). The domain has \(y<3U/2\).
The weighted Euclidean length of its raw vector
is at most \(\sqrt{3U}\). A cube moves that
vector by at most \(4\sqrt8 A\) in the same
norm. Since \(\sqrt U>2^{b_0-1}\), the
quadratic formulas for \(y\) and \(x\), with
operator norms \(1/2\) and \(\sqrt2/2\), move
\(h'/U,2t'/U\) by less than \(e=2^{-20}\).
The [monotone endpoint bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md)
increases \(C_*\) by at most \(8e+8e^2<9e\).
Use this very same outer cover in all signed
terms of the sieve.

Each intersection has odd modulus
\(R\le3M_{16}2^{8\cdot23}<2^{47879}\).
For each of its residue classes fit the four
progressions from below and above with whole
blocks of length \(B=2^{b_0-48000}\), step \(R\).
The side error relative to \(A/R\) is at most
\(RB/A<2^{-81}\), so its four-volume error
is below \(2^{-77}\) relatively, including
rounding of the endpoints. Even after absolute
summation and division by \(1-\mu\), this
costs less than \(2^{-73}\) relatively.

For the remaining absolute discrepancy use
\(P=D/4\). Each fourfold progression block
costs at most
\[
       P^3 2^{9/2} B^{-3/2}(d+2)^4<2^{209700000}
\]
by [box completion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md). Indeed
nonconstant modes with conductor through \(B\)
vanish using an unrestricted pivot. Crude upper
counts suffice. There are fewer than \(2^{184}\)
cover cubes per chart, \(2^{156}\) subsets,
\(2^{191516}\) classes per subset and
\(2^{191844}\) progression blocks per class
per cube. Even with both comparisons, all
charts and \(2^{2048}\) contents, the error
is below \(2^{211000000}\) before division by
\(H>2^{221490616}\). The directed calculation
allows a combined additive \(2^{-40}n\) for
these errors and the tail below.

### Large contents

Let \(X=X_0,\ L_0=2^{2048}\). For fixed
\(c>L_0\) use the reduced norms \(m\le X/c^2\)
in a single invertible class modulo \(6D\).
The centered signed multiplicity is at most
\(\tau(m)/2\) by conjugate ideals in the real
quadratic ring. There are at most \(\tau(m)/2\)
positive pairs from principal ideals in the
maximal order of discriminant \(-24\) since
the only units are signs. There are no zero
coordinates or square norms. Thus charge at
most \(\tau(m)^2/4\).

For every positive \(m\) one has
\[
              \tau(m)^2\le4
     \sum_{\substack{v\mid m\\v\le\sqrt m}} d_{16}(v).
\]
Take \(v\) to contain \(p^{\lfloor a/2\rfloor}\)
for exponents \(a\ge2\), together with the
smallest half, rounded down, of the primes of
exponent one. Then \(v\le\sqrt m\) and
\(\tau(m)\le2\tau(v)^2\).
The local inequality \((a+1)^4\le{a+15\choose15}\)
follows from the consecutive ratios or by
mapping four independent allocations into two
bins to the sixteen joint bins by assigning
the first \(j\) of \(a\) objects to bin one
for each requested count \(j\). The four
marginals recover all choices.

For \(v\le\sqrt X/c\) count at most
\(X/(6Dc^2v)+1\) multiples in the progression.
A nonunit \(v\) has none. Summing the sixteen
ordered factors gives
\(\sum_{v\le Y}d_{16}(v)/v\le(1+\log Y)^{16}\)
and \(\sum_{v\le Y}d_{16}(v)\le Y(1+\log Y)^{15}\).
Thus the entire tail costs at most
\[
 (1+\log\sqrt X)^{16}
           \left(\frac{X}{6DL_0}+\sqrt X\right)/H<2^{-1000}n.
\]
For small contents the coefficient of (3)
sums with \(\sum_{(c,6M)=1}1/c^2\le1.00006745555\),
using \(a_{c^2}\ge1\) in the [ordinary majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
No GRH or label model enters this mass bound.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlymass.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlymass.py) verified
1,112 primitive representatives at 925 centered
locations, including 104 scaled cases, 73 of
the other square type and 607 instances of
the \(h'=3\bmod4\) branch. On the two contents
five and seven, both charts and all four raw
branches, 65,536 graph points mapped onto the
full target parameter sets. Dropping \(q\)
failed 32,768 times. All 2,048 divisor checks
and 14 test expansions passed.

Products are rounded upward after each factor
at scale \(2^{96}\), using \(3.141593\) above
\(\pi\) and \(1.414213\) below \(\sqrt2\).
The first pass used a full sieve. The segmented
replay used the reduced integration region and
also reproduced the first bounds.

| Split exponent | Full staircase upper | Centered upper |
| ---: | ---: | ---: |
| 16 | .999714699 | .998955834 |
| 17 | .999506126 | .998747419 |
| 18 | .999931185 | .999172155 |
| 19 | .999885070 | .999126075 |
| 20 | 1.000077299 | .999318158 |
| 21 | 1.000056202 | .999297077 |
| 22 | 1.000050348 | .999291228 |
| 23 | 1.000106639 | .999347476 |

The largest cumulative exclusion sum is below
.361765 and the relative truncation bound below
\(4.59\cdot10^{-10}\). The two runs used
.59 and .50 M4 CPU seconds, 1.15 summed wall
seconds and 76,283,904 bytes peak RSS, reduced
to 37,765,120 bytes on the segmented replay.
A separate paper check supplied the direct
transport (2) and the shorter divisor estimate.
A sparse answer still calls for an algorithm
to locate or sum its entries. The full query
price and discovery projection stay open.
