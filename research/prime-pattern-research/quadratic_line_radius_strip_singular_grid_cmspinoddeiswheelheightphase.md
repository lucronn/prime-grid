# Contracting the scalar and height phases of a signed row

## Protocol · 2026-12-19

For the [signed packet](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
impose the exact height first. At one surviving address
frequency, sum the primitive scalar and the full height
frequency directly from the [joint transform](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelorbital.md).
Check the sign and the normalization against the physical
slot mask. Determine which frequencies remain after the
entire slot progression, and whether simple factor weights
can replace them on the actual shell. Bound collisions of
two genuine terms at the same pair of radii by a separate
integer-difference argument. Charge the cost of evaluating
any proposed factor weights.

The following is a paper calculation. The center and
frequency identities use complete dyadic orbits. The
last part uses the real coordinate bounds and the
joint distribution of wheel starts.

## A direct contraction at fixed address frequency

Write \(Q=2^n,\ n\ge6,\ e_D(t)=\exp(2\pi i t/D)\)
for integral dyadic arguments reduced modulo \(D\).
Fix the compatible center outputs \(x_*,y\), with
\(x_*=1\bmod4,\ y\) even. Put
\[
 \pi=\sqrt2,\quad \xi=x_*+y\pi,\quad
 \Delta=x_*^2-2y^2,\quad
 v=(x_Z-x_*)/4,\quad w=(y_Z-y)/4 .
\]
Use the character \(\chi\) equal to one at \(1,3\bmod8\),
minus one at \(5,7\bmod8\), and zero on even integers.

Let \(\Omega_h(v,w)\) be the positive-sign center average
at odd scalar \(h\bmod Q\) and let \(\widehat\Omega_h(a,b)\)
use the negative Fourier sign in the two outputs, normalized
by \(Q^2\). At \(w=0\) the height character is one.
For a shift \(t\) divisible by \(2^{\lceil n/2\rceil}\),
the coefficient of \(e_Q(av)\) in the normalized signed
read, including the outer orientation sign, is
\[
       D_t(a)=\frac{\chi(x_*)}{4}
             \sum_{h\bmod Q,\ h\ {\rm odd}} e_Q(-hx_*t)
                              \sum_{b\bmod Q}\widehat\Omega_h(a,b).
                                                                  \tag{1}
\]
The sign difference of the two bins leaves precisely
the odd scalars and the factor \(1/4\). For a node
\(\mathcal I=\{i_0+2^d r:0\le r<2^{18-d}\}\),
use the shifts \(t_i=Ji-Q/8\). Then
\[
 \boxed{\displaystyle
    \sum_{i\in\mathcal I}D_{t_i}(a)
       =\frac{2}{Q}(1+i_{\rm c}^{-a})[a\ {\rm odd}]
                     \sum_{i\in\mathcal I} e_Q(-aJi),}       \tag{2}
\]
where \(i_{\rm c}=\sqrt{-1}\). In this formula
\(i\) in the progression is a signed integer index.
There is no remaining root lift or sum over either
frequency in (1).

### First sum the scalar

By the joint formula only \(a=h x_*\bmod4\) and
\(b=-2hy\bmod8\) survive. Thus \(a\) is odd, and
for fixed \(a\) the allowed \(b\) form a single class
modulo eight independent of the surviving high bits of
\(h\). For such a pair write
\[
 c=b/2,\qquad \tau=a+c\pi,\quad
 D=a x_*+2cy,\qquad A=\Delta D/(a^2-2c^2).
\]
Both \(A,D\) are odd. The joint coefficient equals
\[
 -\frac{32}{Q^2}e_Q\!\left(
     \frac{\operatorname{Re}
       [\xi(h\bar\xi-\tau)^2/\tau]}4\right)
 =-\frac{32}{Q^2}e_Q\!\left(
              \frac{Ah^2-2\Delta h+D}4\right).
\]
The bar changes the sign of \(\pi\). The division
is taken on dyadic integers before reducing the phase.

Including the shift, the stationary scalar is
\(H=(\Delta+2x_*t)/A\). It lies in the required class
\(h=a/x_*\bmod4\), since \(a\) is odd and \(c\) is
even. Write \(h=H+4z\). Summing over \(z\bmod Q/4\)
contributes \((Q/4)G_{n-2}(A)\), where
\[
 G_l(u)=2^{-l}\sum_{z\bmod2^l} e_{2^l}(uz^2).
\]
The constant phase numerator after completing the
square is
\[
 \frac{D-(\Delta+2x_*t)^2/A}{4}
       =\frac{8\rho^2}{D}-at+\frac{8c\rho t}{D}\bmod Q,
 \qquad \rho=(cx_*+ay)/4 .                                  \tag{2a}
\]
Indeed \(D^2-\Delta(a^2-2c^2)=2(cx_*+ay)^2\),
\(x_*(a^2-2c^2)=aD-8c\rho\), and \(Q\mid t^2\).
Also \(A=a x_*\bmod8\), as \(4\mid b,\ 2\mid y\)
and \(\Delta=1\bmod8\). Thus this Gauss factor
is constant throughout the next sum.

### Then sum the height frequency

As \(b\) varies in its allowed class, \(\rho\)
runs once modulo \(q=Q/8\). Now
\(D=(a\Delta+8y\rho)/x_*\). Make the substitution
\[
       z=\rho/\sqrt{1+8y\rho/(a\Delta)} .
\]
The root is one modulo four. The map is the identity
plus twice an integral restricted series, and thus
bijective at every binary precision by successive
lifting. To see the series assertion directly, expand
the inverse square root. The coefficient of the
\(k\)-th power of its increment is
\((-1)^k\binom{2k}{k}/4^k\) and \(16\mid8y\).
The first term of (2a) now gives \(e_q(x_*z^2/(a\Delta))\).
The last term contributes \(e_q(c\rho t/D)\).

Let \(r=\max(0,n-3-v_2(t))\), with \(r=0\) at \(t=0\).
The last factor depends only on \(z\bmod2^r\), since
the inverse substitution and all remaining operations
in \(c\rho/D\) preserve congruences. If \(r>0\),
translate within a class by \(q/2^{r+1}\).
The square of the shift vanishes modulo \(q\),
as \(2r+2\le n-3\). The linear change of the quadratic
phase forces \(z=0\bmod2^r\) for a nonzero class sum.
On that class the last factor is one. The unweighted
quadratic sum has exactly the same vanishing classes.
This is the [slowly varying weight argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpacket.md)
in a single variable.

Thus the full sum over \(b\) contributes
\((Q/8)G_{n-3}(x_*/(a\Delta))e_Q(-at)\).
Again the unit equals \(ax_*\bmod8\). The two
Gauss factors multiply to
\(i_{\rm c}\chi(ax_*)2^{7/2-n}\) by the elementary
[quadratic formulas](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelorbital.md).
With the normalization in (1) this gives
\[
       D_t(a)=-i_{\rm c}\chi(a)\frac{2^{3/2}}Q e_Q(-at)
          \qquad(a\ {\rm odd}).
\]
Finally \(e_Q(-at_i)=e_8(a)e_Q(-aJi)\). The four
odd classes modulo eight give
\(-i_{\rm c}\chi(a)2^{3/2}e_8(a)=2(1+i_{\rm c}^{-a})\),
proving (2). The substitution and lifts above serve
only in the proof. The closed result needs none of them.

## Which frequencies survive the physical packet?

Use \(K=166490646,\ T=2^K,\ Q=4T,\ n=K+2\),
\(J=M2^\nu,\ \nu=166442935,\ s=n-\nu=47713\).
The factor after removing the phase of \(i_0\) in (2) is
\[
                  \sum_{r=0}^{2^{18-d}-1}
                            e_{2^{s-d}}(-aMr).
\]
For every odd \(a\) the ratio has order \(2^{s-d}\),
strictly exceeding the length. Thus all \(Q/2\) odd
frequencies survive at every node, including leaves.
This statement remains true for a geometric packet
in an odd splitting field. For arbitrary nonzero rational
weights on the indexed slots it holds over the complex
numbers as well. The polynomial of those weights has
degree below \(2^{18-d}\), and the minimal polynomial
of a primitive \(2^{s-d}\)-th root has degree
\(2^{s-d-1}\). In particular replacing some terms by
independent integer signs cannot create a Fourier zero.

The inverse transform of (2) on the complete cyclic
address is a sum over \(i\) of the following four atoms,
with \(v=g-g_0,\ g_0=(x_0-1)/4\),
\[
 \begin{array}{c|rrrr}
 v&Ji&Ji+Q/4&Ji+Q/2&Ji+3Q/4\\ \hline
 \text{weight}&1&1&-1&-1 .
 \end{array}
\]
This also checks the sign in (2) independently.
For a physical pair \(|x_Z|<\sqrt2 T'\) and padded
target \(|x_0+4Ji|\le2T'\), so
\(|g-g_0-Ji|<T=Q/4\). Only the first atom is reachable.
In particular the exact cyclic multiplier has rank
\(Q/2\) as a function of two unrestricted address
arrays \(e,f\) through \(g=e-3f\). This does not yet
describe its rank on the physical height slice.

### Grouping the repeated high frequency bits

Let \(A_y(g)\) be the exact-height multiplicity of
the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Write \(B=g_0+Ji_0,\ H=2^{\nu+d},\ L=Q/H=2^{s-d}\).
For \(a_0\) odd modulo \(L\), summing the high copies
of the address character gives exactly
\[
 \sum_{k=0}^{H-1}\sum_g A_y(g)e_Q((a_0+kL)(g-B))
       =H\sum_{z\in\mathbb Z}A_y(B+Hz)e_L(a_0 z).
\]
The multiplier \(1+i_{\rm c}^{-a}\) and the geometric
factor are constant across those copies. This reduces
the outer frequency list to \(2^{s-d-1}\) characters,
provided that the inner physical sums already impose
\(g=B\bmod H\). The remaining transform on \(z\) has
the four atoms above at \(Mr\) and its quarter shifts
in the shorter period. The same real bound eliminates
all but exact equality \(z=Mr\). Thus computing the
copies by orthogonality first imposes the original
dyadic address restriction and then the odd wheel
and slot restriction. At the root even the short
outer list would take over \(2^{47662}\) seconds at
\(10^{15}\) visits per second.

## Rank on the actual exact-height support

For an oriented first term \(A=(a,b)\) put
\[
 R=a^2+b^2,\quad W=b^2+2ab-a^2,\quad
                 l=(R-1)/4,\quad e=(W+1)/8 .
\]
Use \(S,W',l',f\) for the second term \(B'=(c,d')\).
The matched heights obey \(R+3S=2y\) or
\(l+3l'=Y=y/2-1\). At one radius, equality of
addresses modulo \(2^{K/2}\) already forces equality
of oriented terms. This follows from the
[circle identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelbinparity.md),
since the physical coordinate diameter is less
than \(4\sqrt T\).

For any fixed input term the height therefore fixes
the other radius, and \(e-3f=g_0\bmod2^\nu\) fixes at
most one term of that radius. The argument works
from either side. The matrix indexed by the two
physical term lists and requiring both the height
and the requested slots is a partial permutation
matrix. Its rank over any field equals its number of
nonzero pairs, counting every integer contribution.
The same holds for unit signs on those pairs.

There is a different rank when the height is imposed
outside this matrix by coefficient extraction. One may
then set the weights of every unmatched pair arbitrarily.
At a fixed height split the prescribed submatrix is
again a partial permutation. The minimum rank of a
completion is precisely the **maximum** number of
occupied pairs at any one split. The lower bound is
given by the corresponding prescribed submatrix.
For the upper bound, number the occupied pairs in each
split separately. For each ordinal take the outer
product of the two indicators of endpoints with that
ordinal, across all splits. On a matched split this
gives exactly that pair if present. Different splits
constrain disjoint row sets and disjoint column sets,
so every extra cross term is discarded by the height
extraction. An arbitrary weight can be put on one
endpoint of each pair.

### Independent bound for a repeated exact split

With probability exceeding \(1-2^{-54999297}\)
across the 386 sampled roots, **no two true pairs
have the same split**. The same event handles all
descendants. The following bound uses exact integer
differences alone. It does not require a result for
partially selected or near-matching addresses.

Two distinct pairs at a common split have first
address difference \(\delta\) and second difference
\(\delta'\) satisfying
\[
                 \delta-3\delta'=k'J,\qquad |k'|<2^{18}.
\]
Neither difference can be zero by the circle argument.
Both have magnitude below \(T\). Let \(m(\delta)\)
count ordered first terms of the same radius below
\(2T\) with that difference, over all such radii.
In the [integral square coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md)
their difference of squares is \(8(1+\sqrt2)\delta\).
The ordered count per nonzero difference is bounded
by \(2^{120}\tau_F((8(1+\sqrt2)\delta))\) for
\(F=\mathbb Q(\sqrt2)\), by the signed embedding
bins in that calculation. The argument also applies
to the second terms, with the opposite square sign.

The ideal of eight is the sixth power of the unique
prime above two, \(1+\sqrt2\) is a unit and any
rational prime has at most two prime factors counted
with ramification degree in this field. Thus
\(\tau_F((8(1+\sqrt2)\delta))\le7\tau(|\delta|)^2\).
The [ordinary divisor moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md)
now gives for either histogram
\[
 \sum_{0<|\delta|<T}m(\delta)^2
   \le 2^{240}\cdot98\sum_{l\le T}\tau(l)^4
   \le 2^{240}\cdot98\,T(1+\log T)^{15}
   <2^{K+652}.
\]
Here \(98<2^7,\ 1+\log T<2^{27}\). For fixed \(k'\)
the affine rule between the two differences is
injective on its integral domain, so Cauchy gives
the same upper for the number of ordered collisions.
There are fewer than \(2^{19}\) gaps. The first pair
fixes its unique start by its height and the positive
residue of \(x\bmod R'\). Divide by the
[joint supply](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
\(H_*>2^{221490623}\) and allow \(386<2^9\) starts.
The result is less than \(2^{K+652+19+9-221490623}
=2^{-54999297}\), as claimed. This is a separate
second-moment proof for exact coincidences.

## Computing an endpoint weight without enumerating slots

A rank-one completion is explicit on that event.
For each endpoint take the indicator that it has
a partner in the requested slots at the exact
height. To compute it at a proposed first endpoint,
require \(l'=(Y-l)/3\) integral and nonnegative,
and set \(f=(e-g_0)/3\bmod2^{K/2}\), using the
odd inverse for this last division. From a second
endpoint instead set \(l=Y-3l'\) and
\(e=g_0+3f\bmod2^{K/2}\), requiring nonnegative
height. The resulting proposed height and address
residues determine the other term by the following
single lift.

Write \(r=K/2+2\), and use \(h,z\) for the target
height and address in either factor. In
\(\mathbb Z_2[\sqrt2]\) solve
\[
  t+t^2=2(h+z)+(h+2z)\sqrt2\bmod 2^{r-1},\qquad
  t=(h\bmod2)(1+\sqrt2)\bmod2 .
\]
The initial value satisfies the equation and fixes
the orientation. Its derivative \(1+2t\) is a unit.
This is an ordinary Newton lift with \(O(\log r)\)
precision doublings. Writing \(t=t_0+t_1\sqrt2\),
the unique oriented pair modulo \(2^r\) is
\[
                       (1+2(t_0-t_1),\,2t_1).
\]
Indeed the square of \(1+2t\) is the square-coordinate
expression \((2R+W)+(R+W)\sqrt2\) with
\(R=1+4h,\ W=8z-1\). This uses only \(h\bmod2^{r-1}\)
and \(z\bmod2^{r-2}\). Take centered representatives.
Every physical point lies strictly in this box.
Check the exact radius and compute the full signed
integer address of the recovered point. Verify
\(e-3f-g_0=Ji\) with \(i\in\mathcal I\), using
the actual node and both signs of \(i\). This is
an exact endpoint test for every sampled start.
A first-factor sign, slot tag or vector weight
can be evaluated once the partner is known.

Let \(A(U),B(U)\) sum the accepted first and second
terms with exponents \(l,l'\) respectively. Then
\[
            [U^Y]A(U)B(U^3)=\sum_{l+3l'=Y}m_{l,l'}^2
\]
for \(m_{l,l'}\) the number of requested pairs in
that split. On the high-probability event this is the
integer answer. Even with collisions the parity is
exact, since a square has the same parity as its
argument. For a binary submask apply the identical
submask on both endpoint tests. If an integer odd
accumulator is required without the collision estimate,
the squared total is bounded by the square of the
root mass. A word modulo \(2^{68}-1\) suffices on
the same range event as the earlier unsigned bound
\(C_{\rm root}<2^{34}-1\).

There is also the deterministic integer identity
\[
               [U^Y]\frac{A(U)}{1-U^3}
                         =\sum_{l+3l'=Y}m_{l,l'} .
\]
Each accepted first term already has a unique partner,
and the geometric factor supplies its height once.
These formulas show why the rank-one completion
alone gives no timing improvement. The endpoint
tests still encode the full claim of membership.

## A barrier for a basis shared across starts of one height

The preceding rank-one weights depend on the address
of the sampled root. Suppose instead a family of
functions on the **actual integer shell** is computed
at fixed \(y\), and every compatible root mask at
that height must be a linear combination of those
same functions. These functions may themselves be
nonseparable. The following bound concerns pointwise
mask recovery. Scalar values evaluated on a single
known vector of coefficients have a different scope.

For \(B(y)\) the number of nonempty roots at \(y\),
the minimum basis size is \(B(y)\), since their
supports are disjoint. In particular there is an
eligible height with
\[
                           B(y)>2^{54999338}.                \tag{3}
\]
More than \(2^{K-647}\) different eligible heights
have \(B(y)>2^{54999337}\). The argument uses the
unconditional integer first moment, with no need
for a prime distribution assumption.

To see this, let \(C\) be the true integer count of a
root and sum over all starts. Put \(d_0=111490646\),
\(D_0=2^{d_0}\), \(X=2T^2\). Each root has at most
\(2^{18}\) slots and every physical \((x,y)\) fixes
at most one root. By Cauchy and the
[ideal multiplicity bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md),
\[
       \sum_{\rm starts} C^2
       \le 2^{18}\cdot4
            \sum_{\substack{u\le X\\u=-1\bmod D_0}}d_8(u).   \tag{4}
\]
Indeed \(u=2y^2-x^2\) has the required progression.
There are at most four generators of any one ideal
in the height window with the required embedding signs.
The squared multiplicity is at most the square of the
ideal divisor count, bounded by the fourfold ideal
divisor function. Grouping by absolute norm gives
at most the ordinary eightfold divisor function \(d_8\),
since there are at most two prime ideals at each
rational prime. Keeping the progression in (4)
is important for the estimate.

For each \(u\) there is a divisor \(a\le u^{83/125}\)
with
\[
                        d_8(u)\le23d_{23}(a).               \tag{5}
\]
Order the prime copies \(p^l\), \(1\le l\le v_p(u)\),
by decreasing \(\log((l+7)/l)/\log p\). Each copy
costs \(\log p\) and has gain \(\log((l+7)/l)\).
Taking the largest ratios up to cost \((83/125)\log u\)
with the last copy fractional gives at least \(83/125\)
of the total gain, by the decreasing weighted averages.
Dropping that fraction costs at most \(\log8\).
Copies from a prime occur in their natural order, so
the retained product \(a\) has
\(d_8(u)\le(8d_8(a))^{125/83}\).
Now \(8^{125/83}<23\), since
\(23(1+17/512)^{41}>64\) already from the first
three binomial terms. Convexity on \([0,1]\) gives
\((1+7/l)^{125/83}\le1+22/l\). Multiplying over
the retained copies proves (5), including repeated
prime factors.

Here \(X^{83/125}<X/D_0\), and every \(a\) is odd.
By CRT the number of terms in the progression
divisible by \(a\) is at most \(2X/(aD_0)\). Thus
\[
 \begin{aligned}
  \sum_{\substack{u\le X\\u=-1\bmod D_0}}d_8(u)
  &\le\frac{46X}{D_0}
     \sum_{\substack{a\le X^{83/125}\\a\ {\rm odd}}}
                  \frac{d_{23}(a)}a\\
  &\le\frac{46X}{D_0}(1+\tfrac12\log X)^{23}
    <2^{2K-d_0+628}.
 \end{aligned}
\]
The second line expands the 23 ordered factors
and uses the odd harmonic sum, bounded here by
\(2^{27}\). This proves
\(\sum C^2<2^{2K-d_0+648}\). The number of joint
starts exceeds \(2^{2K-d_0-23}\), so
\(\mathbb E C^2<2^{671}\). Together with the
[integer mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
\(\mathbb E C>2^{16}\), Cauchy gives
\(\Pr(C>0)>2^{-639}\). Hence
\(\sum_y B(y)>2^{2K-d_0-662}\).
There are fewer than \(T\) heights, giving (3).
Heights with \(B(y)\le2^{K-d_0-663}\) contribute
at most half the last lower bound. Each remaining
height has at most \(T'/(D_0\cdot65536)<2^{K-d_0-16}\)
root addresses, proving the count of heights.

This excludes a small fixed linear basis that
can be reused pointwise over all starts at these
heights. It makes no claim that a uniformly sampled
height typically attains (3). In particular the
explicit endpoint construction is allowed to
change its weights when \(x_0\) changes.

## Cost and scope

The joint contraction (2) avoids enumerating either
frequency in (1) per address character. It recovers
the address Fourier transform of the same signed
packet. A termwise implementation of the one-sided
predicate already has more than \(2^{K-453}\)
represented input heights with a represented partner
by the [paired shell bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md).
A scan even at one operation per such height and
\(10^{15}\) operations per second takes over
\(2^{166490143}\) seconds, before the lift arithmetic.
Finding a representation of the accepted endpoint
series that can be evaluated implicitly is still
required. The [call allowance](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
is 38,646–43,595 seconds per scalar including inputs,
checks and recovery. This note gives no change to
the modeled discovery odds.
