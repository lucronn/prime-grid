# Moving the clipped read to an affine line

## Question and controls · 2026-12-19

Can the [six-interval read](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md)
be transported to a line on which different heights
share the same unit orbit? A useful version would
retain all clipped child reads and either identify
positions or reduce the first degree by a large
factor. Check the actual four-variable weights,
including the holes at three. For a general affine
straightening, allow a constant positive change of
norm scale and require integral outputs. Reject an
identity on a single failed slot. The calculations
below are on paper.

## Exact moving line with the same probability law

For the oriented product put
\[
 L(u,v)=u^2+v^2,\qquad W(u,v)=v^2+2uv-u^2,\qquad
 2y=L(u,v)+3L(c,w),\quad 2x=W(u,v)-3W(c,w).
\]
The orientation uses \(u,c=1\bmod4\), with \(v,w\)
even. Apply the involution
\[
 (u,v,c,w)\longmapsto (u,2u-v,c+2w,-w).
\]
It preserves these four residue conditions. On
the first factor the new \((L,W)\) pair is
\((3L-2W,4L-3W)\). On the other factor it is
\((3L+2W,-4L-3W)\). Consequently
\[
              x'=4y-3x,\qquad y'=3y-2x,                    \tag{1}
\]
also an involution. It preserves \(N=2y^2-x^2\),
the positive cone and **every integer multiplicity**
in the [oriented series](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
At \(x=0\bmod3\) the image has \(y'=0\bmod3\).
The raw bijection proves equality at these holes
without applying the usual formula outside its
stated input range.

Starting with \(x=x_0+iR'\), the output is a line
with step \((-3R',-2R')\) and
\[
                 3y'-2x'=y,\qquad 4y'-3x'=x_0+iR'.
\]
Retain the same integer indices for every queried
subarray. This preserves all strict boundaries,
all six possible intervals, and the rank ordering
in the parameter \(i\). The inverse gives the
same prime, hence the same proof and replay.
For the root and every descendant one could use
the first exponent \(3y'-2x'\) and second exponent
\(4y'-3x'\) in the raw product. The involution
shows that this returns the original coefficient,
including the original first degree. Generating
a distinct transformed height for each position
would add work.

The pushforward of the registered \(q=236000\)
law therefore inherits its conditional .5006477800
lower for 113 draws plus 18 possible extraction
queries. Its reads still lack an evaluator within
the 119,182–134,446 T4 seconds per call, allowing
the same 75 reserve days, two setup hours and
86.06894–109.21294 T4-days for proof and replay.
At fixed original height, different positions
in (1) have different transformed heights.
Expanding an ordinary series at all these heights
would lose the single shared first exponent.

## No unit folding inside a compact moving line

This obstruction allows any affine slope, including
one chosen after seeing the addressed row. Put
\(\pi=\sqrt2,\ \xi=x+y\pi,\ U=3+2\pi\), and
\(U^j=A_j+B_j\pi\). Consider physical points with
\(x=1\bmod4,\ y>0\) even, \(N>0\) and
\(y<2^{K+3}\), \(K=166490646\).
This includes (1) since \(3+2\sqrt2<8\).

**Claim.** Two such points with heights agreeing
modulo \(2^{29}\) that generate the same or
conjugate principal ideal coincide.

For the same ideal, positivity and equal norm
give \(\xi'=U^j\xi\). If \(j\ne0\), the
[dyadic unit valuation](quadratic_line_radius_strip_singular_grid_cmspinoddunit.md)
gives \(v_2(y'-y)=1+v_2(j)\). Indeed \(v_2(B_j)\)
equals this by doubling, and \(A_j-1\) has at
least the same valuation, so the term in \(y\)
has larger valuation. But
\[
 (2\sqrt2\,2^{K+3})^{-1}<\xi,\xi'<2\sqrt2\,2^{K+3}
\]
in the first embedding, by \(N\ge1\). Therefore
\(|j|\log U <(2K+9)\log2\), forcing
\(|j|<2^{28}\). The valuation would require
\(2^{28}\mid j\), a contradiction.

For the conjugate ideal the sign must be
\(\xi'=-U^j\bar\xi\). Now
\(x'=-A_jx+2B_jy\), so \(A_j=-1\bmod4\)
by orientation. This forces odd \(j\), since
\(A_j=3^j\bmod4\). Then
\(y'-y=(A_j-1)y-B_jx=2\bmod4\), again impossible.

In particular the conclusion holds on any subset
of a lattice where both outputs advance by
multiples of \(R'\), even with unrelated changes
to height and address. In fact such a large
common step follows already from a compact
affine sampling law. Let
\[
 x_i=x_*+bi,\qquad y_i=y_*+ci,
 \qquad N_i=2y_i^2-x_i^2=N_*+Li+Si^2,
 \qquad S=2c^2-b^2
\]
with integral parameters and nonzero direction.
Suppose three distinct indices of span at most
\(2^w\) obey \(N_i=D-1\bmod2D\),
\(D=2^{111490646}\), writing \(d=\log_2 D\).
For each pair \(i,j\) among those three,
\[
       L+S(i+j)=0\bmod 2^{d+1-w}.
\]
Subtract the congruences for two partners of
one index. Thus \(v_2(S)\ge d+1-2w\). The
two summands in \(S\) have opposite valuation
parity when nonzero. It follows that
\[
      2^{55745323-w}\mid c,\qquad
      2^{55745324-w}\mid b
\]
when the displayed exponents are nonnegative.
Consequently a run with \(w\le55745294\)
cannot contain a nontrivial unit alias between
any of its physical points. This includes
nonconsecutive indices, a mask with real gaps,
and all short affine lines with at least three
admissible indices. It imposes no hypothesis on
the factorization of their norms.

In particular distinct prime labels along the
run are distinct integers, since a prime norm
has only one conjugate pair of ideals. Yet
different ideals for a composite may have the
same rational norm. The claim concerns actual
unit and conjugation identifications.

## Minimum scale of an affine straightening

Now write the line with a **primitive** direction
\(\beta=b+c\pi\), taking stride multiples into
the parameter. Put \(\Delta=b^2-2c^2\).
Consider a second affine parameterization that
takes integer values at the selected indices and
multiplies all \(N\)'s by a fixed positive constant
\(m\). Assume at least three distinct input points
and two coprime input norms. This includes any
scheme that works on two distinct prime values.
Assume the line does not pass through the origin.
An integral line through the origin is a sequence
of integer multiples of a primitive vector and
gives at most one prime in the forward cone.

These affine parameterizations extend to a rational
linear map of the entire plane. Indeed the input
origin of the parameterization and its direction
are independent. The corresponding output pair
defines a rational map on this basis. Equality
of the two norm polynomials at three parameters
gives equality of all three coefficients, so
the map scales the full quadratic form by \(m\).
It is multiplication by some \(\gamma\in
\mathbb Q(\pi)\), possibly after conjugation.
To see this, divide by the image of 1. The map
then fixes 1, preserves the norm and must send
its orthogonal complement generator \(\pi\) to
\(\pm\pi\).

Write \(\gamma=(a+h\pi)/e\) in lowest terms,
\(e>0\). If \(\gamma\xi\) is integral then so
is \(\gamma\xi\bar\xi\), hence \(e\mid N\).
The same holds in the conjugated case. The two
coprime norms force \(e=1\). For a horizontal
output the direction \(\gamma\beta\) or
\(\gamma\bar\beta\) is rational. By primitivity
this requires \(\gamma=k\bar\beta\) or
\(\gamma=k\beta\) with \(k\) a nonzero integer.
Thus
\[
            m=k^2\Delta,\qquad |\Delta x'|=|k\Delta|
                  \quad\text{per primitive step}.
\]
In particular \(\Delta>0\) is necessary and
the minimum norm scale is \(\Delta\). At
\(m=1\) this allows precisely unit changes
and reflection. Every horizontal output has
\(y'\ge\sqrt{mN/2}\), and all retained
production norms exceed \(2^{2K-132}\).
So even an arbitrary affine line cannot move
a qualifying position below first height
\(2^{K-67}\) by this method.

## A sharp nonunit example

For \(\Delta>0,\ b>0\), use
\[
 X=bx-2cy,\qquad Y=by-cx .
\]
This is multiplication by \(\bar\beta\);
\(Y\) is constant on the line, and the
address increment is \(\Delta\) per primitive
step. Suppose \(b\) odd, \(c\) even,
\(\Delta=1\bmod3\), and the input is active
with \(\gcd(N,\Delta)=1\). If necessary flip
\(X\) for the required residue modulo four.
Here \(Y\) is even and positive. Exactly one of
\(b,c\) is nonzero modulo three, so both active
coordinates stay nonzero modulo three.

The [ideal formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
then gives an exact integer multiplier on the
oriented multiplicity,
\[
 \frac12\sum_{J\mid(\xi\bar\beta)}\chi_{-3}(\mathrm nJ)
 =
 \left(\prod_{p^\nu\parallel\Delta}
     \sum_{k=0}^{\nu}\chi_{-3}(p)^k\right)
 \frac12\sum_{J\mid(\xi)}\chi_{-3}(\mathrm nJ).
\]
Flipping the first output coordinate conjugates
the ideal and does not affect the sum. Every
prime dividing \(\Delta\) splits and contributes
only one prime ideal, since primitivity excludes
an inert divisor and both split components at
once. Coprimality separates the two divisor sums.
The multiplier is odd precisely when \(\Delta\)
is a square.

For \(b=19,c=6\) the scale is \(17^2\) and the
multiplier is \(1-1+1=1\). For example
\((x,y)=(5,112),(157,160)\) at primitive
parameters zero and eight map to oriented
\((X,Y)=(1249,2098),(-1063,2098)\).
Both input norms 25,063 and 26,551 are
coprime to 17. As a negative control \(b=3,c=1\)
would already fail the even-height condition.
For an active control take \(b=9,c=2\), giving
\(\Delta=73\), and input \((1,2)\) of norm
seven. The address and height become \((1,16)\)
with norm 511 and integer multiplier two.
A parity read after this transformation loses
the original mark.

These formulas give exact moving-line identities
at a known cost in degree and scale. They do not
rule out a nonlinear coefficient algorithm acting
jointly on all the different ideals. A useful
next test would use a recurrence mixing several
lines with different norm polynomials and prove
that the surviving boundary terms still respect
the required height and both signed slot cuts.

## A different law on the fixed lines of the reflection

The preceding equivalence transports the original
rows intact. A constructive alternative instead uses
the lines fixed by (1). On them the **height is diagonal
and the other equation is purely bilinear**. A companion
chart covers the opposite height residue. This changes
the draw law. The following argument recovers the
131-call upper on the request count, with different
individual coefficients.

### Coordinates

For \(h\) odd positive, \(t\) odd and
\(N=h^2-2t^2>0\), use
\[
\begin{array}{c|c|c}
 h\bmod8 & (h,t) & (x,y)\\\hline
 7 &(2y-x,x-y)&(h+2t,h+t)\\
 1 &(2y+x,x+y)&(2t-h,h-t).
\end{array}
\]
Both maps are unimodular. In each case \(x=1\bmod4\),
\(y>0\) even and \(N=2y^2-x^2\).
Direct substitution in the raw product gives
\[
 \boxed{2h=b^2+2a^2+3g^2+6f^2,\qquad t=ab+3fg.}            \tag{2}
\]
For the first chart put
\((a,b,g,f)=(u,v-u,c+w,-w)\).
Here \(a=1\bmod4,\ b,g\) are odd, \(f\) is even
and \(g+f=1\bmod4\). For the second put
\((a,b,g,f)=(v,u+v,c-w,c)\).
Here \(a\) is even, \(b,g\) are odd,
\(b-a=1\bmod4,\ f=1\bmod4\).
These are bijections in both directions.
In the first chart negate \(b,f\), in the
second negate \(a,g\). This preserves all
residues and \(h\), and negates \(t\).
The first negation is precisely (1).

For \(N=D-1\bmod 2D\) the full list of possible
\(h\)'s has \(h=\pm1\bmod8\), since \(t\) is odd
and \(h^2=2t^2+D-1=1\bmod16\). Conversely, for
each such \(h\),
\[
          t^2=(h^2+1-D)/2\bmod D
\]
has an odd right side equal to one modulo eight.
There are precisely two opposite root classes
modulo \(D/2\), one with \(t=1\bmod4\).
Use just this one, keeping both **real** signs.
The involution explains why adding both classes
before taking parity would yield zero.

The selector at three is \(3\nmid t\) for
\(3\mid h\), and \(3\mid t\) otherwise.
Equivalently \(N=1\bmod3\), or \(3\nmid xy\)
in the original coordinates. To avoid any
convention at \(3\mid x,y\), impose the selector
explicitly when making the index set. For each
of at most six signed pieces this costs one or
two arithmetic progressions modulo three. The
terms with \(3\mid\gcd(h,t)\)
must in particular be omitted. Nonzero height
modulo three has only one allowed class, so
a geometric mask on all three classes with no
check at the origin modulo three is unsafe in
the other case.

There is also an exact way to build this selector
into the first factor. Write the series of (2) as
\(A(U,V)B(U^3,V^3)\), with exponents
\((b^2+2a^2,ab)\) in the first factor and
\((g^2+2f^2,fg)\) in the second before scaling.
Modulo three the first two exponents satisfy
\(2h=b^2-a^2,\ t=ab\). If neither of \(a,b\)
vanishes then \(h=0,\ t\ne0\). If exactly one
vanishes then \(h\ne0,\ t=0\). The only excluded
terms are those with both \(a,b\) divisible by
three. Multiplication by \(-3\) preserves every
orientation in either first chart and gives a
bijection onto these terms. Therefore use
\[
       (A(U,V)-A(U^9,V^9))B(U^3,V^3).                 \tag{3}
\]
Now the same six contiguous geometric masks
suffice and all inactive positions have zero
integer weight. The subtraction in (3) belongs
inside the single requested coefficient. Charge
both terms if a reader evaluates them separately.

### Exact population, mask and moments

Use \(q=236000,\ R',T'=qR',\ r=2809/16384\)
from the [original schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md).
Draw joint starts on \(rT'\le h<T'\) as above.
Take \(R_h=R'/2\) for \(3\mid h\), and \(R'/4\)
for \(3\nmid h\). Choose \(0<t_0<R_h\)
in the designated root class and retain the
same wheel condition \(\gcd(h^2-2t_0^2,M)=1\).
Use slots \(t=t_0+iR_h\). All heights, including
those divisible by three, are available.

Let \(X=T'^2\). In every height slice, for
each of the two dyadic residues and each
class modulo three, lift the wheel height
by \(24M\). The admissible lengths are integral
because \(16384-2809=13575\) is divisible by
three and the dyadic margin is ample. The
number of address choices per local residue
is \(2R_h/(DM)\). Thus each of the two dyadic
height classes is equally likely. Conditional
on either of them the three classes at three
have probabilities \(1/2,1/4,1/4\), from
the corresponding stride lengths. The total is
\[
 H_{\rm tilt}=\frac{(1-r)T'}4\frac{2\delta}D
   \left(\frac{R'}6+\frac{R'}6\right)
       =\frac{(1-r)\delta X}{6Dq}=\frac{H_*}2 .
\]
This is sampling proportional to the number of
starts. Uniformly weighting the three classes
would not give this law.

For the real mask replace \(y\) by \(h\)
and \(|x|\) by \(2|t|\) in the six intervals.
Retain the original strict endpoint conventions.
Indeed \(2h^2-(2t)^2=2N\).
For a prime in the required progression take
the totally positive generators of its two
prime ideals in \(\mathbb Z[\sqrt2]\). They
have norm \(P\), using the unit of norm minus
one. Taking \(t=1\bmod4\) identifies the two
conjugate signs exactly once for each height.
The remaining absolute angles are
\(|2j+\theta|\) with no ties, since the
generators differ by powers of \(U\), and
\(t=0\) or \(|2t|=h\) is impossible. The
normalized coordinates are
\[
 z=h/T'=\sqrt{P/X}\cosh(\lambda u),\qquad
 2|t|/T'=\sqrt{2P/X}\sinh(\lambda u),
 \qquad\lambda=\log(1+\sqrt2).
\]
Thus the [angular argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
applies at \(2P/X\). It gives one copy below
\(X/2\) and another below \(X/9\), down to
\(X/2^{129}\). The credited norm length and
the start count have both been halved. The
first lower \(A\) is unchanged with the same
conservative logarithm. Since \(T'>2^{K-1}\)
the small-cofactor prime logarithm still exceeds
\((2K-452)\log 2\). The allowance for four
translates per conjugate ideal pair applies
in this chart too, and the upper endpoint
for the positive norm is now \(X\) even before
the mask. Both the large-norm main debit and
the tiny-norm length halve before division
by the population. Doubling the negligible
endpoint errors still fits the same \(f\).
For example the progression on \([X/16,X/2)\)
alone supplies more than \(2^{221490614}\)
distinct primes under the same Dirichlet GRH
estimate.

The outward cover per sign in each piece
at \(3\mid h\) has the same length in slot
units as the old one, since \(2R_h=R'\).
At \(3\nmid h\) the length bound doubles at
most, since floors and ceilings are applied
after doubling the endpoints. In the first
case at most \(\lceil2m/3\rceil\) of \(m\)
positions remain, in the second at most
\(\lceil 2m/3\rceil\) of \(2m\) remain.
Consequently **the old \(C_i\) applies
pointwise** to both. Active-rank bisection
may use the same 18-query cap. Inside a piece
each rank subarray is just one contiguous
range intersected with its one or two active
residue classes.

### The sieve discrepancy in the new coordinates

Condition on a slice and the two coordinates
modulo \(3M\). The shorter address progression
still has real length
\(2^{K-\ell-20}/3>2^{K-\ell-22}\) in these
units. The odd targets are translates in
\(h+t\sqrt2\), and two indices differ by an
integer gap smaller than \(2^{22}<65537^2\).
All the odd ideal estimates from the
[global proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
apply, including the single residual collision
bound.

The dyadic graph mod \(D\) has \(D/2\) points.
Take \(t=1+4j\) and the two choices
\(h_0=\pm\sqrt{1+D}\) over the binary integers.
Then \(h=h_0+8s\), with
\(h_0s+4s^2=j+2j^2\), so
\[
 h=h_0+8j/h_0+16(D-1)j^2/h_0^3+128R(j).
\]
Here \(R\) is an integral restricted power
series by successive substitution. For each
branch use uniform \(j\bmod Q\) at a reduced
dyadic conductor \(Q=2^k\). At odd height
frequency the mixed difference of \(h\)
is \(32uv\bmod64uv\) in dyadic divisibility.
After differencing at \(u\) with
\(v_2(u)\le k-6\), shift by
\(v=2^{k-6-v_2(u)}\) for cancellation.
At even height frequency and odd address
frequency use \(j\mapsto j+Q/8\) for
\(Q\ge8\). Hence the normalized primitive
bound is \(\sqrt{32/Q}\), including the
small conductors by triviality. The factor
two in the Fourier error costs one bit of
the global interior margin; the boundary
and denominator comparisons still suffice.
Thus the previous \(B\) and the 113-start
probability floor apply also to this law.

### Integer mass and scope

For each chart, with the slot restriction
at three imposed, the reflection doubles
the count if one forgets \(t=1\bmod4\).
The points in the extended count are
exactly the eligible original integer
tuples in this tilted real region. Indeed
\(N=D-1\bmod2D\) in the original orientation
forces even \(y\), hence \(h=\pm1\bmod8\)
with the appropriate sign chosen by the
chart. Both changes of variables have
Jacobian of absolute value one. The signed
real area per chart is half the previous
area, since the new magnitude is \(2|t|\).
Summing two charts, dividing by two for
the address orientation and by \(H_*/2\)
recovers the original volume mean.

For a conservative word bound one may ignore
the angular mask inside the tilted height range.
In the normalized raw variables of the
[volume estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
the new height \(h/T'\) is a positive quadratic
form with eigenvalues \(2\pm\sqrt2\) twice
each. Its radius is below 2 in the original
weighted Euclidean coordinates. Enlarge the
enclosing parameter box by four and decrease
the old mesh side by \(2^6\). A cube meeting
the tilted height interval changes \(h/T'\)
by less than \(2^{-23}\) by the operator norm
bound and the previous diameter estimate.
The relative annular area error is below
\(2^{-18}\). Extending the box and subdividing
adds at most 32 bits to the count of cubes,
and shortening the progression adds at most
nine bits to its log discrepancy. This fits
the earlier margin of over eleven million
bits. At three it suffices to count \(3\nmid y\)
in original coordinates, because positions
with \(3\mid x,\ 3\nmid y\) have zero integer
weight. Thus the old whole-cone mean upper
\(1.105q\) still suffices. With 113 starts
the 34-bit overflow charge is below .00172.

This gives an alternate exact shell problem
with a diagonal height and a bilinear signed
address. It retains the probability budget
only if those sums, the selector in (3) or
the explicit residue masks, and all input costs
can be met. The
congruence for the address is now the dot
product of two pairs in complementary diagonal
norms. A next test is to rotate or complete
those pairs while preserving the exact height
before summing over the address. No target
powers or search measurements were used.
