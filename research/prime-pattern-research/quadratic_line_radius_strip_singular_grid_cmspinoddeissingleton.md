# A single actual tuple per low prefix on almost every grid

## Statement · 2026-12-19

Use the [banded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
and the [two-root precision](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md).
Write
\[
 \begin{gathered}
 K=166490646,\quad d=111490646,\quad T=2^K,\quad D=2^d,\\
 l=49966882,\quad m=2^l,\quad P=8295500,\quad L=2^P,\\
 q=2^s,\quad B=2^b,\qquad s+b\le24 .
 \end{gathered}
\]
For the single-height version put \(B=1\). Count oriented
integral tuples before the twelvefold quotient. Each
tuple lies on exactly one grid, by the height partition
and Euclidean division of its signed coordinate.

With probability above \(1-2^{-339}\) over up to 4,096
grids, **every** residue \(r=\gamma\bmod m\) on every
one of these grids contains at most one actual tuple.
The test still has to check both algebraic roots whenever
it returns two. This is a statement about the joint input
law. It does not make any individual pair of distinct
answers impossible.

There is also a uniform estimate before sampling the high
digits. Fix \(y_0\bmod m^2\) and one good feasible \(r\)
as defined below. The fraction of high completions having
any tuple in this residue is
\[
             \frac{10\pi^2}{9}\frac{qB}{m^2}
                    (1+\rho),\qquad |\rho|<2^{-439999}.      \tag{1}
\]
Here \(\pi\) is the circle constant. The estimates require
neither a prime-count conjecture nor an independence
assumption on the slots.

## One ordered collision for each displacement

The low pair \((r,y_0\bmod m^2)\) fixes the tangent basis
and affine origin \(w\). Use the deterministic low-data
choices in the [column proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
All grid positions have the same relative target modulo
\(m^2\). In particular the low signed root depends only
on the low center. A pair is good if the three low
exclusions of the [rotation appendix](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotation.md)
are absent, the column size bounds hold, and no nonzero
zero-index homogeneous row has physical length at most
\(2^{70}L^2\). The [zero-index estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
bounds the probability of any actual tuple from the
first exclusions by \(2^{-340}\) over 4,096 grids,
and from the remaining short-row event by \(2^{-5703}\).
These two debits are charged only once.

For a tuple write \(X=(z,t,z^2,zt,t^2)\) in the two real
quadratic directions, so
\(\gamma=w+(m/b_0)(uz+vt)\) with \(b_0=[u,v]/m\ne0\).
The physical weights on the first two real entries are
\(L\) and on the others one. Thus \(\|X\|_{\rm phys}\le
\sqrt{10}L^2\). Suppose two distinct tuples with the
same low pair occur on a grid. Subtract their equations
in a fixed order. The five real entries
\[
        \Delta X=(\Delta z,\Delta t,\Delta p,\Delta h,\Delta f)
\]
map to a fixed multiple of
\(4B\Delta i+3q\sqrt2\,\Delta j\), with
\(\Delta i,\Delta j\) the signed position changes.
The high right-hand side cancels. This holds even if
another grid with different high words is used for a
second collision.

For the same low pair and the same displacement, subtract
two such differences. The result has zero indices and
length at most \(4\sqrt{10}L^2\). On a good pair it
vanishes. Displacement zero itself is impossible for
distinct tuples, by applying the same test to one
difference.

The common \(\Delta X\) recovers both ordered endpoints.
At least one linear entry moves. If \(\Delta z\ne0\),
then
\[
       z'+z=\Delta p/\Delta z,\qquad z'-z=\Delta z,
       \qquad t=(\Delta h-z'\Delta t)/\Delta z .
\]
Obtain \(t'=t+\Delta t\). If \(z\) is fixed, use
\(\Delta f/\Delta t\) and exchange the two coordinates.
This is exact field arithmetic. The two resulting tuples
fix their unique grid. Thus for a fixed good low pair
each nonzero displacement occurs in **at most one
ordered pair across all grids**.

In fact all collisions for the same good low pair have
the same midpoint. The cross multiplication in the
[joint test](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
applies to the two differences even on different grids.
It makes their five entries proportional over the field.
If \(z\) moves, both \(\Delta p/\Delta z\) and
\(\Delta t/\Delta z\) are invariant. The identity
\(2\Delta h=(z+z')\Delta t+(t+t')\Delta z\) fixes the
other midpoint coordinate. The other case follows by
exchanging \(z,t\).

Since \(-2q\le i<2q,\ 0\le j<B\), there are fewer
than \(16qB\) displacements. The low law has
\(3m^4/4\) pairs, and there are \(T^2/(4DqB)\)
equiprobable grids. The collision probability on good
pairs across 4,096 grids is below
\[
 \frac{4096\,(3m^4/4)\,16qB}{T^2/(4DqB)}
    < 2^{4l-2K+d+2(s+b)+18}
    \le 2^{-21623052}.
\]
Adding the two earlier debits proves the claim.

## Counting exactly one prefix before exposing the high words

Fix a good low pair. The entire affine lattice of tuples
meeting the two low equations is
\(\gamma=w+m\sum_{i=1}^4 a_i b_i\), where the \(b_i\)
are the reduced tangent basis of determinant \(m^2\).
The map from real \(a\)-space has Jacobian \(m^6\).
It remains to impose

* the height annulus \(T/4\le y(\gamma)<T\),
* \(3\nmid y(\gamma)\),
* \(H(\gamma)=2y(\gamma)^2-x(\gamma)^2=D-1\bmod 2D\).

These conditions suffice. The fixed signed root modulo
four and the absolute norm select the required root
modulo \(D\). The [whole-shell coordinate identities](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
give the selector at three and positivity. Each surviving
point contributes to one of the high completions.

### One absolute-norm character and the class at three

Put \(M=D/m^2=2^{11556882}\) and
\(S=2^{P-820-440100}=2^{7854580}\).
Write \(a=c+3n\) with \(c\bmod3\) a four-vector.
Since \(m^6\) is prime to three, the \(81\) choices of
\(c\) run through all residues of \(\gamma\bmod3\).
Exactly 72 pass the selector. Indeed the two Eisenstein
norms reduce to squares of the two coefficient sums,
and both sums vanish in exactly nine classes.

For each passing class tile \(n\)-space by half-open
cubes of side \(S\) with integer corners. On every cube
the [single-character completion estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.md)
gives \(S^4/M\) solutions to the remaining absolute-norm
condition with relative error at most
\[
   2^{75+2(d-2l)-3\log_2 S}=2^{-449901}.
\]
To see that the estimate applies unchanged, replace its
polynomial \(\Phi(a)\) by \(\Phi(c+3n)\).
At every dyadic conductor the scaling by three is
invertible. The polar form scales by nine and has
the same radical. On its two designated radical
directions the linear terms scale by three, since the
translation contributes a polar pairing which vanishes
on those directions. The same odd derivative and
dual-frequency constraints therefore apply. The power
of two \(S\) may be chosen freely in that proof.

### Boundary and normalization

In each class the real image of a cube has volume
\(3^4m^6S^4\). Its diameter in the norm \(\sqrt y\),
divided by \(\sqrt T\), is at most
\[
      \frac{12\sqrt6\,mS\,2^{307}\sqrt m}{\sqrt T}
                     <2^{-440108}.
\]
Here \(\sqrt y\le\sqrt6\|\gamma\|_\infty\) and
\(\sqrt T=m^{3/2}2^{P-500}\). The annulus has real
volume \(5\pi^2 T^2/8\). For example the volume inside
radius \(a\sqrt T\) is \(2\pi^2 a^4 T^2/3\), by the
determinants of the two binary forms. Sandwich the
interior and intersecting cubes by the two boundary
radii \(1/2,1\) shifted inward or outward by the
diameter bound. Expanding the fourth powers gives
relative error at most 32 times that bound.

Sum over the 72 classes. The total number \(U\) of
oriented tuples in this one prefix on all compatible
grids is consequently
\[
 \begin{aligned}
 U&=\frac{72}{81}\frac{5\pi^2 T^2}{8m^6 M}(1+\xi)\\
  &=\frac{5\pi^2}{9}\,2^{2K-d-4l}(1+\xi),
             \qquad |\xi|<2^{-440000}.
 \end{aligned}                                                   \tag{2}
\]
The exponent \(2K-d-4l\) is 21,623,118. This is a
count of tuples at fixed \(r\), with no division by
twelve. The twelve orientations have different low
residues on the coupled law.

If a grid contains \(n\) of these tuples, replacing
\(n\) by its occupancy indicator loses at most
\(n(n-1)/2\). The displacement argument bounds the
sum of this loss by \(8qB\) across all grids. Every
even \(y_0\bmod m^2\) has exactly
\[
          H_y=\frac{T^2}{2DqB m^2}
             =2^{121556881-s-b}
\]
high completions, because the band contains whole
periods modulo \(3m^2\), and the signed start has
\(T/(qD)\) choices. Dividing (2) with this occupancy
correction by \(H_y\) proves (1). Summing the leading
term over \(3m^2/2\) prefixes gives \(5\pi^2qB/3\),
the whole-grid tuple mean before the twelvefold
quotient.

## Information in a confirmed prefix query

Suppose the public input is \(y_0\bmod m^2\), and a
query names one low tuple and returns actual hits on
the requested grid or an empty answer. Allow \(a\)
additional bits of advice about the high words and
\(J\) adaptive queries per grid. For a fixed random
seed, public input and advice value follow the all-empty
path. Any first hit on that path belongs to the union
of the corresponding occupied sets. Summing over the
advice values and \(n\le4096\) draws therefore bounds
the probability of obtaining a hit by
\[
          nJ 2^a\frac{10\pi^2qB}{9m^2}
                   (1+2^{-439999})+2^{-339}.
\]
The final debit covers any tuple in an excluded pair.
One may condition on other independent draws in the
argument. If the entire center \(y_0\) is public, each
fixed low pair has fewer than \(2^{21623121}\) tuples
by (2) even before fixing the remaining center bits.
There are \(2^{55000000-s}\) equiprobable starts for
each full center, so one may replace the per-prefix
factor by \(2^{-33376879+s}\) in that model.

These bounds apply to queries whose only negative reply
is empty and whose success requires an actual hit.
An aggregate parity calculation or a richer query
returning information about missed branches needs
its own analysis. No acquisition-price or primality
enrichment estimate follows. The counts use paper
inequalities only. A second paper review checked the
ordered displacement argument and the counting and
normalization at fixed low center. The [two-character
extension](quadratic_line_radius_strip_singular_grid_cmspinoddeishighwords.md) treats finer public data.
