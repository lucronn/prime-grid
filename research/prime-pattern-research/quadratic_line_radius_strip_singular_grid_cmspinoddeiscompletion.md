# Completing the absolute norm on a whole box of lifts

## Protocol · 2026-12-19

Return to the [one-trace argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
Test whether at \(c=2920430,\ l=K/3-c\) the
remaining absolute norm condition is nearly uniform
on any small cube of tangent coefficients. Use two
independent directions on which the quadratic part
vanishes, one with odd derivative. In the completed
Fourier sums one determines the odd multiplier and
one removes a dual coordinate. Check all conductors,
the factor at two and the full population of boxes.
Compare the transferred error to the bound for
arbitrary low pairs. Require the certified loss on
4,096 full [grids](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
to be less than \(2^{-339}\). Check the larger
gap 2,920,450 and the doubled-gap comparison.

On two fresh signed inputs at \(l=5,8\), seed 33104,
compare every normalized increment modulo 4 and 8 with
the proposed quadratic and linear terms. Compute the
polar radical by enumeration. Check every admissible
dual shift and odd multiplier and sample incompatible
ones by exact cyclotomic histograms. Test the claim
that full periods kill the nonconstant output
characters, including interval translations. Check
scaled joint recovery on fresh sign-balanced inputs
at \(K=768,1152\), seed 33105, at both \((s,b)=(14,3)\)
and \((17,5)\). Reject the arithmetic on any discrepancy.
All large numbers in the proof are exponents. Keep
local replay to one low-priority core.

## Result

The eleven-column and twelve-column tests at
\[
 K=166490646,\quad d=111490646,\quad
 c=2920430,\quad l=K/3-c=52576452,\quad
 P=3c/2+500=4381145
\]
miss an actual lift through failure to certify with
probability below \(2^{-339}\) over 4,096 random grids.
This is an unconditional bound for the specified draw,
including all signs and bands with \(s+b\le24\).
On a random grid and uniform feasible prefix the same
upper holds for failure of the certificate. The
improvement of 101,430 bits per coordinate reduces the
number of prefixes by a factor \(2^{202860}\). There
are still \(3\cdot2^{105152904}/2\) before symmetry.

The new ingredient is a direct estimate for every
dyadic cube of coefficients. It also transfers a bound
for **any** set of good low pairs to an upper on
actual representation counts, including at the
doubled gap. The transfer itself needs no prescribed
trace or hypothesis on primes.

## Which norm bits remain?

Put \(T=2^K,\ m=2^l\). Fix the low pair
\((r,y\bmod m^2)\) and the same affine representative
\(w\) and reduced basis \(b_1,\ldots,b_4\) of
\(\Lambda=\{\eta:B(r,\eta)=0\bmod m\}\) as in the
[high equations](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md). In particular
\(w\equiv r\bmod m,\ B(z,v)=z\bar v+v\bar z\).
Write \(\eta=\sum a_i b_i,\ \gamma=w+m\eta\).
The absolute norm is \(H(z)=2y(z)^2-x(z)^2\)
and \(g=\nabla H/2\). Put
\[
 M=2^{d-2l},\qquad S=2^{P-820},\qquad
 \Phi(a)=\frac{H(\gamma)-H(w)}{2m^2}.
\]
The polynomial is integral by tangency, as in the
[odd derivative calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
Each actual tuple obeys one fixed \(\Phi(a)=v\bmod M\)
since \(H(\gamma)=2^d-1\bmod 2^{d+1}\). For \(M\mid m\)
and \(l\ge2\), expansion gives
\[
 \Phi(a)=g(w)\cdot\eta/m+2y(w)y(\eta)-x(w)x(\eta)
                                                   \pmod M .
\]
Indeed the remaining term is a multiple of \(m^2/2\).

Write \(\pi=\sqrt2,\ \delta=\sqrt{-3}\). Reduction
modulo \(m\) identifies \(\Lambda/m\mathcal O_E\)
with \(R/mR\) via \(\eta=\delta r(A+\pi B)\), where
\(E=\mathbb Q(\pi,\delta)\) and \(R=\mathbb Z[\pi]\).
This uses the relative trace kernel and the fact that
\(r\) is a unit at two. The relative norm of \(\eta\)
therefore gives
\[
 x(\eta)+\pi y(\eta)
 =3(x(r)+\pi y(r))(A+\pi B)^2 \pmod m .
\]
Consequently the quadratic part modulo \(M\) is
\(3H(r)(A^2+2B^2)=-3(A^2+2B^2)\).
The map from the four coefficients onto \(A,B\) is
linear and onto modulo every divisor \(N\) of \(M\).

Two independent directions have zero quadratic part
and zero polar pairing with every vector. Take
the coefficient vectors of \(m e_j\) in the reduced
basis. They span a plane modulo two, since the quotient
\(\Lambda/m\mathcal O_E\) has invariant factors \(m,m\)
in its nontrivial part. On these directions the linear
term is \(g_j(w)\). It is odd for at least one \(j\),
by the independent gradients of \(x,y\) and odd \(x(w)\).
Take this direction \(u\) and another \(v_0\) independent
of it modulo two. Write \(\lambda\) for the linear term.
For every \(N=2^j\mid M,\ j>0\), the vector
\(v_1=\lambda(u)v_0-\lambda(v_0)u\) has an odd coordinate
and \(\lambda(v_1)=0\).

## A uniform estimate on an interval product

For any translate \(I\) of \([0,S)^4\) in the integer
coefficient lattice and any residue \(v\),
\[
 \left|\#\{a\in I:\Phi(a)=v\bmod M\}-\frac{S^4}{M}\right|
                   \le 4 S M(2+\log M)^3.                    \tag{1}
\]
Here \(\log\) denotes the natural logarithm.
To prove this, expand the indicator in additive
characters and group the nonconstant terms by exact
conductor \(N=2^j\) and odd numerator \(h\bmod N\).
When \(N\le S\), each interval consists of full
periods. Translation by \(u\) kills the sum exactly.

For \(N>S\), complete all four intervals modulo \(N\).
The complete sum at dual frequency \(\xi\) is
\[
 C(h,\xi)=\sum_{a\bmod N}
                 e^{2\pi\mathrm i (h\Phi(a)-\xi\cdot a)/N}.
\]
Its squared magnitude is at most \(8N^6\). Indeed
differencing in the sum forces the displacement into
the polar radical, of size at most \(8N^2\) by the
two diagonal entries \(-6,-12\) and the onto map.
Each surviving inner sum is at most \(N^4\).
Translation by \(u,v_1\) further requires
\[
     h\lambda(u)=\xi\cdot u,\qquad
     \xi\cdot v_1=0\pmod N.
\]
Thus each frequency allows at most one multiplier,
and three of its coordinates determine the fourth.

For an interval of length \(S<N\) the absolute
Fourier coefficients have maximum \(S\) and sum at
most \(N(2+\log N)\), by pairing the frequencies
\(\pm k\) and using the upper \(N/(2k)\) for
\(1\le k\le N/2\). The sum of products for the
compatible frequencies and multipliers is at most
\(S N^3(2+\log N)^3\). Include \(1/N^4\) from completion
and \(1/M\) from the indicator. Summing the resulting
\(\sqrt8 S N^2(2+\log M)^3/M\) uses
\(\sum N^2<4M^2/3\), proving (1).
The relative error is below
\[
                 2^{75+2(d-2l)-3(P-820)}
\]
at the widths below since \(2+\log M<2^{24}\).
It is below \(2^{-465416}\) at the new gap, below
\(2^{-1824201}\) at 5,638,000 and below \(2^{-1770201}\)
at the later [two-root gap](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
of 5,530,000. In all three cases use
the simple upper \(2 S^4/M\) per cube.

## Count boxes instead of charging one large fiber

Let \(R_0=\sqrt T/m=2^{P-500}\sqrt m\).
Use the checked bounds \(\|b_i\|_\infty\le2^{307}\sqrt m\),
\(\|w\|_\infty\le2^{307}m^{3/2}\). Partition coefficient
space into disjoint cubes of side \(S\). If a cube
contains any actual tuple then **every** point of
that cube satisfies
\[
 \|\gamma\|_\infty<2\sqrt T,\qquad
 \|\eta\|_\infty<3R_0 .
\]
Indeed the actual tuple has Euclidean norm less than
\(\sqrt{2T}\), and the change of \(\eta\) within
a cube is at most \(4S\,2^{307}\sqrt m=2^{-11}R_0\).
All these points obey the original relative conditions
modulo \(m^2\) and \(H(\gamma)=-1\bmod m^2\).
The two linear entries from the alternating determinants
are bounded by \(8\cdot3R_0\,2^{307}\sqrt m/m<2^{P-1}\).
They are valid auxiliary points for the translated
trace of a failed kernel certificate.

### General transfer, including the doubled gap

The number of coefficient points in all occupied
cubes for one good pair is at most
\((8R_0)^4/m^2=2^{4(P-497)}\). To see this, translate
the half-open fundamental parallelepiped of \(\Lambda\)
to every such \(\eta\). The translates have disjoint
interiors, volume \(m^2\) each, and all fit in the
sup ball of radius \(4R_0\). By (1), at most
\(2^{4(P-497)+1}/M\) actual tuples belong to the pair.

The number of equiprobable low pairs is \(3m^4/4\).
Each actual tuple specifies exactly one grid, of
which there are \(2^{2K-d-s-b-2}\). For any event of
uniform low-pair probability \(\rho\) satisfying the
geometric bounds, the probability of even one actual
tuple there in 4,096 grids is therefore below
\[
 \rho\, 2^{4l+4(P-497)+1-(d-2l)-(2K-d-24-2)+12}
                   = 2^{51}\rho                              \tag{2}
\]
for \(\rho>0\), and zero for \(\rho=0\). This also works
for the single-height draw by taking \(b=0\). It
does not require independence of the tuples.

### Direct charge to the failed trace specifications

At \(c=2920430\) the two exceptional tangent events
of the [column proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
have complete low fractions below \(2^{-383},2^{-1383}\).
Use \(J=2P+1500=8763790,\ t=l-J=43812662\).
In the [unique-trace argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md)
the difference radius exponent \(V_0=K/2-l+2<t-5\),
and \(17+4V_0-3t=-8762477\). Thus the third exceptional
fraction is at most \(2^{-8762477}\). Add the
[low mass error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md) once
for this union, then multiply by \(17qB\) and 4,096
to obtain a total below \(2^{-340}\).

Outside these events the [grid trace identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
gives fewer than \(2^{16P+300}\) specifications per
\(r\) for all points in the occupied cubes of failed
pairs. The certificate depends only on the low pair.
Choose one offending homogeneous row for each failed
pair. The uniqueness argument applies across all
such cubes, even across different pairs at a fixed
\(r\), since a point determines its own low center.
There are fewer than \(2^{3l+16P+300}\) coefficient
points in the union. Applying (1) on each entire
cube and dividing by the number of grids gives
\[
 3l+16P+301-(d-2l)-(2K-d-24-2)+12
       =19c-K/3+8339=-373
\]
as the base-two exponent on the additional probability.
This proves the aggregate upper below \(2^{-339}\).

For the uniform low-pair probability, count auxiliary
points for every failed pair, occupied or otherwise.
There are at least \(2^{4P-2008}\) choices in
\(\|\eta\|_\infty\le R_0/4\). Indeed the fundamental
cells covering the box of radius \(R_0/8\) have their
base points in the larger box, and the smaller volume
divided by \(m^2\) is \(2^{4P-2008}\). All qualify for
the same uniqueness argument. The fraction outside
the three exceptional events is below
\(2^{12P+2309-l}=2^{-403}\). At gap 2,920,450 the
two exponents for uniform pairs and actual tuples
are \(-23,+7\). The latter no longer gives a useful
bound. At gap 5,638,000 only the general transfer
(2) is used, since trace uniqueness is unproved there.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.py
~~~

The [exact controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.py)
evaluated 8,704 points. For each of the two low
widths the polar radical sizes were 128 and 512.
At modulus four the 32 compatible shifts had 28
zero sums and four squared magnitudes 32,768. At
eight the 256 shifts had 224 zeros and 32 squared
magnitudes 2,097,152. All 48 additional incompatible
characters vanished. Complete output histograms
were flat, and the two translations had the predicted
constant differences. At \((K,d,l)=(768,514,242)\)
and \((1152,772,364)\) the joint grid test recovered
and certified all eight plants and certified all
eight altered addresses and eight changed phases
empty. Two independent paper checks confirmed the
radical splitting and the completed sum estimate.
These finite checks test the identities and certificate,
without measuring the production recovery rate.

The first run stopped at an overly narrow assertion
on the exponent of the doubled-gap conductor. The
replay uses the stated \(2^{24}\) allowance, including
the logarithmic factor. The first run, replay and
later scalar check at 5,530,000 used **1.11 M4 CPU
seconds**, 1.21 summed wall, peak RSS 49,594,368 bytes.
A further paper check confirmed the whole-cube charge,
fundamental cell counts, 51-bit transfer and exponents.
