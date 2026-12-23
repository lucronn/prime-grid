# Moving points between complete odd slopes

## Protocol · 2026-12-18

On the [complete radius](quadratic_line_radius.md) the
shared multiplier fixes every slope. Test whether a change
of variables can pair positive odd points across slopes,
or isolate the survivors by a low-degree equation. Use
the same signed representatives in every control.

* Try a fixed linear outgoing direction on the sphere
  with the other coordinates free. Bound the probability
  that even one off-axis image reaches a sampled level.
  The earlier [interchange calculation](quadratic_line_interchange.md)
  used a different joint sampling law. Here require an
  exponent above 67 million for 1,024 complete batches.
* Allow the full seed and both point coordinates in a
  rational formula for the new point. Try both directions
  of every distinct absolute slope pair. Test whether a
  generic rational identity, or a correspondence of odd
  degree, can exist. For partial returns of rational
  functions of total degree at most \(2^{20}\), require a
  probability below \(2^{-41146000}\), including all
  slopes, points and batches. Include the effect of
  choosing from many formulas after seeing the seeds.
* Use an explicit integral determinant estimate on both
  coordinate projections. Bound coefficient height by
  interpolation or charge every point in a small set.
  Include vertical factors, singular classes, repeated
  factors and incompatible linear roots of the two
  projections. Try dropping the nonsingular derivative
  requirement and using just one projection.
* Replay at \(k=4,\ldots,9,\ L=1,7,\ u=1,3,\ldots,11\)
  for every nonempty list. Use the ideal count and direct
  positive square pairs through \(k=6\). Check the plane
  identity on signed representatives, using fixed
  reflections and a reflection planted from two occupied
  slopes. Check a cut with one horizontal and one vertical
  coordinate line on each occupied label. Cross the
  linear roots from different points and require an
  explicit mismatch. Check the determinant divisibility
  and interpolation on miniature curves and use only
  exponents for target bounds. One low-priority CPU
  thread, no predictive holdouts, GPU or cloud.

### Extension after the rational replay

Test an even-degree correspondence preserving one
transverse coordinate up to sign. Allow two different
forms \(ax+8by,\ a'x'+8b'y'\) with the same positive
integer norm at most \(2^{100000}\). Try to bound
the probability of any cross-slope collision below
\(2^{-13000000}\) jointly over all such forms and
batches. On the same miniature points check both
coordinate axes and all directions at norms 9 and 17.
For each collision verify the factor split and the
remaining square equation, including both slope
orders by reordering the pair. Separately test every
positive divisor split of \(C u^2\) for \(1\le C\le32\)
and odd \(1\le u\le31\). Check ties for the largest
factor and both possible remaining polynomial degrees.

## A common multiplier makes every level comparison central

Put \(K=2^{83048208}\), \(A=2K^2-1\), \(B=KL\),
\(u=u_0+2j\), \(J=2^I,\ I=82292722\).
The index \(j\) is uniform in \([0,J)\). Write
\[
 Q_t(j)=A^2-2B^2t^2(u_0+2j)^2,\qquad
 x^2+8y^2=Q_t(j).
\]
There are \(2^{14}\) signed odd slopes \(0<|t|<2^{14}\).
Enlarge the positive representatives by allowing both signs
of each coordinate. For \(d=But\) put
\[
 P=(x,2y+d,2y-d),\quad |P|^2=A^2,\qquad
 \ell=(0,1,-1),\quad \ell\cdot P=2But .
\]
Consider **any** operation whose new slope coordinate is
\(m\cdot P\), for one prescribed real vector of length
\(\sqrt2\). Reaching level \(s\) requires
\[
                  (t m-s\ell)\cdot P=0 .
\]
The normal is independent of \(j\). It vanishes only
for \(m=\pm\ell\) and \(s=\pm t\) with matching signs.
There is no restriction on how the other outputs are
computed.

For every nonzero normal there are fewer than
\(6\tau(A^4)+1\) integral points in the central section.
Indeed two independent integer points give an integer
normal, and otherwise there are at most two points. For
an integer normal \(v\) with \(|v|^2=\delta b^2\), \(\delta\)
squarefree, fix one point \(w\) in the section. Then
\[
   ((v\times w)\cdot P)^2+\delta b^2(w\cdot P)^2
          =\delta b^2 A^4 .
\]
The first linear form is divisible by \(\delta b\).
Division by \(\delta b^2\) gives an injection into the
representations of \(A^4\) by \(a^2+\delta c^2\).
The [ideal count and prime census](quadratic_line_interchange.md)
give \(6\tau(A^4)<2^{14906092}\).
For fixed \(t\), each \(P\) determines at most one \(j\).
Summing over all signed pairs and \(2^{10}\) batches
gives a probability below
\[
       2^{14906092+28+10-I}=\mathbf{2^{-67386592}}
\]
of even one off-axis return. A slope-axis orthogonal
move stays on its own absolute slope. As in the earlier
interchange calculation, a move there changing the
positive representative needs a nonunit denominator
dividing \(Q_t(j)\).

## A rational formula using the entire seed

The following result allows terms of very large height
and both signs of the slope change. For every signed
pair \(s,t\) with \(s^2\ne t^2\), prescribe two rational
functions of \(j,x,y\) over the reals. The functions may
differ by batch and by pair. Bound the total degrees of
each numerator and denominator by \(D=2^{20}\).
Then the probability of **any** defined output on the
target conic from any integral source point, over all
these pairs and batches, is below
\(\mathbf{2^{-41146076}}\). The target coordinates need
only satisfy the equation, even without integrality.

### The obstruction on a single fiber

Work in
\[
 R=\mathbb R[j,x,y]/(x^2+8y^2-Q_t(j)),\qquad F=\operatorname{Frac} R .
\]
Suppose there is a point of the target over \(F\).
Clear denominators to get
\[
                P_1^2+8P_2^2=Q_s H^2,\qquad H\ne0
\]
in \(R\). Take either simple real root \(j_0\) of
\(Q_s\). The source there has right side
\(A^2(1-t^2/s^2)\ne0\). Its projective closure is a
smooth plane conic, so the fiber is geometrically integral.
In particular its function field lacks \(\sqrt{-2}\),
since adjoining this constant preserves integrality.
Both \(P_i\) must vanish on that fiber. This forces
\(j-j_0\) to divide \(P_1,P_2\) and then \(H\), since the
target zero is simple. Divide all three and repeat.
Infinite descent is impossible in the free
\(\mathbb R[j,x]\)-basis \(1,y\) of \(R\).

This also excludes any generic finite correspondence to
the target of odd degree. Indeed a point over an odd-degree
extension \(E/F\) of degree \(e\) gives an element
\(w=x'+2\sqrt{-2}y'\) of norm \(Q_s\) over \(E\).
Taking the norm of \(w\) from \(E(\sqrt{-2})\) down to
\(F(\sqrt{-2})\) and dividing by \(Q_s^{(e-1)/2}\)
gives an element of norm \(Q_s\) over \(F\), a
contradiction. The constant quadratic extension remains
quadratic over \(E\) by odd degree. A finite generic
fiber of odd total degree would contain a point of odd
degree, including when multiplicities are counted.

### Partial coincidences give a nonzero cut

Use a common denominator for the two output coordinates.
If a denominator vanishes identically on the source,
that formula has no defined return. Otherwise the preceding
argument proves that
\[
                     C=P_1^2+8P_2^2-Q_s H^2
\]
is nonzero on the source. Its total degree is at most
\(4D+2\). The same argument below applies to **any**
nonzero cut of this degree, including fixed-point
conditions on a single slope. Real coefficients cause
no height problem. First reduce by \(y^2=(Q_t-x^2)/8\).
In the finite-dimensional rational span of its coefficients
choose a rational linear functional taking one nonzero
coefficient to one. Apply this to all coefficients. Every
integral zero is preserved and the reduced cut is still
nonzero, now with rational coefficients.

Writing the cut as \(P(j,x)+yR_1(j,x)\), every return
satisfies
\[
       G_x(j,x)=8P^2-(Q_t-x^2)R_1^2=0 .
\]
The polynomial is nonzero since it is eight times the
product with the \(y\)-conjugate in a domain. The same
elimination of \(x\) gives a nonzero \(G_y(j,y)\).
Both have total degree at most \(M=2(4D+2)<2^{24}\).
Factor them over \(\mathbb Q\), dropping repetitions.

* Factors depending only on \(j\) cost at most \(2M\)
  seeds altogether.
* Two linear factors in the respective coordinates give
  \(x=-b/a,\ y=-d/c\), with \(a,b,c,d\) polynomials in
  \(j\). Each pair of coefficients is coprime by
  irreducibility, so a vanishing denominator gives no
  solution. The necessary polynomial
  \[
            b^2c^2+8d^2a^2-Q_t a^2c^2
  \]
  is nonzero since \(Q_t\) is negative at real infinity.
  If the factor degrees are \(m_1,m_2\), it has degree at
  most \(2m_1+2m_2+2\). Summing over all such pairs costs
  at most \(6M^2\) seeds. A linear factor of one projection
  alone can persist for every seed.
* In every other case at least one of the projections
  has an irreducible factor of coordinate degree at
  least two. Count its integral points as follows.

## Explicit determinant estimate

Let \(f(j,z)\) be one such primitive integral factor of
total degree \(m\le M\), and let
\(\nu=(m+1)(m+2)/2<2^{48}\).
Count points with \(0\le j<J,\ |z|\le A<J^3\).
If there are at most \(m^2\), charge them all. Otherwise
the evaluation matrix of the \(\nu\) monomials of degree
at most \(m\) has rank \(\nu-1\) over \(\mathbb Q\).
A second independent relation would contradict Bézout.
In this use of Bézout, a shared component over the algebraic
closure forces a shared factor over \(\mathbb Q\) by
conjugation. The signed minors of \(\nu-1\) independent
rows therefore recover the primitive coefficients up to
a common integer multiple. Each coefficient has absolute
value at most
\[
           (\nu-1)!\,J^{3m(\nu-1)} .
\]
Thus \(|f_z(j,z)|\le m\nu!J^{3m\nu}\le J^{4m\nu}\).
Charge the at most \(m(m-1)\) points with \(f_z=0\)
by Bézout. This is where the absence of a coefficient
height assumption matters.

Put \(V=2^{I/2+100}=2^{41146461}\).
Take \(8m\nu+1<2^{76}\) primes in \((V,2V]\).
For completeness, the elementary bound
\(\prod_{p\le b}p\le4^b\) follows by induction, using
\(\binom{2a+1}a\le4^a\) for \(b=2a+1\) and the
preceding odd index for even \(b>2\). In the central
binomial coefficient each prime at most \(\sqrt{2V}\)
contributes at most \(2V\), and the primes in
\((2V/3,V]\) contribute nothing. Hence
\[
 \prod_{V<p\le 2V}p
 \ \ge\ \frac{4^{V/3}}{(2V+1)(2V)^{\sqrt{2V}}}
 \ >\ 2^{V/2}.
\]
The last inequality holds already for \(V\ge2^{20}\)
by division of both logarithms by \(V\). This supplies
more than \(2^{76}\) primes. The product of the chosen
primes exceeds \(J^{4m\nu}\), so every remaining point
has \(f_z\ne0\bmod p\) for at least one of them.

Fix such a prime. There are at most \(mp\) residue
classes of \((j,z)\) with \(f=0,\ f_z\ne0\bmod p\),
by fixing \(j\) first. In one such class set
\(d=2^{20}-1,\ r=2d+2\). Take the determinant at
any \(r\) points of the columns
\[
               1,j,\ldots,j^d,\quad z,zj,\ldots,zj^d .
\]
It is divisible by \(p^{r(r-1)/2}\). Indeed around
one integral point of the class the nonzero derivative
gives a \(p\)-adic power series in the displacement
of \(j\) for \(z\), with integral coefficients. Solve
each coefficient successively by dividing by the unit
\(f_z\). The series converges and gives the unique
lift in this class for each displacement in \(p\mathbb Z_p\).
Expand the columns in these powers. Repeated powers
give zero determinant and distinct powers cost at least
\(0+1+\cdots+(r-1)\) factors of \(p\).

The absolute determinant is at most
\(r! J^{(d+1)(d+3)}\). Divide the logarithms by
\(d+1\) and use \(\log_2(r!)/(d+1)\le42\).
The margin favoring divisibility is at least
\[
      (I/2+100)(2d+1)-I(d+3)-42=3983253 .
\]
The determinant vanishes. This gives a rational
relation of total degree at most \(d+1\) and coordinate
degree at most one on the whole class, also when it
has fewer than \(r\) points. It is coprime to \(f\),
so each class has at most \(m(d+1)\) points.

For each projection the sum of the squared factor
degrees is at most \(M^2\). Combining both projections
with the exceptional seeds gives an upper bound
\[
   2M+6M^2+2M^2(1+2^{76}\cdot 2V\cdot 2^{20})
                    <2^{41146608} .
\]
Divide by \(J\) and charge \(2^{28+10}\) signed pairs
and batches to obtain the stated probability. The large
determinants and primes are proof devices. There is no
need to construct them.

## An even-degree move preserving a transverse coordinate

Consider **all** pairs of integral transverse forms with
\[
   g=a^2+8b^2=(a')^2+8(b')^2,\qquad 0<g\le 2^{100000}.
\]
For each point write \(z=ax+8by,\ v=ay-bx\) and
use the primed form at the second point. The probability
that **any** two distinct absolute slopes have
\(|z|=|z'|\) in a batch is below
\(\mathbf{2^{-13333009}}\) over the 1,024 batches
and all these choices together. This includes sharing
either \(x\) or \(y\). No degree restriction is imposed
on the map finding the second point. In particular the
second transverse coordinate could come from a square
root, a case outside the rational formula estimate.

### Separate the fixed and variable factors

Order the slopes by \(0<|t|<|s|\). Since
\(z^2+8v^2=gQ_t\), the assumed equality gives
\[
 \begin{split}
 f_-f_+ &= C u^2,\qquad
 f_\pm=2(|v|\pm|v'|)>0,\\
 C &=g B^2(s^2-t^2).
 \end{split}
\]
Take \(c_1=\gcd(f_-,C),\ c_2=C/c_1\). At a prime of
exponent \(e\) in \(C\) and exponent \(a_0\) in \(f_-\),
the exponent of \(c_2\) is \(\max(e-a_0,0)\). This
is at most the exponent in \(f_+\), including when
the prime also divides \(u\). Divide out \(c_1,c_2\).
The quotients have product \(u^2\). Removing their
gcd \(w\) leaves coprime squares. Thus
\[
     f_-=c_1wr^2,\quad f_+=c_2wh^2,\quad u=wrh .
\]
This charges at most
\[
  \tau(C)\le\tau(g)(2k+1)3^{41003}\tau(s^2-t^2)
       <2^{100000+28+82006+28}=2^{182062}
\]
choices for the fixed split. Submultiplicativity
allows overlaps among all the prime powers.

### The remaining interval can be enlarged

The complete-radius endpoints and the wheel bit
length give \(u<U=2^E,\ E=82292746\). Indeed
\(\sqrt2 K/(2nL)\le 2^{k-755450-13+1/2}\)
and the relative increment is below \(2^{-21.5}\).
Choose the largest of \(w,r,h\) as \(\lambda\), breaking
ties arbitrarily. Fix the other two factors, with
product \(q\le u^{2/3}<U^{2/3}\). Enlarge the allowed
values of \(\lambda\) to **all** positive integers
below \(Y=U/q\), so \(U^{1/3}\le Y\le U\). This drops
the narrow seed interval, the largest-factor condition,
oddness and coprimality. Every retained \(\lambda\)
still determines at most one original seed.

With the other factors fixed the shared coordinate
must satisfy
\[
       z^2=g(A^2-2B^2t^2q^2\lambda^2)
               -\tfrac12(c_1wr^2+c_2wh^2)^2 .
\]
The right side is a quadratic if \(\lambda=w\)
and a quartic otherwise. In each case its leading
coefficient is negative. It cannot be a rational
function square, so the curve is irreducible over
\(\mathbb Q\) of coordinate degree two. Also
\(|z|\le 2^{50000} A<Y^7\) since
\(3(50000+166096417)<7E\).

The determinant estimate above applies with the
following explicit changes. Charge the at most four
zeros of \(z\). Clear the denominator two in the
equation. The derivative \(4z\) is a unit at the
same odd primes as \(2z\). For \(z\ne0\), use any 16 primes in
\((V_0,2V_0]\) with
\(V_0=2^{\lceil(\log_2 Y)/2\rceil+256}\). Their
product exceeds \(Y^8>2|z|\), so at least one sees
a nonzero derivative \(2z\). The binomial argument
supplies enough primes throughout the enlarged range.
Use the same \(d,r_{\rm rows}=2d+2\) and the monomials
in \(\lambda,z\). The determinant upper bound is
\(r_{\rm rows}!\,Y^{(d+1)(d+7)}\). The logarithmic
divisibility margin divided by \(d+1\) is at least
\[
          256(2d+1)-6.5E-42=1967765 .
\]
There are at most \(2p\) classes and at most
\(4(d+1)\) points per smooth class. Since
\(p\le 2^{258}\sqrt Y\), this costs fewer than
\[
             4+16\cdot2\cdot2^{258}\sqrt Y
                           \cdot4\cdot2^{20}<2^{286}\sqrt Y
\]
points per fixed choice of the two smaller factors.

There are at most \(\tau(q)\) ordered choices of those
two factors at product \(q\). Summing first over the
second factor gives
\[
 \sum_{q\le U^{2/3}}\frac{\tau(q)}{\sqrt q}
 \le 2U^{1/3}\sum_{a\le U^{2/3}}\frac1a
 <2^{28} U^{1/3}.
\]
All four form coefficients together have fewer than
\((2^{50001}+1)^4<2^{200008}\) choices. Taking all
three choices of the largest factor, all forms,
fixed splits, slopes and batches, the resulting
probability is below
\[
   2^{200008+182062+2+286+28+38+\lceil5E/6\rceil-I}
      =2^{-13333009}.
\]
In particular, adaptive selection anywhere within
this entire library has already been charged.

## Replay and scope

The [one-core replay](quadratic_line_radius_symmetry.py)
used the same 65 miniature batches and 1,528 labels,
with 169 direct square-pair comparisons. Of 27,360
direction tests on 9,120 signed points, 9,120 reached
a level along the preserved axis. Neither of the two
fixed off-axis directions reached a level. A reflection
constructed from two known points exchanged 76 directed
pairs. The first replay caught the axis-preserving
normal \((1,1,1)\) in the list of controls. Its zero
plane normal is now checked separately.

For the cut \((x-a)(y-b)\) on each occupied label,
the projections have linear roots \(a,b\) and remaining
quadratic factors. Crossing all 4,126 root pairs and
imposing the conic and the cut recovered the signed
solutions. The two linear roots were incompatible
on 338 labels and compatible on 271. The replay
also recovered 132 primitive quadratics by minors
and verified 528 smooth determinant divisibilities.
On \(z^2-2j^2=p^2\) the four points
\(p(0,\pm1),p(2,\pm3)\) yield determinant magnitude
\(48p^4\), short of the required \(p^6\) for each
of \(p=3,5,7,11\). Thus the derivative check is
essential to that step.

The extension checked 7,980 transverse inputs using
one coefficient pair per overall sign. The numbers
of collisions at norms 1, 8, 9 and 17 were respectively
2, 0, 131 and 28. The factor split and square equation
held on all 161 pairs, with 143 quadratic and 18 quartic
slices. The independent small factor loop covered
6,968 divisor splits including 513 tied maxima,
2,664 quadratic and 4,304 quartic slices.

Run with single-threaded BLAS and Apple vecLib
using the following command.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_symmetry.py
~~~

The initial axis-control failure on the M4 took
.36 CPU seconds, .38 wall seconds and 59,277,312 bytes
peak RSS. The corrected rational replay took .44 CPU
seconds, .46 wall seconds and 59,326,464 bytes. The
extended replay including all of the earlier checks
took .50 CPU seconds, .60 wall seconds and 60,030,976
bytes. The arithmetic controls used existing labels.
A second prime-researcher independently audited the
simple-fiber descent, the projection and determinant
proofs, both logarithmic margins, the transverse divisor
split and the numerical unions. The audit used the
written arguments and did not repeat the replay.

A choice from a library of \(b\) formulas after seeing
the draw multiplies the corresponding probability bound
by at most \(b\), provided the library was set before
that seed. Formulas using arbitrary seed-dependent
constants and unbounded branching require a separate
argument. Even-degree covers can still lose one branch
to integrality or positivity. The generic obstruction
alone does not count such partial returns. Also the
weighted query assigns different weights to different
absolute slopes, so a cross-slope pair would still
require accounting for its weights.

The small determinant lattice calculation already
reduces to the original norm in each conic residue
by the [inverse Gram construction](quadratic_gram.md).
Neither that reduction nor the changes of variables
tested here supply the weighted coefficient. The
[complete-radius cost](quadratic_line_radius.md) still
allows 17,950–20,120 seconds per batch after slot
preparation, decoding, reserve, proof and replay.
Independent direct testing is projected at
455,418–683,154 T4-years for half odds. No speedup
is credited. A next test would require an explicit
even-degree correspondence that changes both transverse
coordinates beyond the forms above, with a cheap
integral branch selector and a count of the unpaired
points and their weights.
