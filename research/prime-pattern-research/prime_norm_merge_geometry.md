# Real geometry of rows with a shared inverse

Fix one passing minimum-spacing [mixed cohort](prime_norm_fan_mixed.md).
Write \(h=55535036,\ F=2^h W,\ D=F/8,\ T=2^{h-3}\),
\(X=2^{2k},\ k=166096420\), and
\(2^{111070928}\le n\le2^{111070929}\).
Use the [odd-quotient reduced direction](prime_norm_fan_permutation.md)
in every coarse class. Count a row once even if it has two
positive shell clips. Only rows with an integer hit are needed.

For a point \(P=(x,y)\) at parameter zero and direction
\(H=(a,b)\), put
\[
 \begin{gathered}
 P(t)=P+F(a,4b)t,\quad V=\max(|a|,|b|),\quad A=a^2+12b^2,\\
 L=ax+3by=DB,\quad p=4bx-ay,\quad
 C=(Q(P)-Z_0)/F^2,\qquad f(t)=4At^2+Bt+C .
 \end{gathered}
\]
Thus \(B\) is odd, \(p\) is constant on the row, and
\(Q(P(t))=Z_0+F^2f(t)\). We compare the functions modulo
\(q=2^e\), \(e=\lceil\log_2 n\rceil\), up to translations
and reversals of the parameter. This is also the comparison
for sharing one inverse up to those changes, since each
index function is bijective modulo \(q\).

## Exact invariants at full precision

Let \(\lambda\) be the sup minimum in the homogeneous
offset lattice of determinant \(D\). Call a coarse class
regular if
\[
       \lambda>R=2^{55195926},\qquad
       j=v_2(\gcd(a,b))<500000 .
\]
Then the chosen reduced vector satisfies
\(V\le3D/(2\lambda)<V_0=2^{55365000}<T\). The dyadic
equation with odd coefficients gives
\(v_2(a)=v_2(b)=j\), with neither coordinate zero.
Consequently \(v_2(A)=2j,\ v_2(p)=j\).

**Two regular rows share an inverse up to translation or
reversal exactly when their \(A\)'s and their \(p^2\)'s agree
as integers.** For necessity let
\(f_1(t)=f_2(\epsilon t+r)\bmod q\) at all residues, where
\(\epsilon=\pm1\). Second differences give
\(8(A_1-A_2)=0\bmod q\), retaining the factor of two lost
by comparing formal leading coefficients. Since
\(A_i\le13V_0^2<2^{110730004}<q/8\), this gives exact
equality \(A_1=A_2=A\). The remaining linear and constant
coefficients now agree modulo \(q\). The odd linear
coefficients have equal squares modulo \(2q\). Therefore
the translation-invariant discriminants agree modulo \(2q\).
Using \(AQ(P)=4L^2+3p^2\) gives
\[
 B^2-16AC=\frac{16}{F^2}(AZ_0-3p^2),\qquad
                p_1^2=p_2^2\bmod 2^{2h+e-3}.              \tag{1}
\]
The common \(A\) fixes \(j\). In the difference of odd
squares after division by \(2^{2j}\), one of the sum and
difference has valuation exactly one. Hence
\(p_1=\pm p_2\bmod 2^{2h+e-4-j}\). On rows meeting the
shell, \(2|p_i|\le10V_0 2^k<2^{2h+e-4-j}\), so one sign
gives exact integer equality.

For the converse, equality of both invariants gives
\[
 B_1^2-B_2^2=16A(C_1-C_2).
\]
There is exactly one sign \(\epsilon\) making
\[
                       r=\frac{\epsilon B_1-B_2}{8A}       \tag{2}
\]
have odd denominator in lowest terms. Indeed one of the
two numerators has valuation exactly one and the other has
valuation at least \(3+v_2(A)\). Completing the square
gives \(f_1(t)=f_2(\epsilon t+r)\) over the rationals.
An odd denominator is invertible at every dyadic precision,
which proves sufficiency. Integer equality of the two
intercepts after a parameter change requires the stronger
test \(8A\mid\epsilon B_1-B_2\).

## Which coincidences can cancel?

Within a regular group split again by \(B\bmod 8A\) up to
sign. This is independent of the chosen integer origin.
Two different subgroups have **disjoint label sets**.
Indeed equality at any integers \(t,u\) forces
\[
                     (8At+B_1)^2=(8Au+B_2)^2,
\]
which makes the shift (2) integral for one sign. On the
positive clips, equality modulo \(q\) of the indices also
means equality as integers, since \(0\le f<n\le q\).
Thus fractional shifts can share the numerical solve but
cannot cancel any pair of hits at full precision.

For an integral shift the pairing \(u=\epsilon t+r\)
holds along the whole infinite row. Choose \(\eta=\pm1\)
so \(p_2=\eta p_1\) and write
\[
 M_i=\begin{pmatrix}a_i&3b_i\\4b_i&-a_i\end{pmatrix},
 \qquad
 U=A^{-1}M_2\operatorname{diag}(\epsilon,\eta)M_1 .
\]
Since \(M_i^2=AI\) and \(L_i(t)=D(B_i+8At)\),
\(P_2(\epsilon t+r)=U P_1(t)\). This linear map preserves
\(Q\). Two cases exhaust the possibilities.

* If \(U\) is not a diagonal sign change, all original
  labels represented on either of these two rows are
  composite. A prime would have a primitive point \(P\)
  and exactly one positive representation by the
  [norm formula](quadratic_line_radius_strip_riesel.md).
  The paired point is integral, even when outside the
  positive quadrant, and neither coordinate can be zero
  since the norm is seven modulo eight. Thus \(UP=E P\)
  for a diagonal sign matrix \(E\). Some row of the
  integer matrix \(A(U-E)\) is nonzero, with entries
  bounded by \(14A\) from the displayed matrices. A
  primitive vector in its kernel has both coordinates
  at most \(14A\) in absolute value. This would give
  \(Q(P)\le7(14A)^2<2^{221460019}\), whereas every original
  label exceeds \(X/2^{27}\). The inverse map gives the
  same argument in the other direction. In fact the
  whole integral-shift subgroup is then composite. A
  third row must have a nondiagonal pairing with at least
  one of these two, by composition.
* Otherwise all pairings in the subgroup are coordinate
  sign changes. Distinct rows have disjoint positive label
  sets. A shared positive hit would require identical
  coordinates, and each point is assigned to just one
  coarse pair and one row. There are at most **three**
  nonempty rows in this subgroup. The reference line has
  nonzero projection, misses the origin, and crosses at
  most three open quadrants. Each sign map giving a
  positive point selects one of these quadrants and fixes
  the full integer row up to orientation and translation.
  The two signed shell intervals can be split at most
  twice in total at coordinate zeros, giving at most
  four clips before joins in the common parameter.

In particular the presence of a prime in an integral-shift
subgroup precludes any cancellation within it. A composite
subgroup can still have a nonzero count or parity. Its
individual endpoint contributions cannot be discarded
solely from this classification.

## Bounding one regular group

Fix \(H\) and signed \(p\). Put \(g=\gcd(a,b)\).
The determinant of a lattice basis gives \(g\mid D\).
Also \((B,g)=1\), since a common prime would allow division
of the direction in the lattice. Write
\[
      a'=a/g,\quad b'=b/g,\quad A'=A/g^2,\quad L'=L/g .
\]
Both reduced coordinates are odd and \((a',4b')=1\).
Every integer point on the line is obtained by adding
\(t(a',4b')\) to a reference point. The original infinite
row is one class of \(t\bmod Fg\). All admissible classes
must satisfy
\[
                    4t(2L'+A't)=0\bmod F^2.                \tag{3}
\]
The following local counts include directions with ordinary
common divisors.

* At two, \(A'\) is odd and \(v_2(2L')=h-2-j\).
  Among \(t\) and \(2L'+A't\) the smaller valuation is at
  most \(h-2-j\). Their product must vanish modulo
  \(2^{2h-2}\), so one factor vanishes modulo \(2^{h+j}\).
  Thus at most two residues survive at the full dyadic
  part of \(Fg\).
* For an odd prime \(l\mid g\), squarefreeness of \(W\)
  and \((B,g)=1\) make \(L'\) a unit there. At most one
  factor in (3) can vanish modulo \(l\), so one must
  vanish modulo \(l^2\). There are at most two residues,
  also when \(l\mid A'\).
* At \(l\mid W,\ l\nmid g,\ l\ge5\), we have
  \(l\mid L'\). The relation \(a'x+3b'y=0\bmod l\)
  with unit \(Q(x,y)\) forces \(A'\) to be a unit.
  In fact \((x,y)\) is a nonzero multiple of
  \((-3b',a')\) modulo \(l\), of norm \(3A'\) before
  scaling. Thus \(t=0\bmod l\) is necessary.
* If \(3\nmid g\), then \(3\mid L'\) and \(3\mid a'\)
  since \(x\) is a unit at three. Hence \(3\nmid b'\)
  and \(v_3(A')=1\). Dividing (3) by three gives at
  most two roots modulo three.

Consequently there are at most \(4\cdot 2^{\omega(W)}\)
infinite rows per direction and signed projection. There
are at most \(6\tau(A)\) possible directions because
\(a+2b\sqrt{-3}\) has Eisenstein norm \(A\). In the
Eisenstein integers a split prime of exponent \(m\)
allows \(m+1\) choices, other primes at most one, and
there are six units. For \(A<2^{110730004}\) each prime
below \(2^{15}\) contributes less than 27 bits to
\(\log_2\tau(A)\) and the larger primes contribute at
most \(110730004/15\) bits in total. Thus
\[
       \log_2\tau(A)<8266737,\qquad
       48\tau(A)2^{\omega(W)}<2^{10519504},
\]
using \(\omega(W)=2252761\). This bounds the number
of regular rows in one full-precision group, allowing
both signs of \(p\).

## Cost of the exceptions

Use uniform coarse pairs only to count the fraction of
classes involved. The [mixed minimum estimate](prime_norm_fan_mixed.md)
gives, even at a fixed odd conic point,
\[
          \Pr(\lambda\le u)\le16u^2/D+4hu/T
                       \quad(1\le u<T).
\]
Its union bound remains valid beyond \(\sqrt D\), where
it can be vacuous. The same argument restricted to
dyadic contents at least \(J=500000\) gives probability
at most \(16V_0^2/(2^J D)+4hV_0/T\) for any such
nonzero vector in the square of radius \(V_0<T\).
The first estimate uses the radius \(R\), and the second
is needed only after \(\lambda>R\) guarantees \(V<V_0\).
For the exceptional event \(\mathcal E\), therefore,
\[
  \Pr(\mathcal E)\le16R^2/D+4hR/T+16V_0^2/(2^JD)+4hV_0/T
                                                  <2^{-169067}.
\]
The reciprocal minimum must also be charged when counting
rows. Splitting at \(R\) and integrating the first bound,
\[
 \begin{aligned}
 \sqrt D\,\mathbb E[{\bf1}_{\mathcal E}/\lambda]
 &\le 32R/\sqrt D+4h(1+\log R)\sqrt D/T
                             +\sqrt D\,\Pr(\mathcal E)/R\\
 &< 2^{-84529}.
 \end{aligned}                                              \tag{4}
\]
These comparisons use
\(2^{110560924}\le D<2^{110560925}\) and \(T=2^{55535033}\).

The number of coarse classes is \(2F\mathcal G<2.5F\).
By \(V\le3D/(2\lambda)\), the number of exceptional rows
meeting the bounding square of the mixed proof is less than
\[
 2.5F\Pr(\mathcal E)+\tfrac{15}{2}\sqrt{X/F}\,2^{-84529}
                                             <2^{110731431}.
\]
For point counts use the same chord integral as in that
proof. The main term in each class is independent of the
direction. The chord variation is at most
\(4\sqrt X/(FV)\le4\sqrt X/(F\lambda)\); rounding costs
two per row. Hence the number of points in exceptional
classes is bounded by
\[
  \mu n\Pr(\mathcal E)+10\sqrt{X/D}\,2^{-84529}
                          +2\cdot2^{110731431}<2^{110901864}.
\]
As the full cohort has more than \(n\) points, regular
rows carry more than \(2^{111070927}\) of them. Each such
row contributes at most \(1+\sqrt X/(FR)<2^{339568}\)
points by the physical coordinate span. Dividing by the
group bound proves that **more than \(2^{100211855}\)**
different inverse groups contain regular points. Adding
exceptional rows cannot identify two inequivalent regular
functions. The bound applies to a complete representation
by these groups. It leaves open a method answering one
index without traversing them.
