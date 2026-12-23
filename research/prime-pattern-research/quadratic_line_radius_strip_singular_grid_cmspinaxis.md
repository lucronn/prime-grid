# A rooted rotation as an oriented neighbor in the determinant-ten lattice

## Protocol · 2026-12-19

Use the [product shell](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
and the [marked plane](quadratic_line_radius_strip_singular_grid_cmspinclass.md).
Predict a bijection from primitive rooted words to oriented planes modulo
lattice symmetries at each signed trace. Predict that one right rotation
moves every proper binary class by the **same** inverse square of the
ideal above two, including words without a palindromic rotation. Predict
that the word period equals that ideal's order, including nonfundamental
discriminants. A collision in a single word orbit, an incorrect directed
edge, or one wrong normal, sign, period or fiber size rejects the claim.

Use all even-plus rooted words of odd lengths 3 through 11, then 13.
Build both endpoints independently by multiplying the letters. Compare
the oriented basis after one rational isometry and one index-two
exchange with the actual target normal and its primitive plane.
Compare a second update using just the reduced form, including even
leading coefficients. Count complete fibers against enumeration of
reduced forms and the local tests of the marked-plane theorem.
Check the opposite class direction, swapping the moving letter, and
using the exceptional final short-label sign without conjugation.
Check both cross signs, zero crosses, nontrivial contents, repeated
words, and orbits disjoint from zero. Use small integers locally,
with no prime search, training or accelerator.

## The signed plane

Let \(n\ge3\) be odd, \(z=1\bmod4\), and
\(N=2^{n+2}-z^2>0\). Use the [shell](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
with \(r^2+5w^2+40C^2=2N\), \(r=3w+4C\bmod8\),
\(w+2C=-z\bmod4\), and \(\gcd(r,w,C)=1\).
The last condition concerns the coordinates. The word may be periodic.
In the [determinant-ten lattice](quadratic_line_radius_strip_singular_grid_cmspinclass.md)
\(\mathcal L=\{(t,a,b):a=b\bmod4,\ t=a\bmod2\}\) with
\(Q=(2t^2+a^2+5b^2)/8\), take the oriented plane
\[
       4Ct-wa-rb=0,\qquad f=(20C,-10w,-2r),\qquad 2Q(f)=10N .
\]
The normal \(f\) fixes the orientation. For an oriented basis \(u,v\)
its ordinary cross product gives
\[
     f=\operatorname{diag}(5/2,5,1)(u\times v).
\]
This map of the cross product commutes with every proper isometry of
\(Q\), since its diagonal matrix is proportional to the inverse metric.

To construct the marked basis, set \(g=\gcd(r,w)\),
\(a=r/g,\ h=-w/g,\ R=(a^2+5h^2)/2\). Choose the odd
\(b\in(-R,R]\) with \(b=-2Ca/h\bmod R\). The denominator is
invertible since \(\gcd(a,h)=1\) and \(R\) is odd. Then take
\[
 u=(0,2a,2h),\qquad
 v=\left(g,\frac{ab-10Ch}{R},\frac{hb+2Ca}{R}\right),\qquad
 F=[R,b,D],\quad D=(b^2+N)/(4R).
\]
These are the marked-plane formulas with the signed cross \(s=C\).
In particular \(a=h\bmod4\). At zero cross they give \(g=1,b=R\).
The minors are \((8C,-2w,-2r)\), proving the stated orientation.
The odd determinant and the content condition make the plane saturated.

Conversely, every oriented primitive plane of determinant \(N\)
has a unique shell representative modulo lattice symmetries. Indeed
the marked-plane theorem picks one root axis having odd kernel norm.
Move this axis to \(\pm(2,0,0)\) by a proper isometry. Its proper
stabilizer has two elements, the identity and the simultaneous reversal
of the last two coordinates. Allowing improper isometries adds no
identification, since minus the identity preserves the orientation of
every plane. For any oriented basis with first coordinates \(t_1,t_2\),
the new first vector is \((t_2u-t_1v)/g\) for \(g=\gcd(t_1,t_2)\).
Use Bézout coefficients for a second vector of first coordinate \(g\)
and translate it by the first to normalize \(b\). This recovers the
basis above up to the stabilizer, which switches \(r,w\) together.
Exactly one sign has \(w+2C=-z\bmod4\). As \(r=-w\bmod4\), write
\(r=3w+4j\). Reducing the norm equation modulo 16 gives
\(14+8j=14-8C^2\bmod16\), hence \(j=C\bmod2\) as required.

The plane is principal exactly when \(C=0\). Indeed a principal
plane contains a root, whose projection into that plane is itself
and has odd norm. It must be the unique selected axis. In the
signed coordinates, \((2,0,0)\) lies in the plane exactly at zero
cross. Conversely a plane containing this root represents one.

## One local exchange

The right rotation moves letter \(e\) if \((3w-r-4C)/8\) is even,
otherwise \(f_{\rm letter}\). Conjugating the two shell maps by the
normal-coordinate change gives the proper isometries
\[
 A_e=\tfrac18\begin{pmatrix}-6&3&-5\\-6&-1&15\\2&3&3\end{pmatrix},
 \qquad
 A_f=\tfrac18\begin{pmatrix}2&-5&-5\\10&3&-5\\2&-1&7\end{pmatrix}.
\]
Both send the old normal to the corresponding rotated normal. Their
ratio \(A_f A_e^{-1}\) is minus the reflection in the root
\((-1,1,1)\), an integral proper symmetry. Thus the branch matters
for the marked coordinates, even though both branches give the same
proper binary class. Indeed the two new crosses differ by
\((w+2C)/2\), a strict half-integer.

For either \(A\), the common domain
\(\mathcal L\cap A^{-1}\mathcal L\) has index two and is cut out by
\[
                  2t-a-b=0\bmod8 .
\]
This follows by applying the matrices to the basis
\((1,1,1),(2,0,0),(1,-3,1)\). The last two vectors have the
same nonintegral image modulo \(\mathcal L\), of order two.
The marked \(u\) lies outside this domain since \(a=h\bmod4\)
are odd in its construction. For \(v+ku\) the condition becomes
\[
         2(N-20C^2)-(r-w)(b+2Rk)-2C(r+5w)=0\bmod8
\]
after multiplication by the odd \(gR\). Substituting the shell
congruences reduces this to \(b+2Rk=z\bmod4\).
Requiring \(Q(v+ku)=0\bmod4\) gives
\((b+2Rk)^2+N=0\bmod16\). Together the two conditions select exactly
one \(k\bmod4\) for the following exchange.
\[
 \boxed{\quad \beta=b+2Rk=z\bmod8,\qquad
   u'=A(2u),\quad v'=A((v+ku)/2),\quad
   F'=[4R,\beta,(\beta^2+N)/(16R)] .\quad}
\]
Here the congruence fixes \(k\), with any one integer lift used in
the displayed basis. To justify the division by two, pull the target
plane back by \(A\). Its intersection with the source plane is precisely
the above index-two sublattice. The two saturated planes have equal
determinant \(N\) by rotation of the normal, so the intersection also
has index two in the pulled-back plane. A new point must have double
in the intersection, with four-divisible quadratic value. The three
nonzero choices modulo twice the intersection are \(2u\), \(v+ku\)
and \(v+(k+2)u\) with the prescribed parity of \(k\).
The first would put \(u\) in the intersection. The other two norms
differ by two modulo four. This proves the exchange and the basis
has positive determinant one relative to the rational isometry.

Reducing \(F'\) with determinant-one substitutions and applying the
same substitutions to \(u',v'\) retains a reduced marked basis.
For class data alone, start from any reduced \([a,b,c]\).
If \(a\) is even, replace it by \([c,-b,a]\) for \(c\) odd or
\([a+b+c,b+2c,c]\) otherwise. Now use the boxed coefficient rule
with this odd leading coefficient in place of \(R\), then reduce.
Negating \(z\) in the coefficient rule gives the inverse step.

## Class cycles and word periods

Put \(\delta=\sqrt{-N}\), \(\omega=(z+\delta)/2\),
\(\mathcal O=\mathbb Z[\omega]\), and \(\mathfrak p=(2,\omega)\).
In the orientation of the [split classes](quadratic_line_radius_strip_singular_grid_cmspintheta.md)
the plane of \(F\) is the ideal \(I=(R,(b-\delta)/2)\) with
norm divided by \(R\). The pulled-back exchange gives the lattice
\[
   \tfrac12(4R,(\beta-\delta)/2)
       =\tfrac12 I\bar{\mathfrak p}^{\,2}
       =J I,\qquad J=\bar{\mathfrak p}/\mathfrak p .
\]
Indeed the ideal before division by two is contained in \(I\) and
in \(\bar{\mathfrak p}^{\,2}=(4,\bar\omega)\) by \(\beta=z\bmod8\).
These are coprime and the norms agree. This also proves the intrinsic
coefficient rule for any odd leading coefficient. Right rotation acts
by \([\mathfrak p]^{-2}\), regardless of the moving letter or the
existence of a palindrome. Starting at the zero cross gives
\([\mathfrak p]^{-2i}\) after \(i\) moves. At \(i=(n-1)/2\)
this is \([\mathfrak p]\). The short-label convention at \(q=1\)
changes the sign of the long trace, so its class is the conjugate.

Write \(d=\operatorname{ord}[\mathfrak p]\). The split identity
\(\mathfrak p^n=(\omega)\) makes \(d\) odd and a divisor of \(n\).
Thus any word period is divisible by \(d\). To see that the marked
plane itself returns after \(d\) moves, pull each target lattice back
by the composite of its isometries. The normal is fixed and its plane
lattice becomes \(J^i I\). This description iterates because an
oriented change of ideal coordinates is complex multiplication.
If \(\mathfrak p^d=(\alpha)\), the multiplier
\(\lambda=\bar\alpha/\alpha\) carries \(I\) onto \(J^d I\) and has
norm one. Extend this isometry by fixing the normal.

The extension carries the original ambient lattice onto the pulled-back
one. Away from the primes dividing \(N\) the plane and normal already
form an orthogonal direct sum, since the glue index is \(N\). At
each \(\ell\mid N\) the pullback is integral and invertible locally,
as all branch denominators are dyadic. Also \(\alpha\) is a local
unit and \(\lambda-1\in\delta\mathcal O_\ell\).
The dual plane is \(\delta^{-1}I\) for the normalized trace pairing,
by \(I\bar I=R\mathcal O\) and the different \((\delta)\).
Hence \(\lambda\) fixes every dual coset modulo the plane locally
and preserves all glue. This works for nonmaximal quadratic orders
as well. Composing with the forward isometries gives a proper lattice
symmetry between the two marked normals. Uniqueness of the signed
representative now proves exact word period \(d\).

Every word cycle therefore maps **bijectively** to its directed
class cycle. Each occupied class cycle has \(2^{\omega_0(N)-1}\)
distinct word cycles above it, where \(\omega_0\) counts distinct
prime divisors, by the marked-plane theorem. The reduced class
alone can lose the identity of a particular lift.

## Small independent checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinaxis.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinaxis.py)
used direct integer letter products for both endpoints and checked
the exchange by the lattice-domain and norm conditions, independently
of the reduced-form step. At lengths 3 through 11 and then 13, all
1,350 and 4,070 primitive edges agreed. The raw sets had 1,364 and
4,096 words. Across both sets the 450 cycles included four of shorter
period and 330 disjoint from zero cross. There were 295 edges at
nonfundamental discriminants, 662 with \(g>1\), 3,590 even leading
coefficients after reduction and 120 zero crosses. Each nonzero sign
occurred 2,650 times. All 10,845 class counts agreed, 3,726 occupied.

The opposite class direction missed 5,417 edges. On the opposite
letter the class always agreed but the marked cross was half-integral
on every edge. The first control run stopped when its integer assertion
met such a cross. Recording it as an exact fraction allowed the full
comparison. Using the short-label sign at the final cut changed 117
of 120 classes. Including the stopped control, the two timed runs took
**.29 M4 CPU seconds**, .34 summed wall, peak RSS 22,560,768 bytes.
These are small exact checks of the transport. They require a supplied
starting plane or class and give no timing for constructing one at
the search size.
