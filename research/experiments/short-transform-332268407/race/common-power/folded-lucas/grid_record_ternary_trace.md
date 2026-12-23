# A three-lift trace on the normalized sphere

**Proof proposal, pending independent review.** Work over \(\mathbf F_3\) on the [sphere](grid_record_ternary.md) \(x^2+3y^2+z^2=8\), with \(x,z\equiv1\bmod3\) by signs. Let \(T\) sum the two normalized moves, \(D=T^2-I\), \(b=3^{h-1}\), \(h\ge1\). For a function of \(z^2\bmod 3^{h+1}\) put
\[
 (\operatorname{Tr}f)(z^2)=\sum_{j=0}^2 f(z^2+j3^h).
\]
The proposed identity is
\[
 D^{2b}f=-\operatorname{Tr} f,\qquad D^{3b}f=0.
\]
Consequently the sum of the three readouts at depths \(m,m+2b,m+4b\) equals the negative of the parent readout at depth \(m\). For a normalized singleton, the parent is its own residue at the lower precision. This can determine a third readout from the first two and the parent. At a fixed target depth far below \(b\) it supplies no direct reduction of the required precision. A moving physical cell requires adjusting the chosen residue to keep the normalized target fixed between the three depths.

## Rotation algebra and dual rows

Use signed coordinates temporarily. Let \(S\) exchange \(x,z\), and set \(P=1+r+r^2\) for the rotation
\(r(x,y,z)=((-x-3y)/2,(x-y)/2,z)\), \(Q=SPS\). Both norms preserve sign-invariant functions, \(P^2=Q^2=0\), \(T=(P-I)S\) there. From \(T^2=(I-P)(I-Q)\) and its inverse,
\[
 D^2=T^2(PQ+QP),\qquad D^{2b} f=T^{2b}(PQ)^b f.
\]
Indeed \(PQ+QP=T^2+T^{-2}-2I\) commutes with \(T^2\), mixed products vanish, and \(Pf=0\). It suffices to prove \((PQ)^bf=-\operatorname{Tr}f\). Inductively \(D^b=0\) on the lower level, starting with constants, so \(T^{2b}=I+D^b\) fixes that trace. Applying \(D^b\) then proves the second assertion for the next induction step.

Under the bilinear form with diagonal \(1,3,1\), track the terminal coordinate by transporting the dual vector \((0,0,1)\) through the inverse rotations in reverse order. Inverses permute the terms of each norm. Write the dual point as
\[
 (3U,Y,Z),\qquad Z=\sqrt{1-9U^2-3Y^2}\equiv1\bmod3.
\]
The two rotations on \((U,Y)\) are
\[
 r(U,Y)=((-U-Y)/2,(3U-Y)/2),\qquad q(U,Y)=(U,(Z-Y)/2).
\]
Now \(P,Q\) denote sums of pushforwards by the corresponding rotations. The row law is \(M^b\delta_0\) for \(M=PQ\), acting first by \(Q\). At an input \((x,y,z)\) the readout is the square of \(z+3xW\) with
\[
 W=U+dY+c(Z-1)/3,\quad d=y/x,\quad c=z/x.
\]

## Filtration estimates

Use the completed algebra of distributions on \(\mathbf Z_3^2\) with coefficients in \(\mathbf F_3\), equivalently the inverse limit of the finite additive group algebras. Write \(X,L\) for unit translations in \(U,Y\), respectively, and
\[
 u=X^{1/4}-X^{-1/4},\quad v=L^{1/4}-L^{-1/4}.
\]
The algebra is \(\mathbf F_3[[u,v]]\) since the linear terms are \(-(X-1),-(L-1)\). Order means least total degree. An operator raises by \(a\) if it takes order \(n\) to at least \(n+a\). Raw coefficients of \((X-1)^i(L-1)^j\) are the moments against \(\binom Ui\binom Yj\). Thus multiplying a measure pointwise by a function of Mahler degree \(d\) loses at most \(d\) in order, by the product rule for binomial polynomials.

For an integral restricted analytic function \(\phi(U,Y)\) reducing modulo three to a polynomial of degree at most two with affine first partial derivatives, \(\binom{\phi}{k}\bmod3\) has total Mahler degree at most \(2k\). Digit zero has degree at most two. For digit \(i>0\) the dependence on the two new digits is linear with coefficients given by the first partials modulo three, of degree at most one. Dependence on lower digits alone has degree at most \(2(3^i-1)\). Both bounds fit \(2\cdot3^i\), so Lucas's formula gives the claim. These hypotheses hold for the square-root expansions below by the binomial series around 1.

The pushforward \(r\) preserves order and its leading action is the shear \(u\mapsto u,\ v\mapsto v+u\). Put \(P_0\) for its three-term graded norm. The increment of \(Y\) under \(q\) is \(1/2+3\psi\), where
\(\psi=-Y/2+(Z-1)/6\equiv Y-Y^2\bmod3\). Expanding
\(L^{1/2}(1+(L-1)^3)^\psi\)
on each input point gives a gain of at least \(3k-2k=k\) from index \(k\). Hence \(q-I\) raises by one. At the leading degree its action in the chosen odd variables is
\[
 v+v^3\partial_v^2.
\]
Indeed the constant shift supplies \(v\), and pointwise multiplication by \(Y^2\) has top lowering operator \(\partial_v^2\) from \(L\partial_L\). Thus \(Q=(q-I)^2\) raises by two. Its leading action \(Q_2\) sends \(v^j\) to \(v^{j+2}\) for \(3\mid j\) and to zero otherwise. This follows by squaring the operator, whose coefficient on index \(j\) is \(1+j(j-1)\).

A translation by \(ab\) in \(U\) changes the second coordinate of \(q\) by
\[
 -9b\,a(2U+ab)/(2(Z(U+ab,Y)+Z(U,Y))).
\]
After extracting \(9b\) the remaining function satisfies the digit bound above. The same expansion starting at \(k=1\) shows \([q,X^{ab}]\) raises by at least \(9b-2\). Also \([q,L^{3a}]\) raises by at least 7 since shifting \(Y\) by \(3a\) gives, after subtracting the same translation, a change
\(9(-a/2-a(2Y+3a)/(2(Z(U,Y+3a)+Z(U,Y))))\).
Passing to \(Q\) gains one more degree in each estimate.

## An invariant multiplier and the base cube

Set \(B=P(v^2)\), used as a convolution multiplier. The linear rotation permutes translations, hence \(B\) commutes with \(r,P\). With \(s=L^{1/4}+L^{-1/4}\) and \(t=X^{1/4}+X^{-1/4}\),
\[
 B=s^2-2+st=-u^2+(s-t)^2.
\]
The last square has order at least four. On \(r\)-invariant inputs \(E=M-B\) agrees with \(P(Q-v^2)\). All these operators commute with simultaneous inversion of \(U,Y\), which exchanges \(q,q^{-1}\), so all shifts in degree are even.

Let \(C=\mathbf F_3[[u,v^3]]\). This subspace is stable under \(r\) because translations in \(U\) change \(Y\) by multiples of three. On \(C\), \(P(Q-v^2)\) raises by at least five. Indeed \(Q\delta_0=v^2\) exactly. Commute \(Q\) past a monomial in \(u,v^3\) to act on \(\delta_0\). Each commutator raises by at least eight in place of a factor of degree one or three by the preceding bounds.

Suppose \(g\) is \(r\)-invariant with orders \(n\) overall and \(m\) modulo \(C\). If \(m\) is finite, its first non-\(C\) homogeneous piece \(w\) is invariant modulo \(C\) under the graded shear. Indeed \(r\) preserves \(C\) exactly. Both \(\partial_v w\) and \(\partial_v^{[2]}w=\partial_v^2 w/2\) are therefore shear-invariant. Consequently
\[
 P_0(Q_2-v^2)w
 =P_0(-v^3\partial_v w+v^4\partial_v^{[2]}w)
 =-u^4\partial_v^{[2]} w\in C.
\]
Here \(P_0v^3=0,\ P_0v^4=-u^4\), and every second derivative in characteristic three lies in \(C\). Treat the even and odd parts of \(g\) separately, since inversion preserves the invariance and \(C\). The next possible degree after \(m+2\) is then \(m+4\). Thus the respective orders of \(Eg\) are at least
\[
 \big(\min(n+5,m+2),\ \min(n+5,m+4)\big).
\]
As \(E\) maps invariants to invariants, three iterations starting at \((n,n)\) give \((n+2,n+4)\), then \((n+6,n+7)\), then overall order at least \(n+9\).

## Cubing at every scale

Write \(A=M^b,\ J=B^b,\ F=A-J\). From \(J=-u^{2b}+\text{terms of order at least }4b\), the bound on \([Q,X^{ab}]\) gives
\[
 [Q,u^{2b}]\text{ raises by at least }10b-1.
\]
Hence \([Q,J]\) raises by at least \(4b+2\). The double commutator with \(J\) raises by at least \(8b+2\). For the latter, the two remainder factors give \(8b+2\) directly. In a term involving \(u^{2b}\), commute this factor first against \(Q\) since all multipliers commute, gaining at least \(10b-1+2b\). As \(P\) commutes with \(J\), expanding the commutators of the \(b\) factors of \(M\) gives gains of at least \(6b\) for \([A,J]\) and \(10b\) for \([J,[J,A]]\).

In characteristic three,
\[
 A^3-J^3=F^3+[F,[F,J]]+[J,[J,F]].
\]
The inductive claim on the invariant space for \(b\ge3\) is a gain of \(3b-1\) for \(F\), with that leading action taking values in \(C\) and killing graded invariants in \(C\). It is important to retain this qualification in the induction.

For the first cube \(b=1\), \(F^3\) gains at least nine by the base argument. The last commutator gains at least ten. In the middle term the possible degree-eight action is the commutator of \(E_2=-u^4\partial_v^{[2]}\) with the degree-six part of \([M,B]\) on graded invariants. The latter is \(P_0[Q_2,R_4]\), where \(R_4=(v^2-u^2)^2\) is the fourth-degree part of \(B\), as \([Q,u^2]\) starts at degree nine or higher. Writing \(w=v^3-u^2v\), one has \(R_4'=w,\ R_4^{[2]}=u^2\), and \(w\) is shear-invariant. On graded invariants the product rule now gives
\[
 P_0[Q_2,R_4]=-u^4(u^2+w\partial_v).
\]
Its commutator with \(E_2\) is a multiple of \(u^{10}\partial_v^2\), since \(w'=-u^2\) and \(w''=0\). Thus it maps into \(C\) and kills \(C\), proving the inductive claim for \(b=3\).

For \(b\ge3\) improve the first commutator bound. The same translation calculation as for \(L^{3a}\) gives \([q,L^{ab}]\) gain at least \(3b-2\), since the displacement discrepancy has a factor \(3b\) and the quotient is affine modulo three. Thus \([Q,v^b]\) gains at least \(3b-1\). Every monomial of the remainder \(J+u^{2b}\) has at least four factors \(u^b,v^b\), giving \([Q,J]\) gain at least \(6b-1\). Therefore \([A,J]\) gains \(8b-3>6b\). Both mixed commutators in the cube gain strictly more than \(9b-1\).

Finally \(F^3\) has nominal gain \(9b-3\), but its first graded action vanishes because the leading map squares to zero. Only even shifts occur. The possible action at \(9b-1\) maps into \(C\) and kills graded invariants in \(C\). Indeed \(F^2\) gains at least \(6b\). Compose it on the left by \(F\) for the image assertion, and on the right for the kernel assertion. This completes the induction. The input \(\delta_0=1\) lies in \(C\), so
\[
 M^b\delta_0=-u^{2b}+\text{an invariant error relative to }B^b\text{ of order }\ge3b+1
                  +\text{terms of order }\ge4b .
\]
More precisely the invariant error is \((M^b-B^b)\delta_0\). The higher remainder is \(B^b+u^{2b}\).

## Returning to the cell coordinate

Here a loss of two degrees is possible, so ordinary total degree alone would fall short. On a coset \(Y=y_0+3K\), put \(Z_0=\sqrt{1-3y_0^2}\). Then
\[
 W=\text{constant}+U+3(d-cy_0/Z_0)K-3cU^2/(2Z_0)+9\Phi(U,K)
\]
with \(\Phi\) integral restricted analytic. Give \(U,K\) weights one and three. In the output use \(t_1\) equal to the difference of the two quarter translations, as for \(u\). On a fixed coset the leading pushforward of \(u^i v^{3j}\) translated to that coset is
\[
 t_1^{i+3j}(d-cy_0)^j
\]
with coefficients interpreted modulo three. To see the estimate, the affine part gives this substitution directly on translations. The nonlinear \(3U^2\) term has index-\(l\) Mahler degree at most \(2l<3l\) for \(l>0\). For \(9\Phi\) the degree is strictly below \(9l\). Indeed digit zero of \(\Phi\) has weighted degree at most eight. Digit \(i>0\) from lower digits has degree at most \(4(3^i-1)\), and the linear dependence on the new digits contributes at most \(3\cdot3^i+8<9\cdot3^i\). Lucas and the binomial product expansion give strict loss relative to the affine top degree for every nonlinear term.

Writing \(v^j=v^r(v^3)^k,\ 0\le r\le2\) decomposes the remaining low digit into a combination of translates. Thus the pushforward can lose at most two degrees. For \(b\ge3\) the order-\(4b\) remainder cannot affect the readout modulo \(t_1^{3b}\). In the invariant error only its homogeneous part \(g\) at degree \(3b+1\) with exponents \(3k+2\) of \(v\) could contribute. The translates from \(v^2=L^{1/2}+L^{-1/2}-2\) have coefficient one in all three cosets. Their possible coefficient at degree \(3b-1\) is the sum over those cosets of \(\partial_v^{[2]}g(1,v)\) evaluated at \(v^3=d-cy_0\). This derivative is a polynomial in \(v^3\), invariant under \(v\mapsto v+1\) by graded invariance of \(g\). Its three values therefore sum to zero.

The term \(-u^{2b}\) places mass \(-1\) at each of \(U=0,\pm b/2,\ Y=0\). There \(Z\equiv1\bmod 9b\), so the three squares of the readout run through the three lifts modulo \(9b\), since \(x,z\) are units. For \(b=1\), \(Q\delta_0\) gives \(Y=0,\pm1/2\) with \(U=0\). The first point is killed by \(P\). On each of the other two, \(P\) runs through all \(U\bmod3\) with \(Y,Z\) unchanged modulo 3 and 9 respectively. The two copies give the required coefficient \(2=-1\). This completes the proposed argument.

The parts most in need of independent review are the filtered commutator induction and the low-digit loss in the last projection. The proof assumes normalized signed coordinates and coefficients in characteristic three. The [binary parity readout](grid_record_ternary_combo.md) uses a different coefficient field.

## Direct checks

The [replay](grid_record_ternary_trace.py) iterates the original two choices on every state and checks the trace and annihilation separately. The first three heights cover every mask by linearity. At heights four and five it uses two reproducible random masks each. A second computation walks the dual rows and measures the first residual order after subtracting the three leading shifts in the finite ring with each variable truncated at \(3b\).

| \(h\) | \(b\) | States | Masks checked | First residual order |
|---:|---:|---:|---:|---:|
| 1 | 1 | 9 | 3 | 4 |
| 2 | 3 | 81 | 9 | 10 |
| 3 | 9 | 729 | 27 | 28 |
| 4 | 27 | 6,561 | 2 | 82 |
| 5 | 81 | 59,049 | 2 | 244 |

One low-priority thread used 0.38 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_trace.py
~~~
