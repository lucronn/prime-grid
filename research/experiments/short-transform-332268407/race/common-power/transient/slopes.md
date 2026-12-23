# All positive slopes and the next two prefixes

Use the [character coordinate](proof.md) and \(\mathscr A=\mathbf F_2[[z]]\).
Let \(M\) denote the restriction of \(\mathcal U\) to
\(x\mathscr A[[x]]\), with \(x=zt\). There are pairwise orthogonal
rank-one idempotents \(Q_i\) and series \(\lambda_i\) satisfying
\[
 M Q_i=Q_i M=\lambda_i Q_i,\quad \nu_z(\lambda_i)=i,\qquad
 M^b=\sum_{i=1}^J\lambda_i^b Q_i+O(z^{(J+1)b})\quad(b\ge1). \tag{1}
\]
This holds for every finite \(J\ge1\). Thus after \(166096390\)
or more sections, modulo \(z^{2^k}\), at most three of these
directions survive for \(k=29\) and at most six for \(k=30\).
The modes require long power series.

## Leading terms of the ratio

Recall \(W=\sum_r z^r B_r\), \(R=W/W^{[2]}=\sum_j R_j(z)t^j\).
Put \(r_j=[z^j]R_j(z)\). We have
\[
 \sum_{j\ge0} r_j v^j=1+\sum_{a\ge0} v^{2^a}. \tag{2}
\]

To prove this, take the weight filtration of the character proof,
doubling the weights so \(t\) has weight 2 and \(h_j\) weight \(2^j\).
To evaluate a component of top weight \(w\), substitute \(t=y^2\)
and \(h_j=y^{2^j}\) and take the coefficient of \(y^w\).
This respects reductions of \(h_j^2\) because the leading parts
of both sides agree under this substitution. In particular \(H_s\)
has top coefficient 1 at weight \(s\).

For \(D=2^k>r\) we have
\(B_r=\sigma_5^r(\sigma_5+1)^{D-1-r}W_k\).
Here \(\sigma_5\) preserves leading parts, and \(W_k\) has leading
part \(H_{D-1}\) at weight \(D-1\). We compute all the differences
in the associated graded ring before scalar evaluation, because
different terms of equal weight can transform differently.
The leading square relations give
\(h_0^2=t\) and \(h_j^2=t^{2^j}\) for \(j\ge1\).
Thus the leading part of \(H(b)\) over this ring is
\[
 H_{\rm top}(b)=\prod_{j\ge0}(1+h_j b^{2^j}),\qquad
 H_{\rm top}(b)^2=(1+t b^2)^{-1}.
\]
The leading difference operator, from weight \(s\) to \(s-1\), is
\(\partial H_s=\sum_{i\ge0}t^i H_{s-1-2i}\), extended
\(\mathbf F_2[t]\)-linearly and with \(H_s=0\) for negative indices.
This follows directly from \(b H_{\rm top}^3\). Consequently
\[
 \partial^{D-1-r}H_{D-1}
    =[b^r] H_{\rm top}(b)(1+t b^2)^{-(D-1-r)}.
\]
After scalar evaluation, the desired top coefficient is
\[
 [b^r](1+b)^{-1-2(D-1-r)}
   =[b^r](1+b)^{2r+1}=\binom{2r+1}{r}\bmod 2.
\]
The last equality uses \((1+b)^{2D}=1+b^{2D}\).
By Lucas this equals 1 precisely for \(r=2^a-1\), including \(r=0\).

In the ratio identity \(R W^{[2]}=W\), take the leading coefficient
of weight \(2r\) at \(z^r\). The right side contributes only at
\(r=0\). The resulting product on the left is
\((\sum r_j v^j) C(v)\) where \(C(v)=\sum_{a\ge0}v^{2^a-1}\)
is the Catalan series modulo two. Since \(C=1+v C^2\),
\(1/C=1+v C\), proving (2).

## All leading principal minors

The entry \(M_{i,j}\) has order at least \(i\) and
\(z^{-i}M_{i,j}\bmod z=r_{2i-j}\), with negative indices zero.
Every leading principal minor of \((r_{2i-j})_{i,j\ge1}\) is 1.
Indeed for an \(N\)-term vector write its polynomial as
\(v^2 a(v^2)+v b(v^2)\). With \(d=\lfloor N/2\rfloor\) we have
\(\deg a<d\) and \(\deg b< N-d\). Vanishing of the first \(N\)
output coefficients means
\[
 r(v) a(v)+ b(v)\equiv0\bmod v^N,\qquad r(v)=\sum r_jv^j,
\]
by taking the positive even coefficients and using
\(r(v)=r(v^2)+v\). The last \(d\) equations have matrix
\((r_{N-2d+1+i+j})_{0\le i,j<d}\) on the reversed coefficients
of \(a\). These are the Hankel matrices of the Catalan numbers
\(C_{i+j}\) and \(C_{i+j+1}\), respectively, reduced modulo two.

Both determinants are 1 over the integers. Split a Dyck path of
length \(2(i+j)\) after \(2i\) steps and reverse its second half.
The two partial nonnegative walks have lengths \(2i,2j\) and
the same even ending height \(2h\). Their counts form a lower
unit triangular matrix indexed by \(i,h\), so the Hankel matrix
is its product with its transpose. For \(2(i+j+1)\) use lengths
\(2i+1,2j+1\) and heights \(2h+1\). This proves the assertion,
and hence \(a=b=0\).

## Successive one-dimensional projections

At step \(s\), the remaining matrix \(M_s\) on indices \(i\ge s\)
has row \(i\) divisible by \(z^i\). Its row-normalized residue
matrix has all leading principal minors 1. Initially this is the
matrix just computed. Then \(z^{-s}M_s\) modulo \(z\) has only
the first row and pivot 1. The projection argument in the
[one-direction proof](proof.md) gives an eigenvalue
\(\lambda_s=z^s(1+O(z))\). Normalize the corresponding eigenvector
to \((1,u)^\top\). Component \(u_i\) is divisible by \(z^{i-s}\)
by the eigenvector equation. With
\(M_s=\left(\begin{smallmatrix}a&b\\c&F\end{smallmatrix}\right)\),
changing the first basis vector to the eigenvector gives
\[
 \begin{pmatrix}\lambda_s&b\\0&F-u b\end{pmatrix}.
\]
For \(i>s\), \(u_i/z^{i-s}\equiv c_i/z^i\bmod z\) by the same
equation. Thus \(M_{s+1}=F-u b\) has the required row orders,
and its normalized leading matrix is exactly the Schur complement
at the first pivot, which preserves the minor property.
The row \(b\) can be cleared by an integral upper triangular
basis change using \(b(\lambda_s I-M_{s+1})^{-1}\), since
\(b\) is divisible by \(z^s\) and \(\lambda_s^{-1}M_{s+1}\)
by \(z\). These operations are well defined on power series.
The initial rows have finite support, and each new row modulo
any fixed \(z\)-precision uses finitely many coordinates by the
convergent geometric inverse. Repeating for \(s=1,\ldots,J\)
gives a block diagonal form with a last block divisible by
\(z^{J+1}\). Conjugating back proves (1).

In particular, on unrestricted scaled positive inputs modulo \(z^D\)
the exact binary rank of \(M^b\) is
\[
 \sum_{i=1}^{\lfloor(D-1)/b\rfloor}(D-ib).
\]
Indeed each surviving line maps onto the ideal generated by \(z^{ib}\)
and the last block vanishes. This measures the transfer before the
special input and final scalar extraction.

## Including all shifts at levels 29 and 30

Take \(m=332192808,\ A=m/4+7,\ n=m-2A\), and put \(B=m-k-1\).
Use \(J=3\) for \(k=29\) and \(J=6\) for \(k=30\).
Let \(F\) be \(U^{k+1}\mathcal L V_k\) divided by \(W\), given by
(4) in the [character proof](proof.md). Let \(G\) be the analogous
quantity including the shifts \(1\le a\le\lfloor k/2\rfloor\)
in the input. Both profiles are in \(\mathscr A[[x]]\), as proved
there. Write \(G=gP+G_+\), where \(g=G(0)\) and \(G_+\) has zero
constant. The contribution of these low shifts after all sections,
divided by \(W\), is
\[
 gP+\sum_{j=1}^J\lambda_j^B Q_j G_+\pmod{z^D}
\]
since \((J+1)B\ge D\).

Set \(a_0=\lfloor k/2\rfloor+1\), \(\epsilon=2a_0-k-1\) and
\(R_*=A-a_0\). Let \(X\) denote multiplication by \(x\) and
\(L=2R_*+\epsilon=2A-k-1\).
The remaining contribution, divided by \(W\), is
\[
 \boxed{\displaystyle
 z^{-1}\sum_{j=1}^J\lambda_j^n Q_j X\,\mathcal U^\epsilon
 \left(\sum_{r=0}^{R_*}\lambda_j^{2(R_*-r)}
                    \mathcal U^{2r}\right)F .} \tag{3}
\]
Indeed at \(a=a_0+r\) the pre-shift time is \(\epsilon+2r\)
and the post-shift time \(n+2(R_*-r)\). Apply (1) to the latter
after multiplying by \(t=x/z\). The error vanishes even before
substitution since \((J+1)n-1\ge D\) in both cases.

The inner polynomial in (3) is scalar on the fixed line and on
each \(Q_i\) with \(i\le J\). At eigenvalue \(\mu\) the scalar is
\((\lambda_j^{2R_*+2}+\mu^{2R_*+2})/(\lambda_j^2+\mu^2)\),
using \((R_*+1)\lambda_j^{2R_*}\) at equality. On the remaining
positive block \(H\), the operator \(\lambda_j^{-1}H\) is integral
and divisible by \(z\). The polynomial there can be replaced in
(3) by
\[
 \lambda_j^{2R_*}(I-\lambda_j^{-2}H^2)^{-1}.
\]
Indeed the omitted tail, including all exterior factors, starts
at order at least \(j(n-2)+(J+1)(L+2)-1>D\) in both cases.
This removes the explicit sum over \(A\) shifts. Constructing the
eigenprojections and the inverse at high precision remains a
computational problem. The required number of modes in (1) for
a general input grows with \(2^k/b\).

The [finite check](slopes.py) derives \(R\) from Lambert sums.
It verifies 64 leading minors and checks the diagonalization and
power formula on every finite basis vector in three small examples.
It also compares (3), including the scalar geometric factors and
tail inverse, with direct iteration on a synthetic profile having
both fixed and positive parts. Run with Python 3 and the standard
library.
