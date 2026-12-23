# A trace matrix from the ordinary elliptic family

## Statement · 2026-12-19

For \(q=2^n\), \(n\ge1\), and \(a\in\mathbb F_q^*\), let
\(x_a=q+1-\#E_a(\mathbb F_q)\) for
\(E_a:y^2+xy=x^3+a\). Let \(\alpha_a\) be the odd root
of \(X^2-x_aX+q\) over \(\mathbb Z_2\). It lies in
\(1+4\mathbb Z_2\). Use the completed group ring over
\(\mathbb F_2\) with \([5]=1+z\), so
\([5^c]=(1+z)^c\) for \(c\in\mathbb Z_2\). Include the
formal value \(\alpha_0=1\). This gives the multiplicative
version of the [corrected trace sum](quadratic_line_radius_strip_singular_grid_alltheta.md).

There is one series \(B(X)=\sum_{r\ge0} b_r X^r\) over
\(\mathbb F_2[[z]]\), independent of \(n\), such that
\[
 F_n=\sum_{a\in\mathbb F_q}[\alpha_a]=\operatorname{tr}(M^n),
 \qquad M_{ij}=b_{2i-j}\quad(i,j\ge1),\qquad b_r=0\ (r<0).
\]
With \(E(X)=\exp(\sum_{\ell\ge0} X^{2^\ell}/2^\ell)\)
the Artin–Hasse exponential, all coefficients satisfy
\[
              b_r\equiv z^r [X^r]E(X)\pmod{z^{r+1}}
                 \quad(r\ge0),
\]
where the coefficient on the right is reduced modulo two.
In particular \(b_0=1\). Replacing \(M_{ij}\) by
\(z^{j-i}M_{ij}\) leaves traces of powers and principal
minors unchanged and makes every row \(i\) divisible by
\(z^i\). The proof below determines the leading terms
without assuming the higher coefficients of the tower.

## Compatible halves and the point at zero

Work over \(K=\mathbb F_2(A)\) with the generic curve \(E_A\).
Over its algebraic closure this ordinary curve has a cyclic
group of geometric points of order dividing \(2^j\), of size
\(2^j\). Choose generators \(P_j\) with \(2P_{j+1}=P_j\).
For \(d=A^{1/4}\), the point \((d,d^2)\) doubles to the
unique nonidentity point of order two by
\(x(2P)=x(P)^2+A/x(P)^2\). We can take it as \(P_2\).
Its coordinates are purely inseparable over \(K\), so Galois
fixes \(P_2\). The scalar action on the compatible generators
therefore lies in \(1+4\mathbb Z_2\). Write it as \(5^\chi\)
for the additive character \(\chi\) with values in \(\mathbb Z_2\).

Set \(u_1=0,\ u_j=x(P_j)^{2^j}\) for \(j\ge2\).
Raising the doubling formula to the \(2^j\)-th power gives
\[
          u_2=A,\qquad u_{j+1}^2+u_j u_{j+1}=A^{2^j}.
\]
These coordinates are separable over \(K\). Since an abscissa
determines the point up to sign and \(-1\ne1\bmod4\), the
stabilizer of \(u_j\) fixes \(P_j\). Thus
\(K_j=K(u_j)\) is the cyclic field cut out by
\(\chi\bmod 2^{j-2}\). Each preceding \(u_j\) can be
recovered from \(u_{j+1}\) by the displayed equation.

The next layer has an integral Artin–Schreier presentation
\[
 f_j=u_j+u_{j-1},\qquad s_{j+1}^2+s_{j+1}=f_j,\qquad
 u_{j+1}=u_j s_{j+1}^2 .
\]
Indeed \(A^{2^{j-1}}/u_j=f_j\), so \(u_{j+1}/u_j\)
has Artin–Schreier image \(f_j^2\). Adding \(f_j\)
to that ratio gives \(s_{j+1}\). These monic equations
with derivative one are étale over the entire affine line.
Above \(A=0\) every \(u_j\) is zero, and at each layer both
values of \(s_{j+1}\) are rational. This proves the splitting
at zero responsible for the formal term.

At any \(a\ne0\) the recursions describe all the compatible
abscissas, since each nonzero \(u_j\) gives two distinct
successors and the earlier coordinates are determined by
the last one. The action by odd multiplication on the
generators specializes with them. Indeed multiplication on
the smooth curve descends to the abscissa line modulo sign,
and odd multiplication sends every point of exact order
\(2^j\) to another of that order. The arithmetic Frobenius
raising coordinates to \(q\) acts on the compatible points
by the unit root of its polynomial \(X^2-x_aX+q\).
This follows by applying the Frobenius endomorphism equation
to the points at each level. The scalar is odd and fixes
the chosen point of order four. Hence this specialization
has \(5^{\chi(\operatorname{Frob}_q)}=\alpha_a\), including
extensions of the field of definition of \(a\).

## Computing every break at infinity

At the place over infinity in \(K_j\) use normalized
integer valuation \(v_j\). We show by induction that it is
unique and totally ramified with
\[
 e_j=[K_j:K]=2^{j-2},\quad v_j(u_j)=-e_j^2,\qquad
 D_j=e_j-1+(e_j^2-1)/3
\]
for the different exponent \(D_j\) over \(K\).
These hold at \(j=2\). Write \(e=e_j\). At the next
step \(v_j(f_j)=-e^2\), since the preceding coordinate
has smaller pole or is zero. Differentiation of the doubling
equation gives \(du_{j+1}/u_{j+1}=du_j/u_j=dA/A\).
Thus \(df_j=f_j\,dA/A\). In a local uniformizer the order
of \(dA/A\) is \(D_j-e\), since \(1/A\) is a base
uniformizer and its differential has order \(D_j\).

In characteristic two the leading term of the differential
detects the largest odd pole in the Laurent expansion. For
\(f_j\) this odd pole has order
\[
                 L=e^2-D_j+e-1=(2e^2+1)/3 .
\]
It exceeds \(e^2/2\). Removing an even pole of order \(2r\)
by an Artin–Schreier coboundary introduces a pole of order
at most \(r\). Hence the pole of order \(L\) survives and
is the leading pole after reduction. In particular this
quadratic step is totally ramified with break \(L\) and
different exponent \(L+1\). To see this directly, a root
of the reduced equation has valuation \(-L/2\) in base
units. Multiplying it by the \((L+1)/2\)-th power of a base
uniformizer gives an upstairs uniformizer whose difference
from its conjugate has upstairs order \(L+1\).

Transitivity gives \(D_{j+1}=2D_j+L+1\), the stated
formula at \(2e\). The original \(s_{j+1}\) has upstairs
valuation \(-e^2\) by its equation, so \(u_{j+1}\) has
valuation \(-4e^2\). This closes the induction. The
successive quadratic breaks are \(1,3,11,43,\ldots\).

The conductor–discriminant formula now gives the upper
breaks directly. Going from \(K_j\) to \(K_{j+1}\) adds
\(e\) faithful characters of the cyclic group of size
\(2e\). Their conductor exponents coincide and sum to
\(D_{j+1}-D_j=e^2+e\). Thus the conductor exponent at
level \(m=j-1\), with group of order \(2^m\), is
\(1+2^{m-1}\). The largest upper break is \(2^{m-1}\).

## Reduced Witt vector

Write \(\widehat A\) for the Teichmüller vector of \(A\).
Artin–Schreier–Witt theory on the rational function field
gives a reduced vector representing the character,
\[
              g(A)=\sum_{i\ge1,\ i\ {\rm odd}} c_i\widehat A^{\,i},
              \qquad c_i\in\mathbb Z_2,\qquad c_i\longrightarrow0 .
\]
Only infinity contributes poles because all finite places
are unramified at every level. The constant vanishes by
splitting at zero. Choose the sign of the representative so
that for \(\mathrm{Fr}(y)-y=g\), with Witt Frobenius
\(\mathrm{Fr}\), one has \(\sigma y-y=\chi(\sigma)\).
The standard form and conductor formula are in Kosters and
Wan, Lemma 5.8 and Propositions 4.14 and 5.9.
[On the arithmetic of \(\mathbb Z_p\)-extensions](https://arxiv.org/abs/1607.00523)

The largest upper break at level \(m\) is therefore
\[
       \max_{i:\ v_2(c_i)<m} i\,2^{m-1-v_2(c_i)}=2^{m-1}.
\]
Taking \(m=1\) gives \(c_1\) odd. Taking
\(m=v_2(c_i)+1\) at any nonzero coefficient gives
\[
               2^{v_2(c_i)}\ge i ,
\]
with strict inequality for every odd \(i>1\).
At \(a\in\mathbb F_q\), telescoping the Witt equation
under \(n\) applications of Frobenius gives
\[
       \chi(\operatorname{Frob}_q)
       =\sum_{i\ {\rm odd}} c_i\sum_{\ell=0}^{n-1}
                                       \widehat a^{\,i2^\ell}.
\]
Here \(\widehat a\) lies in the unramified Witt ring of
\(\mathbb F_q\). The inner sum belongs to \(\mathbb Z_2\).
The sign above uses arithmetic Frobenius and the difference
\(\sigma y-y\) explicitly. [Kosters and Wan, Remark 5.11](https://arxiv.org/pdf/1607.00523#page=29)

## Splitting and the positive-index matrix

The product
\[
      E(X)=\prod_{d\ge1,\ d\ {\rm odd}}
                   (1-X^d)^{-\mu(d)/d}
\]
follows by taking formal logarithms and shows integrality
over \(\mathbb Z_2\). For each \(i\) choose the unique
\(\pi_i\in z\mathbb Z_2[[z]]\) with
\(E(\pi_i)=(1+z)^{c_i}\). It exists since \(E(X)-1\)
has linear coefficient one. For \(c_i\ne0\), reduction
modulo two gives \(\operatorname{ord}_z\bar\pi_i=2^{v_2(c_i)}\)
by the first nonzero bit of \(c_i\). Take \(\pi_i=0\)
for \(c_i=0\). Define
\[
                 B(X)=\prod_{i\ {\rm odd}}
                           \overline E(\bar\pi_i X^i).
\]
For \(i=1\), \(\bar\pi_1=z+O(z^2)\). Every other factor
contributes only terms whose \(z\)-degree strictly exceeds
their positive \(X\)-degree. This proves the claimed congruence
for every \(b_r\) and gives convergence after substituting
field elements for \(X\).

For each \(i\), the formal logarithm in characteristic zero
gives
\[
 \prod_{\ell=0}^{n-1}E(\pi_i\widehat a^{\,i2^\ell})
       = E(\pi_i)^{\sum_{\ell=0}^{n-1}\widehat a^{\,i2^\ell}} .
\]
Indeed the powers \(2^r\) in the logarithm simply cycle
the inner conjugates. Reduce this identity modulo two and
multiply over \(i\). The result is
\([\alpha_a]=\prod_{\ell=0}^{n-1}B(a^{2^\ell})\), also
valid at zero.

Summing over \(a\) kills the constant term since \(q\) is
even. A tuple of nonnegative exponents \(t_0,\ldots,t_{n-1}\)
contributes precisely when
\[
         \sum_{\ell=0}^{n-1}2^\ell t_\ell=(2^n-1)k_0,\qquad k_0>0.
\]
Such a tuple has unique cyclic positive indices given by
\(t_\ell=2k_{\ell+1}-k_\ell,\ k_n=k_0\). Indeed each cyclic
rotation of the weighted sum is still divisible by \(2^n-1\),
and the successive quotients satisfy these equations.
Conversely the equations telescope to the displayed sum.
The resulting products \(\prod_\ell M_{k_{\ell+1},k_\ell}\)
are exactly the terms of the trace. Each has order at least
\(\sum_\ell t_\ell=\sum_\ell k_\ell\). This justifies finite
truncation at each precision, and gives the row bound in
the statement after conjugating by the diagonal powers of \(z\).

The leading matrix controls low-order cancellations. The
conductor bound alone gives neither the higher Witt coefficients
nor a price for a full residue query at the production depth.
