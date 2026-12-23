# Shortest vectors and the remaining inverse bits

The shortest-vector construction reduces the leading coefficient
to at most **23,170**. Each primitive reduced form at that stage has
exactly \(2^{166096403}\) distinct lifts. Every lift passes the
determinant and inner-product tests modulo every finite modulus if
the vector sizes are unrestricted.

Even with the [inverse-pair screen's](proth_eta_moments.md) size and
residue conditions, fixing **100 million bits** of the inner product
leaves at least \(2^{66096338}\) distinct pairs per reduced form in
the selected label's frequency bin. At most \(2^{11073094}\) can
satisfy the full inverse condition. This quantifies the cost of
enumerating the remaining pairs individually. Direct summation with
cancellation or a test using the full equation remains open.
[Lightweight replay](proth_eta_lattice.py)

## The small form

Use \(r=166096403,\ M=2^r,\ W=2M^2,\ H=3\cdot2^{26}\).
Fix a surviving \(h=2+3t<H\), let \(D=2h\), and put
\(n=1+Wh=1+DM^2\). Thus \(4\le D<2^{29}\), and \(n=17\bmod24\)
is nonsquare. Write \([a,2t,b]\) for the form with Gram matrix
\((\begin{smallmatrix}a&t\\t&b\end{smallmatrix})\).

For a factorization \(n=ab,\ 1<a<b\), the lattice
\(s=-Mc\bmod a\) has basis \((a,0),(-DM,-1)\).
In these coordinates \((c^2+Ds^2)/a\) has Gram matrix
\[
 G_0=\begin{pmatrix}a&-DM\\-DM&Db\end{pmatrix},\qquad
 \det G_0=D .
\]
It is primitive since \(\gcd(a,2DM)=1\). Proper reduction gives
\([k,2t,\ell]\) satisfying
\[
 |2t|\le k\le\ell,\qquad k\ell-t^2=D,\qquad
 \gcd(k,2t,\ell)=1,\qquad
 k\le\left\lfloor 2\sqrt{D/3}\right\rfloor\le23170.
\]
Here \(k\) is the minimum, so a shortest vector gives
\(c^2+Ds^2=ka\). The bound follows from \(D\ge3k^2/4\).
We use the usual Gauss reduction theorem for positive definite binary
forms, taking \(t\ge0\) if \(|2t|=k\) or \(k=\ell\)
(Cox, *Primes of the Form \(x^2+ny^2\)*, §2). Proper equivalence
uses determinant-one integral changes of basis.

The original pair has more information than \(k\). In \(G_0\) take
\(X=(1,0)^T,\ Y=(b,M)^T\). After any proper basis change, with
new Gram matrix \(G\) and corresponding coordinates, one still has
\[
 Q(X)=a,\quad Q(Y)=b,\quad X^T GY=1,\quad
 \det(X,Y)=M,\qquad Q(V)=V^TGV . \tag{1}
\]
Conversely the Gram determinant gives \(ab=DM^2+1\) from (1).
Thus every proper pair corresponds to the reduced form \([a,2,b]\)
of determinant \(DM^2\), with \(2<a<b\). Every reduced form of this
determinant and middle coefficient \(+2\) gives such a pair.

## Exactly \(M\) lifts per reduced form

Normalize the basis of each reduced form so
\(G=\operatorname{diag}(1,0)\bmod2\).
If \(k\) is even, \(t\) is even and \(\ell\) odd, so swap the axes
with one sign change. If the resulting off-diagonal entry is odd,
subtract the first basis vector from the second. The determinant is
even, so these steps give the claimed normalization.

An index-\(M\) sublattice with an odd norm contains a vector with
odd first coordinate. Since it contains \(M\mathbf Z^2\), it equals
one of
\[
 \Lambda_u=\langle(1,u)^T,(0,M)^T\rangle,\qquad u\bmod M .
\]
Each restriction is primitive. It has an odd norm and at every odd
prime the change of lattice is invertible. Conversely take a primitive
form of determinant \(DM^2\), put its odd diagonal entry first,
and shear the second basis vector to make the off-diagonal entry
divisible by \(M\). The determinant forces the second diagonal entry
to be divisible by \(M^2\). Dividing the second vector by \(M\)
recovers a primitive integral Gram matrix of determinant \(D\).

To see why different lifts stay distinct under proper equivalence, put
\[
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad \Omega_G=JG .
\]
One has \(\det(V,\Omega_G V)=Q(V)\).
Thus \(\Lambda_u+\Omega_G\Lambda_u=\mathbf Z^2\), since its index
divides both \(M\) and the odd norm of \((1,u)^T\).
An oriented isometry \(A\) of two restrictions extends rationally
with \(\det A=1,\ A^TG'A=G\), so
\(A\Omega_G=\Omega_{G'}A\). It therefore identifies the two ambient
integer lattices. Their reduced classes agree.

Within one ambient form the only proper automorphisms are \(\pm I\).
Indeed in an oriented orthonormal basis an isometry is a rotation,
so in the original coordinates it is
\(\cos\theta\, I+\alpha JG\) with \(\alpha=\sin\theta/\sqrt D\).
Its two off-diagonal entries and the difference of its diagonal
entries imply \(\alpha\in\mathbf Z\) by primitivity. Since \(D>1\)
one has \(|\alpha|<1\). Both \(\pm I\) preserve each slope \(u\),
proving distinctness.

## Local solvability on every lift

For any modulus \(L>1\) and any slope \(u\), choose
\(X=(1,u+Mv)^T\) so \(a=Q(X)\) is a unit modulo \(L\).
It is odd automatically. At each odd prime dividing \(L\), the
polynomial \(Q(1,u+Mv)\) in \(v\) is nonzero of degree at most two
by primitivity, and \(M\) is a unit. Avoid its roots and combine
the choices by CRT. Now
\[
 Y=(0,M)^T+wX,\qquad
 X^T GY=X^TG(0,M)^T+wa
\]
allows \(X^TGY=1\bmod L\) while keeping the determinant exactly \(M\).
This also gives \(Q(X)Q(Y)=n\bmod L\). These are existence statements
before specifying either norm. An individual proposed factor \(a\)
can of course be checked by division.

## Imposing the actual size and frequency conditions

Let \(p=69206017\), the [moment field prime](proth_eta_moments.md).
Every surviving \(n\) is coprime to \(p\). For \(1\le j\le r-107\) put
\[
 L=3p\,2^j,\qquad B=2^{\lfloor(r-j-59)/2\rfloor}\ge 2^{24}.
\]
In **each** normalized base class there are at least \(B^2/64\)
distinct lifts and distinct pairs of norms \(a,b\) satisfying
\[
 \begin{gathered}
 \det(X,Y)=M,\qquad X^TGY=1\bmod L,\\
 2^{30}<a<b<W/4,\qquad a<2^{166096418},\qquad ab\le WH,\\
 ab=n\bmod 3p,\qquad ab=1\bmod 2^{j+1}.
 \end{gathered} \tag{2}
\]
These pairs satisfy the graph's interval test because its six-bit
lower endpoint for \(a\) is at most \(a\). They have the selected
bin modulo \(p\) and the required product residue 2 modulo 3.

Choose primitive \(X=(x,y)^T\) with \(1\le x\le B\) odd,
\(2^{16}\le y\le B\), and \(Q(X)\) coprime to \(3p\).
To count such choices first restrict to \(x\) coprime to \(6p\).
There are at least \(B/3-B/p-2\ge5B/16\) possibilities.
For each, \(Q(x,y)\) excludes at most two residues of \(y\) modulo
each of 3 and \(p\), leaving at least
\(B/3-2(B/p+1)-2^{16}-1\ge5B/16\).
A nonprimitive pair shares an odd prime factor at least 5. Bounding
by all odd \(q\ge5\), the number removed is at most
\[
 \sum_{\substack{5\le q\le B\\q\ {\rm odd}}}
 \left(\frac{B}{2q}+\frac12\right)\frac{B}{q}
 \le \frac{B^2}2\left(\frac1{25}+\frac1{10}\right)
       +\frac B2(1+\log B).
\]
The sum of inverse squares uses the first term and the integral
of \((2x+1)^{-2}\) from 2 to infinity. Subtracting from
\(25B^2/256\) leaves more than \(B^2/64\) choices.

In reduced coordinates the norm is at least half the sum of coordinate
squares since \(|2t|\le k\le\ell\). Both diagonals are at most \(D\)
since \(\ell=(D+t^2)/k\), with \(t=0\) if \(k=1\).
The normalization only swaps axes with a sign or replaces \(x\)
by \(x-y\) before such a swap. Hence
\[
 2^{31}\le y^2/2\le a=Q(X)\le4DB^2< M/L ,
\]
where \(4D<2^{31}\) and \(3p<2^{28}\).
Distinct primitive choices give distinct slopes \(y/x\bmod M\)
since their pairwise determinants have magnitude below \(M\) and
parallel positive primitive vectors coincide.

By primitivity choose \(Y_0\) with \(\det(X,Y_0)=M\). Replace it
by \(Y=Y_0+wX\) so \(\delta=X^T GY=1\bmod L\), then center
\(\delta\) by multiples of \(aL\). Thus
\[
 |\delta|\le aL/2<M/2,\qquad
 ab=DM^2+\delta^2<W(h+1/8)<WH .
\]
Consequently \(b>a\) and \(b<WH/a<W/4\).
The smaller norm is the minimum of the lift, since every nonparallel
vector there has squared norm at least \(DM^2/a>a\) by the determinant
bound. Also \(\delta^2=1\bmod 2^{j+1}\) since \(\delta\) is odd.
This gives (2). The pair \(a,b\) determines \(\delta^2\), and
\(\delta=1\bmod3\) fixes the sign. Equal pairs would therefore
give equal oriented Gram matrices on the two lifts, already excluded.

The full inverse condition \(ab=1\bmod W\) forces \(\delta=1\),
since \(0<\delta^2<W\). The [trial sieve](proth_eta_band.md)
ensures every prime divisor of \(n\) exceeds \(2^{30}\). Thus
\(\Omega(n)\le11073094\) counting multiplicities, since
\(n<2^{332192835}\), and at most
\(\tau(n)\le2^{\Omega(n)}\le2^{11073094}\) pairs can be genuine.

| Bits \(j\) of the inner product | Lower bound in (2) per base class |
|---:|---:|
| 64 | \(2^{166096274}\) |
| 100,000,000 | \(2^{66096338}\) |
| 155,000,000 | \(2^{11096338}\) |

## Replay

Run `python3 -B proth_eta_lattice.py` with standard Python. On 56 cases
with \(h=2,5,\ldots,41\) and \(r=2,\ldots,5\), all 2,700 lifts
matched independent enumeration of primitive reduced forms and passed
the local construction. Middle coefficient \(+2\) gave exactly the
61 proper pairs from direct division across 37 composites. At
\(r=122,\ j=8\), all 558 sampled pairs met (2) and failed the
full inverse condition. The large exponents above use integer
arithmetic on the bit lengths.
