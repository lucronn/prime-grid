# A sparse theta coordinate for the shifted disk

The binary map taking a particular inverse section to all 71,582,789
[disk labels](grid_parallel_pelldisk.md) has the form
\[
             J\longmapsto (1+\lambda^3)J(\lambda),\qquad
 \lambda(z)=\sum_{a>0}(z^{a^2}+z^{5a^2}).
\]
Both the input and the output require 8,947,849 packed bytes. The map
is triangular with ones on the diagonal. The remaining difficulty is
producing J, whose defining section has stride \(2^{332192808}\).
The [replay](grid_parallel_pelldisketa.py) proves the modular identity
by a finite check and tests the transform on small indices.

## Two unary series and a change of variable

All series below have binary coefficients unless a lift is specified.
Use \(z=q^{15}\), and define
\[
 R(z)=\sum_{\substack{a>0\\a^2\equiv1\bmod15}}z^{(a^2-1)/15},\qquad
 S(z)=\sum_{\substack{a>0\\a^2\equiv4\bmod15}}z^{(a^2-4)/15},\qquad
 U=qR(z),\quad V=q^4 S(z).
\]
Write \(D=R+zR'\) and \(T=zR^{15}\). For \(N=17+15k\equiv17\bmod240\),
the circle parity is
\[
 [q^N]\,(qU')U^{16}=[z^k]D R^{16}.
\]
Indeed, in a positive representation \(N=a^2+y^2\) with a odd,
\(4\mid y\) since \(N\equiv1\bmod8\). The squares of a and \(y/4\)
are both 1 modulo 3 and 5 since their sum is 2 modulo 15.
Thus \(qU'\) enforces the odd coordinate and \(U^{16}\) supplies
the other one by Frobenius.

Put \(d=z(S/R)^5\) and \(C(u)=1+u+u^2\). We obtain
\[
 \boxed{\displaystyle
 \lambda=\frac{d}{1+d},\quad
 \frac{D}{R}=(1+\lambda)^3,\quad
 T=\lambda(1+\lambda)^4 C(\lambda)^5,\quad
 \frac{z\lambda'}{\lambda}=1+\lambda^3 .}                     \tag{1}
\]
In particular the 15th-power map T is a degree-15 polynomial in a
series supported on two lists of squares.

## A modular identity with a finite certificate

The relation used in (1) is
\[
       (U^5+V^5)^3=UV(U^{10}+U^5V^5+V^{10}).                 \tag{2}
\]
Lift the series \(\sum_{a>0,\,3\nmid a}q^{a^2}\) to
\(f(\tau)=\eta(9\tau)^3/\eta(3\tau)\) with \(q=e^{2\pi i\tau}\).
The [Jacobi product and eta criterion](grid_run_octets.md) give its
reduction, weight one, level 9 and character \(\chi_{-3}\).
Take the projections of f to exponents 1 and 4 modulo 5 as integral
lifts of U and V. A projection at r equals
\(\tfrac15\sum_{j=0}^4 e^{-2\pi i rj/5}f(\tau+j/5)\).

Let \(\gamma=\left(\begin{smallmatrix}a&b\\c&e\end{smallmatrix}\right)
\in\Gamma_0(225)\), and let \(L_h\) denote translation by h.
Taking \(k\equiv j e^2\bmod5\) gives
\[
 L_{j/5}\gamma L_{-k/5}=
 \begin{pmatrix}
 a+jc/5 & b+(je-ka)/5-jkc/25\\
 c & e-kc/5
 \end{pmatrix}\in\Gamma_0(9).
\]
Its character is \(\chi_{-3}(e)\). Thus each projection is mapped by
the weight-one action to the projection at \(re^{-2}\bmod5\) times
that character. The two lifts are preserved or interchanged.
Holomorphy at all cusps follows by rational translation of f, which
sends rational cusps to rational cusps.

Multiply the lift of the right side of (2) by the cube of the
weight-one theta series \(\sum_{a,b\in\mathbb Z}q^{a^2+ab+b^2}\),
of level 3 and character \(\chi_{-3}\). Its reduction is one by sign
pairing. Both lifted sides are now symmetric forms of weight 15 on
\(\Gamma_0(225)\) with the same character. The square of their
difference has trivial character and weight 30. The index is
\(225(1+1/3)(1+1/5)=360\), so the Sturm bound is 900.

Dividing (2) by \(q^{15}\) gives the check
\[
 (R^5+zS^5)^3=RS(R^{10}+zR^5 S^5+z^2 S^{10}).
\]
The replay builds R and S directly from the squares and multiplies
binary polynomials through \(z^{8191}\). This verifies the congruence
for the squared difference past the Sturm bound, proving (2).

## From products to the sparse coordinate

Write \(E_j=\prod_{n>0}(1+z^{jn})\),
\(A=\prod_{n>0,\,n\equiv\pm1\bmod5}(1+z^n)\) and
\(B_5=\prod_{n>0,\,n\equiv\pm2\bmod5}(1+z^n)\).
The quintuple product yields
\[
                 R=E_1^2/A,\qquad S=E_1^2/B_5,\qquad D=E_1^8/A^{16}.
\]
For details, the binary quintuple product writes
\[
 \sum_{n\in\mathbb Z}p^{n(3n-1)/2}x^{3n}(1+xp^n)
 =(p,x,p/x\,;p)_\infty (px^2,p/x^2\,;p^2)_\infty,
\]
where \((a_1,\ldots,a_r\,;p)_\infty=\prod_{i=1}^r\prod_{j\ge0}(1+a_i p^j)\).
The choices \((p,x)=(z^{10},z^{-1}),(z^{10},z^3),(z^{40},z^8)\),
with prefactors z, 1, 1 respectively, give R, S, D. For example
\(R=\sum_n(z^{15n^2+2n}+z^{15n^2-8n+1})\), choosing the signs
of the square roots modulo 15. In the first product, the positive
factors at residues \(\pm1\bmod10\) give \(A/B_5^2\), those at
\(\pm8\bmod20\) give \(B_5^4\), and the multiples of ten give
\(E_5^2\). This is \(E_1^2/A\). For S interchange A and \(B_5\).
For D the eighth root has product \(E_5 A (B_5/A^2)=E_1/A^2\).

Dividing (2) by \(U^{15}\) now gives
\[
 Y=S/R^4=(1+d)^3/C(d),\qquad T=d/Y^5 .
\]
The odd powers in R are \(z S^4\) by writing the corresponding even
square root as \(2a\). Hence \(D/R=1+d/Y=1/(1+d)^3\).
Likewise \(zS'/S=1+1/Y\), since its even part is \(R^4\).
Consequently
\[
   \frac{zd'}d=1+\frac{d}{(1+d)^2},\qquad
   \frac{d}{(1+d)^2}=\frac{z E_5^5}{E_1}.
\]
The second identity follows from \(R(1+d)=A^4\), obtained by taking
the unique unit cube root in the formula for D/R.

The logarithmic derivative of \(d=z(A/B_5)^5\) also gives
\[
  \frac{zd'}d=1+\sum_{\substack{n>0\\(n,10)=1}}\frac{z^n}{1+z^n}.
\]
At a positive exponent \(2^a5^b v\), with \((v,10)=1\), the sum
counts the divisors of v modulo two. It is one exactly when v is a
square. Set \(u=d/(1+d)\), so \(u+u^2=d/(1+d)^2\). The unique
solution with constant zero adds all successive Frobenius powers
of the preceding sum, retaining exactly the terms with a even.
These are the squares and five times the squares. Thus \(u=\lambda\).
Substitution into T and D/R gives (1). The last identity in (1)
also follows from \(z\lambda'=\lambda+\lambda^4\) by removing the
even square roots.

## The remaining section

Take \(v(\lambda(z))=z\), \(L(u)=u/v(u)\) and
\[
                 H(u)=(1+u)^{98/15} C(u)^{14/3}.
\]
Unit powers with odd denominators are well defined in characteristic
two. The logarithmic Jacobian of \(u=\lambda(z)\) is
\((1+u)C(u)\). Applying formal residue substitution to \(D R^{16}\)
and using (1) gives
\[
 [z^k]D R^{16}=[u^k]H(u)L(u)^{k+17/15}.                     \tag{3}
\]
Indeed \(R^{15}=L(u)(1+u)^4 C(u)^5\), and the factor \(D/R\)
supplies \((1+u)^3\) before dividing by the Jacobian.

For the disk let \(B=2^{332192808}\), K be its shifted constant,
\(c=(K+B-17)/15\), and \(k=c+Bt\). Write \(\Lambda_{B,c}\)
for the operation taking coefficients at \(c+Bj\) to exponent j.
Define
\[
       J=\Lambda_{B,c}\left(H L^{(K+B)/15}\right).
\]
Frobenius in (3) gives \([u^t]J(u)L(u)^t\). Undoing the residue
substitution gives \([z^t]\,(1+\lambda^3)J(\lambda)\), as claimed.
Only \(0\le t<71582789\) is required. The finite inverse computation
in the replay uses triangular elimination and reaches 2,048 terms.
It supplies no evaluation of J at the full stride.

## A degree-five recursion for the inverse

Put \(e=zA(z^5)/B_5(z^5)\). Two successive scales admit one
rational parameter,
\[
  \lambda(z)=\frac{e+e^4+e^5}{1+e^5},\qquad
  \lambda(z^5)=\frac{e^5}{1+e^5}.
\]
The second identity follows from \(e^5=d(z^5)\). For the first,
\(\lambda(z)+\lambda(z^5)=\sum_{a>0,\,5\nmid a} z^{a^2}\).
Writing \(h=z^5\), the Jacobi triple products for the squares
of \(5n+1\) and \(5n+2\) over integral n give respectively
\[
       z E_5(h)^2 B_5(h)/A(h)^2,\qquad
       z^4 E_5(h)^2 A(h)/B_5(h)^2.
\]
Since \(1+d=A^5/E_1^2\), these are \(e/(1+e^5)\) and
\(e^4/(1+e^5)\). The formula for \(\lambda(z)\) determines e
by a quintic with simple root zero at \(\lambda=0\).

For \(u=\lambda(z)\) write \(e_j=e(z^{5^j})\). Taking the ratio
\(\lambda(z^{5^j})^5/\lambda(z^{5^{j+1}})\) and telescoping gives
\[
 L(u)=\prod_{j\ge0}
 \left(\frac{(1+e_j^3+e_j^4)^5}{(1+e_j^5)^4}\right)^{1/5^{j+1}}.
\]
Each unit power is well defined. The first term missed when keeping
\(0\le j<r\) lies at exponent \(3\cdot5^r\), since \(e_r\) starts
at \(u^{5^r}\) and the exponent denominator is odd. The tail
vanishes coefficientwise as r increases. This cutoff persists for
the full unit \(H L^{(K+B)/15}\) because \(K+B\) is odd.

The last index required in the original section is
\(c+B(71582789-1)\). Interval arithmetic places it between
\(3\cdot5^{143067665}\) and \(3\cdot5^{143067666}\).
Thus **143,067,666** levels suffice and are required for the full
prefix under this truncation rule. Determining just the selected
coefficients could require less precision.

## Arithmetic checks

The replay checked all product formulas and (1) through 8,192
coefficients. It compared (3) at 2,048 consecutive indices, with
128 circle counts at \(N=17\bmod240\) verified independently.
There were 62 odd counts, including all 56 FLINT primes. The six
composite marks were 5,537, 16,337, 16,577, 17,297, 28,577 and
29,057. The first is \(7^2\cdot113=49^2+56^2\). Reusing these
controls, the complete J calculation and final composition recovered
128 addresses for \((B,K)=(16,1)\) and eight for \((256,241)\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldisketa.py
~~~
