# Order tests for the tenth and fifth cyclotomic polynomials

## Short proof for a power of two

For \(X=2^m>4\), take either
\[
 N=X^4+\sigma X^3+X^2+\sigma X+1,\qquad
 \sigma=-1\ \ (\Phi_{10})\quad\text{or}\quad +1\ \ (\Phi_5).
\]
Choose an integer \(a\) of Jacobi symbol \(-1\bmod N\). Then
\[
 N\text{ is prime}\quad\Longleftrightarrow\quad
 a^{(N-1)/2}\equiv-1\bmod N.
\]

If \(N\) is prime, Euler's criterion gives the congruence. Conversely
\(N-1=X(X+\sigma)(X^2+1)\) has 2-part \(X\). The congruence forces the
order of \(a\) modulo each prime \(q\mid N\) to divide \(N-1\) and
fail to divide its half. Hence \(q\equiv1\bmod X\).

If \(N\) were composite, factor it as \((Xu+1)(Xv+1)\), with
\(1\le u\le v\). Comparing coefficients modulo \(X^2\) gives
\(u+v=kX+\sigma\) and \(uv=X^2+\sigma X+1-k\), with \(k\ge1\).
The discriminant \((k^2-4)X^2+2\sigma(k-2)X+4k-3\) is negative for
\(k=1\) and equals 5 for \(k=2\). Thus \(k\ge3\), and \(u\le X\)
since \(uv<(X+1)^2\). The pair \((X,u)\) lies on
\[
 F_\sigma(x,y)=x^2+y^2-kxy+\sigma(x-y)+1-k=0.
\]
The diagonal value \((2-k)y^2+1-k\) is negative, so \(u<X\).
Also \(k<X/u+1\le X+1\), since
\(X^2+u^2+\sigma(X-u)+1\le X^2+Xu+1<(X/u+1)(Xu+1)\).

In any positive solution replace the larger coordinate by the other
root of its quadratic. For \(x\) this is \(ky-\sigma-x\) and for
\(y\) it is \(kx+\sigma-y\). It is integral and strictly below the
unchanged coordinate by the diagonal inequality. A negative new root
would force the old coordinate to be at least \(k\), giving product
at most \(-k\). The product is \(z^2\pm z+1-k>-k\) for a positive
unchanged coordinate \(z\). Descent therefore reaches a zero coordinate.
The equation on that axis forces \(k=t^2+t+1\) for an integer \(t\ge1\),
using \(z^2-z+1=(z-1)^2+(z-1)+1\) if necessary.

Reducing the original equation modulo \(X\) gives
\[
 X\mid u^2-\sigma u+1-k
 =\left(u-t-\frac{1+\sigma}{2}\right)
  \left(u+t+\frac{1-\sigma}{2}\right).
\]
The factors differ by the odd number \(2t+1\), so one is divisible by
the entire power of two. Both integer roots \(z\) of
\(z^2-\sigma z+1-k=0\) have magnitude at most \(t+1<X\) by \(k\le X\).
As \(0<u<X\), this leaves \(u=z>0\) or \(u=X+z\) for \(z<0\).
The latter gives \(F_\sigma(X,u)=(2-k)Xu\ne0\). The former gives
\(X=ku-\sigma\), and explicitly
\[
 \begin{array}{c|c|c}
 \sigma & u & X\\\hline
 -1 & t & (t+1)(t^2+1)\\
 +1 & t+1 & t((t+1)^2+1)
 \end{array}
\]
In each expression the factor \(w^2+1\) must itself be a power of
two. It is odd and greater than one for positive even \(w\). For odd
\(w\) it is 2 modulo 8, forcing \(w=1\). The only case left is
\(\sigma=-1,t=1,X=4\), excluded by hypothesis. This proves the test.

Write \(A_i=a^{2^i}\bmod N\). A single chain supplies the four
values needed in either test.
\[
\begin{aligned}
\Phi_{10}:\quad & A_{4m-1}A_{2m-1}+A_{3m-1}A_{m-1}=0\bmod N,\\
\Phi_5:\quad & A_{4m-1}A_{3m-1}A_{2m-1}A_{m-1}=-1\bmod N .
\end{aligned}
\]
The two negative terms in the first exponent have been moved to the
other side using invertibility of \(a\). For \(X=4\), the first
criterion would accept \(N=205=5\cdot41\) with \(a=32\), so the
lower size condition matters.

## Extension to even bases with a small odd part

Set \(h=\operatorname{odd}(X)\), \(Y=X/h\). For \(h\ge3\), assume
\[
 X^2\ge25h^7.
\]
Under this hypothesis the same conclusion holds for both signs if all
prime divisors are \(1\bmod X\). Certifying this condition requires the
order tests for all prime factors of \(X\) described below.

The descent up to the two roots \(z\) applies without change. Each root
has \(|z|\le t+1<\sqrt k+1/2\). We have \(Y>2\sqrt X+1\), since
\(\sqrt X/h\ge\sqrt5\,h^{3/4}>3\). Reduction modulo \(Y\) now gives
\(u=z+jY\) for an integer \(0\le j\le h\).
Case \(j=h\) again forces \((2-k)Xu=0\). For \(j=0\), the table
above gives \(X\le(w^2+1)^2\le4h^2\), as \(4\nmid w^2+1\), which
contradicts \(X\ge5h^{7/2}\).

For \(1\le j<h\), we have \(u>Y/2\), so \(k<X/u+1<2h+1\).
Consequently \(|z|<2\sqrt h\). Substitution into \(F_\sigma(X,u)=0\)
gives
\[
 (h^2-khj+j^2)Y=(kh-2j)z-\sigma(h-j).
\]
The coefficient of \(Y\) is a nonzero integer since \(k^2-4\) lies
strictly between consecutive squares for \(k\ge3\). Therefore
\(Y<4h^{5/2}+h\le5h^{5/2}\), another contradiction. For example,
\(X=(2^c d)^L\), \(d\) odd, qualifies when \(2^{2c}\ge2d^5\) and
\(L\ge5\), since \(2^L>25\).

To verify \(q\equiv1\bmod X\), for each prime \(\ell\mid X\) exhibit
\(a_\ell\) with \(a_\ell^{N-1}\equiv1\bmod N\) and
\(\gcd(a_\ell^{(N-1)/\ell}-1,N)=1\). The order of \(a_\ell\bmod q\)
then contains the full \(\ell\)-part of \(N-1\) for every prime \(q\mid N\).
One base may work for several \(\ell\). A GCD of \(N\) at the second
check can occur for a prime and calls for another base.

## Finite checks

The verifier enumerates factorizations of the specified shape for
\(2\le X\le2048\), checks the signed quadratic descent and tests both
four-power identities against direct modular exponentiation. It also
checks the order conditions on four primes admitted by the sharper
bound. Independent Pocklington certificates use a known divisor of
\(N-1\) exceeding \(\sqrt N\), with every component factored by trial
division and different witness bases. These checks supplement the proof.

## A finite order criterion for any given power

Let \(X=B^L>4\) with integers \(B\ge2\), \(L\ge1\). The descent to a
zero coordinate works for both signs regardless of the size of the odd
part. The following calculation can discharge the remaining obstruction
for a particular \(B,L,\sigma\).

Set \(k=t^2+t+1\), with \(t\ge1\) or \(t\le-2\), and define
\[
 U_0=0,\qquad U_1=t,\qquad
 U_{i+1}=kU_i-U_{i-1}+(-1)^{i+1}.
\]
For \(F_-\), reversing the descent from \((0,t)\), \(t\ge1\),
produces \((U_2,U_1),(U_2,U_3),(U_4,U_3),\ldots\). For the other
endpoint \((-t,0)\), \(t\le-2\), reflect each pair using the symmetry
\(F_-(-y,-x)=F_-(x,y)\). In the original pair \((X,u)\), \(X>u\),
so \(X\) is an even-indexed \(U_j\) in the first branch or an
odd-indexed \(-U_j\) in the second. For \(F_+\), use
\(F_+(X,u)=F_-(u,X)\). Now \(X\) is an odd-indexed \(U_j\)
or an even-indexed \(-U_j\), respectively. In every case \(j\ge2\).

Consequently a factorization with all prime divisors \(1\bmod X\)
requires the following equality for some \(t,j\).
\[
 W_j(t)=-\sigma X,\qquad W_i=(-1)^i U_i,\qquad
 W_0=0,\quad W_1=-t,\quad W_{i+1}=1-kW_i-W_{i-1}.
\]
The inequality \(|U_2|=|kt+1|\ge2|t|\) starts an induction.
When \(|U_i|>|U_{i-1}|\ge1\), the triangle inequality gives
\(|U_{i+1}|\ge(k-1)|U_i|\ge2|U_i|\). Thus
\(2^{j-1}\le X<2^{L\operatorname{bitlength}(B)}\), bounding \(j\)
by \(L\operatorname{bitlength}(B)\).

For each selected odd prime \(r\), enumerate every \(t\bmod r\),
starting from \((0,-t)\). Group these recurrences by the discriminant
\(k^2-4\bmod r\). Use periods \(r-1,r+1,2r\) for nonzero squares,
nonsquares and zero respectively. For distinct roots the shift by the
constant solution \(1/(k+2)\) gives characteristic polynomial
\(z^2+kz+1\). The two roots are inverses. They are either in
\(\mathbb F_r^\times\) or conjugate under \(z\mapsto z^r\), giving
the first two period bounds. For \(k=2\) a shifted solution is
\((a+bi)(-1)^i\). For \(k=-2\) the second difference is 1 and the
solution is quadratic in \(i\). Both repeat after \(2r\). The verifier
also checks each state pair returns exactly to its start after the
specified number of steps.

For each period, mark every residue of \(j\) where at least one of
its sequences attains \(-\sigma B^L\bmod r\). Take the union over
the three periods and intersect with the surviving indices. Every
actual factorization retains its own \(j\) at every step, even though
the sieve allows an independent choice of \(t\) at each prime. Skipping
some primes only weakens the sieve. An empty intersection proves that
the order conditions above suffice for primality. A nonempty one is
inconclusive.

The replay compares the masks against 81,054 directly generated
recurrence positions and checks retention of every small factorization
from both signs. At \(\sigma=-1\), \(L=2^{22}\), the range
\(2\le j\le83{,}886{,}080\) empties by \(r=269\) for \(B=912998\)
and \(r=227\) for \(B=927586\). These calculations verify the
implication from the order conditions to primality. The order conditions
themselves still need a full modular exponentiation.

For example \(912998=2\cdot456499\) with \(456499\) prime.
Here \(N\equiv1\bmod4\) and \(N\equiv15\bmod19\), giving Jacobi
symbol \((19/N)=-1\) by reciprocity. Set \(w=19^{(N-1)/912998}\bmod N\).
It suffices to verify
\[
 w^{456499}\equiv-1\bmod N,\qquad \gcd(w+1,N)=1.
\]
The first gives \(19^{N-1}\equiv1\bmod N\), forces the full 2-part
of the order, and makes \(w-1\) a unit. The second then implies
\(\gcd(w^2-1,N)=1\) for the remaining prime \(456499\). A prime
can also require another witness for that remaining order check.

## Independent recurrence argument for the tenth polynomial

The remainder gives an alternative proof by factoring the solutions
of the conic. It uses a more restrictive odd-part bound.

Let \(X>4\) be an integer and put
\[
 N=\Phi_{10}(X)=X^4-X^3+X^2-X+1,\qquad N-1=X(X-1)(X^2+1).
\]
Write \(\operatorname{odd}(X)=X/2^{v_2(X)}\).

**Criterion.** Suppose \(X\) is a power of two, or more generally
\((3\operatorname{odd}(X))^6\le X\). If every prime divisor of \(N\)
is \(1\bmod X\), then \(N\) is prime. The converse follows from \(X\mid N-1\).

For \(X=2^m\), choose an integer \(a\) of Jacobi symbol \(-1\bmod N\).
The criterion gives the equivalence
\[
 N\text{ prime}\quad\Longleftrightarrow\quad a^{(N-1)/2}=-1\bmod N.
\]
Euler's criterion gives necessity. For sufficiency, reduce the equality
modulo each prime \(q\mid N\). Since \(N\) is odd, the order of \(a\) divides
\(N-1\) and fails to divide \((N-1)/2\). Its 2-part is \(2^m\) by the
displayed factorization. Thus \(q\equiv1\bmod X\). At the excluded \(X=4\),
\(N=205=5\cdot41\) actually satisfies \(32^{102}\equiv-1\bmod205\) with
Jacobi symbol \(-1\).

A square-only evaluation can compare the four terms of the exponent.
Let \(A_i=a^{2^i}\bmod N\). For \(X=2^m\), the Euler test is equivalent to
\[
 A_{4m-1}A_{2m-1}+A_{3m-1}A_{m-1}=0\bmod N.
\]
The Jacobi symbol ensures the denominator is invertible. This uses
\(4m-1\) squares and two final products, with three earlier powers retained.

For general \(X\), it suffices for each prime \(\ell\mid X\) to exhibit
a base \(a_\ell\) satisfying \(a_\ell^{N-1}=1\bmod N\) and
\(\gcd(a_\ell^{(N-1)/\ell}-1,N)=1\). The order modulo every \(q\mid N\)
then contains the entire \(\ell\)-part of \(N-1\). Different primes may
use different bases. When one base works throughout, the powers can share
the prefix \(a^{(N-1)/\operatorname{rad}(X)}\). A failed GCD condition
alone can mean that another base is needed. The sufficient odd-part
bound holds for \(X=(2^c d)^L\) with \(d\) odd, \(2^c\ge2d^5\), and
\(L\ge10\), since \(2^L>3^6\).

### Descent on a putative factorization

If \(N\) is composite and every prime divisor is \(1\bmod X\), write
\(N=(Xu+1)(Xv+1)\) with \(1\le u\le v\). Reduction modulo \(X^2\)
gives \(u+v=kX-1\) for an integer \(k\ge1\), and substitution gives
\(uv=X^2-X+1-k\). Thus \(u<X\). For \(k=1\), the product exceeds
\((X-1)^2/4\). For \(k=2\) the quadratic discriminant is 5. Hence \(k\ge3\).

The pair \((X,u)\) solves
\[
 F(x,y)=x^2+y^2-kxy-x+y+1-k=0.
\]
In any positive solution, the coordinates differ since
\(F(z,z)=(2-k)z^2+1-k<0\). Replace the larger coordinate by the other
root of its quadratic, \(x'=ky+1-x\) or \(y'=kx-1-y\). The new root
is an integer strictly smaller than the unchanged coordinate by the
diagonal inequality. A negative new root would force the old coordinate
to be at least \(k\), making their product at most \(-k\). Their product
is \(z^2\pm z+1-k>-k\), where \(z\) is the other positive coordinate.
Thus descent reaches a zero, and swaps alternate.

Put \(U_0=0\), \(U_1=t\), \(k=t^2+t+1\), and
\[
 U_{i+1}=kU_i-U_{i-1}+(-1)^{i+1}\quad(i\ge1).
\]
An endpoint \((0,t)\) has \(t\ge1\) and the stated \(k\). Reversing
swaps first creates \(x=U_2\), then \(y=U_3\), and so on. The original
\(X\) was the first coordinate swapped on descent, so \(X=U_{2n}(t)\)
for some \(n\ge1\). An endpoint \((-t,0)\) has \(t\le-2\), since
\(k\ge3\). Apply the symmetry \(F(-y,-x)=F(x,y)\) to see that now
\(X=-U_{2n+1}(t)\) with \(n\ge1\). A positive starting pair excludes
the endpoint itself. In both branches \(k\) is odd.

For either allowed \(t\), all \(U_i\) for \(i>0\) have the same sign
as \(t\), their magnitudes strictly increase, and \(|U_i|<k^i\).
Indeed \(1\le |t|\le k-1\), and \(|t|<|kt+1|<k^2\). From then on
the signed recurrence gives \((k-1)|U_i|\le |U_{i+1}|\le k|U_i|\)
because \(1\le|U_{i-1}|<|U_i|\).

### Factors in the recurrence

Let \(\lambda+\lambda^{-1}=k\), \(\lambda>1\), and define
\[
 L_j(k)=\frac{\lambda^j-\lambda^{-j}}{\lambda-\lambda^{-1}},\qquad
 T_j(k)=\lambda^j+\lambda^{-j},\qquad
 D_{2n+1}(k)=L_{n+1}(k)-L_n(k)=
   \frac{\lambda^{n+1}+\lambda^{-n}}{\lambda+1}.
\]
The first two sequences are integral by the recurrence
\(Z_{i+1}=kZ_i-Z_{i-1}\) with initial pairs \((0,1)\) and \((2,k)\).
The same recurrence holds for \(D_{2n+1}\) as a function of \(n\),
with initial values \(1,k-1\). In particular
\(L_n\ge(k-1)^{n-1}\) for \(n\ge1\) and \(D_{2n+1}\ge(k-1)^n\)
by induction using monotonicity.

Set \(V_i=(k+2)U_i-(-1)^i\). Direct substitution gives the homogeneous
recurrence for \(V_i\) as well. Expanding in \(\lambda^i,\lambda^{-i}\)
yields
\[
 V_{2n}-V_0=L_n(V_{n+1}-V_{n-1}),\qquad
 V_{2n+1}+V_0=D_{2n+1}(V_{n+1}+V_n).
\]
The alternating terms cancel, so
\[
 U_{2n}=L_n(U_{n+1}-U_{n-1}),\qquad
 U_{2n+1}=D_{2n+1}(U_{n+1}+U_n).
\]
For odd \(k\), \(L_j\bmod2\) repeats \(0,1,1\), which makes \(L_j\)
odd exactly when \(3\nmid j\). For odd \(j\), \(D_j\) is odd under
the same condition. The formulas in \(\lambda\) also give
\[
 L_{3r}(k)=L_3(k)L_r(T_3(k)),\qquad
 D_{3r}(k)=D_3(k)D_r(T_3(k))\quad(r\text{ odd for }D).
\]
Here \(T=T_3(k)=k^3-3k\equiv2\bmod4\). Thus \(L_r(T)\equiv r\bmod2\)
and \(D_r(T)\) is odd for every odd \(r\). Moreover
\(v_2(L_r(T))=v_2(r)\), since \(L_{2s}(T)=L_s(T)T_s(T)\) and
the recurrence gives \(T_s(T)\equiv2\bmod4\) for every \(s\ge0\).

### Size of the forced odd divisor

Each branch forces \(\operatorname{odd}(X)>X^{1/6}/3\).

* For \(X=U_2=(t+1)(t^2+1)\), the odd part is at least
  \((t^2+1)/2\) because \(4\nmid t^2+1\). This is greater than
  \(X^{1/6}/3\), since \(X\le(t^2+1)^2\).
* For \(X=U_{2n}\) with \(n\ge2\) and \(3\nmid n\), the odd factor
  \(L_n\) is \(k\) if \(n=2\), and at least
  \((k-1)^{n-1}\ge k^{(n-1)/2}\ge k^{n/3}\) for \(n\ge3\).
  Both bounds exceed \(X^{1/6}\).
* When \(n=3r\), the odd part of \(L_3=k^2-1\) is at least
  \((k-1)/2\ge k/3\), by taking the odd part of whichever of
  \(k-1,k+1\) has valuation one. The odd part of \(L_r(T)\)
  is at least \((T-1)^{r-1}/r\ge k^{r-1}\), since \(T-1\ge2k\)
  and \(2^{r-1}\ge r\). Their product is at least \(k^r/3>X^{1/6}/3\).
* For \(X=-U_j\), \(j=2n+1\) with \(n\ge1\) and \(3\nmid j\),
  \(D_j\) is odd and at least \((k-1)^n\ge k^{n/2}\ge k^{j/6}\).
* When \(j=3r\), \(r\ge3\) odd, the odd factor \(D_r(T)\)
  is at least \((T-1)^{(r-1)/2}\ge k^{r-1}\) because \(T-1\ge k^2\).
  For \(j=3\) use \(U_3=t(t+1)(t^3+t^2+2t+1)\).
  The last factor is odd with magnitude
  \(|t|^2(|t|-1)+2|t|-1\ge k\) for \(t\le-2\).

This contradiction proves the odd-part version. For a pure power of two
it covers \(X\ge729\). For the remaining powers \(8\) through \(512\),
directly checking \(N\bmod(Xu+1)\) for \(1\le u<X\) gives no zeros.
The included verifier repeats this finite calculation and tests the
descent and recurrence on integer controls.

Run `nice -n 18 python3.13 -B descent.py` for the offline checks.
The theorem concerns an exact congruence. Its application to prize-size
candidates still requires a full modular chain and verification.
