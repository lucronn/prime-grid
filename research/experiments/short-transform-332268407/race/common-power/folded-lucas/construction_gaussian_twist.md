# A degree-32 norm family with a fixed elliptic endpoint

There are **64,304,000 distinct integers of 100,000,001 through
100,000,036 digits** in the family below. Each comes with an explicit
degree-32 norm representation. With the stated unit checks, primality
is equivalent to reaching one specified point of order two. A second
version starts every test with the same integer point and the same
sequence of doublings, then uses a label-dependent scalar of fewer
than 625 bits.

On 828 small inputs, both tests agreed with FLINT on 23 primes and
805 composites. The long part still costs 166,096,159 point doublings
per label with direct modular evaluation. The measured timings and
arithmetic counts give no discovery speedup. [Replay](construction_gaussian_twist.py)

## Choosing the norm

Let \(r\ge16\) be a multiple of 16, \(T=2^r\), \(z=2^{r/16}\),
\(\alpha=a+bi\) with positive integers a and b, and put
\[
 d=a^2+b^2,\qquad \lambda=-i\alpha^{16}=u+iv,\qquad
 \pi=1+T\lambda,\qquad
 N=|\pi|^2=1+2uT+d^{16}T^2.
\]
Require \(\gcd(d,30)=1\) and \(d^8\le T-3\). In particular
\(N\le(1+Td^8)^2<(T-1)^4\). We have \(v\ne0\), since a purely
imaginary \(\alpha^{16}\) would make
\((\alpha/\bar\alpha)^{16}=-1\) in \(\mathbb Q(i)\).

With \(\zeta=\exp(2\pi i/64)\), one has \(\zeta^{16}=i\).
The conjugates over \(\mathbb Q(i)\) are exactly the 16 roots of
\(X^{16}-i\). Taking the norm in two steps gives
\[
 \operatorname{Norm}_{\mathbb Q(\zeta)/\mathbb Q}
       (c-z\alpha\zeta)
     = |c^{16}+T\lambda|^2
     = c^{32}+2uTc^{16}+d^{16}T^2
\]
for rational c. At \(c=1\) this is N. The derivative there is
\(32(1+Tu)\), a unit modulo N exactly when \(\gcd(v,N)=1\).
This supplies the derivative condition of the
[earlier norm search](principal_norm_pool.md) by changing its
candidate family. The middle term \(2uT\) is allowed here.

Require \(\gcd(v,N)=1\) before either test. Primes pass because
\(0<|v|\le d^8<N\). Then in \(\mathbb Z/N\) put
\[
 I=-(1+Tu)/(Tv),\qquad \rho=(z(a+bI))^{-1}.
\]
Indeed \(I^2=-1\) and \((z(a+bI))^{16}=-I\) by \(\pi=0\)
under this substitution, so \(\rho^{16}=I\).
Every prime divisor of N consequently admits an element of order
64. This restriction already holds throughout the family after
the unit check. The density estimate for the fixed Proth pool
conditioned on passing the norm test cannot simply be imported.

## Size and distinctness

Take
\[
 r=166,096,160,\quad
 a=42,010+30j<524,288,\qquad b=1+10k<40,000,\qquad j,k\ge0.
\]
The 16,076 values of a and 4,000 values of b give odd d coprime
to 3 and 5. Also \(d<2^{39}\) and \(d^8<2^{312}\).
Using \(Td^8-1\le\sqrt N\le Td^8+1\) at the two extreme d values
gives the decimal logarithm between 100,000,000.596 and
100,000,035.716. The replay uses 144-bit ball arithmetic.

Equal N forces equal d since \(2|u-u'|<T\), and then equal u.
Thus \(\alpha'^{16}=\alpha^{16}\) or
\(\alpha'^{16}=-\bar\alpha^{16}\). The second case would require
a root of unity of order 32 in \(\mathbb Q(i)\). In the first,
\(\alpha'/\alpha\) is a Gaussian unit. Only the identity preserves
the open first quadrant.

## Two tests

On \(E:120y^2=x^3-x\), let \(P=(5,1)\) and
\([i](x,y)=(-x,Iy)\). Multiplication by \(\lambda\) means
\([u]P+[v][i]P\). After the initial unit check, either equality
suffices, and each is necessary for a prime:
\[
 \begin{array}{ll}
 \text{Gaussian scalar first} & [T/2][\lambda]P=(1,0),\\
 \text{Rational scalar last} & [d^{16}][T/2]P=(-1,0).
 \end{array}
\]
Test the indicated x-coordinate with a unit projective denominator.
Over every residue field that coordinate forces \(y=0\).
In affine arithmetic reject every nonunit denominator and any
addition branch ambiguous over the ring. All accepted operations
then reduce to the asserted operations at every prime divisor.

### Necessity at a prime

Let \(p=N\) be prime. We have \(p\equiv1\bmod8\) and
\(p\equiv2\bmod15\). For the latter, \(\alpha^{16}=1\) modulo
3 and 5 by the unit groups of \(\mathbb F_9\) and
\(\mathbb F_5\times\mathbb F_5\), and \(T\equiv1\) at both.
Quadratic reciprocity gives
\[
 \left(\frac5p\right)=\left(\frac6p\right)=-1,\qquad
 \left(\frac{120}p\right)=1.
\]
Thus E is isomorphic over the field to \(Y^2=x^3-x\), and P
corresponds to \((5,\sqrt{120})\) for a choice of square root.

On this curve \([i]\) acts by I on the invariant differential.
The endomorphism \([\pi]\) has degree N since its dual is
\([\bar\pi]\) and their product is \([N]\). Its differential is
\(1+T(u+vI)=0\). It therefore factors as the degree-p Frobenius
followed by an automorphism fixing the origin. The point
\((I,1-I)\) doubles to \((0,0)\), so is fixed by both Frobenius
and \([\pi]\) since \(4\mid T\). Only the identity among the
four automorphisms \(\{\pm1,\pm i\}\) fixes this point.
Consequently \(\operatorname{Frob}=[\pi]\).

Choose a half Q of P over the algebraic closure. Explicitly take
\(r_1=2,\ r_2=\sqrt5,\ r_3=\sqrt6\) with product \(-\sqrt{120}\).
Put \(s_1=\sum r_j,\ s_2=\sum_{j<k}r_jr_k\).
The point \(Q=(5+s_2,-\sqrt{120}-s_1s_2)\) doubles to P by the
tangent formula. Frobenius fixes \(r_1\) and negates \(r_2,r_3\),
so
\[
 (x_Q-1)(x_{\operatorname{Frob}Q}-1)
 =(r_1^2-r_2^2)(r_1^2-r_3^2)=2 .
\]
Addition of \((1,0)\) sends x to \(1+2/(x-1)\). Hence
\(\operatorname{Frob}Q=Q+(1,0)\), with the opposite sign excluded
by doubling both sides since \(P\ne-P\). Subtraction gives
\([T/2][\lambda]P=(1,0)\).

As d is odd, \(\alpha^{16}\equiv1\bmod2\) in the Gaussian
integers. Thus \(\bar\lambda\equiv i\bmod2\), and applying
\([\bar\lambda]\) interchanges \((1,0)\) and \((-1,0)\).
Since \(\lambda\bar\lambda=d^{16}\), this proves the second test.

### Sufficiency by the group size

For any prime divisor p the curve has good reduction and I is
defined in \(\mathbb F_p\). Take R to be \([\lambda]P\) or
\([d^{16}]P\) according to the test. Then \([T/2]R\) and
\([T/2][i]R\) are the two distinct nonzero points with x equal
to \(1,-1\). They are independent in \(E[2]\).
It follows that R and \([i]R\) generate a group of order \(T^2\).
Indeed in a nontrivial relation modulo T, multiply by a power of
two to leave a nontrivial relation on these two order-two points.
If N were composite one could take \(p\le\sqrt N\). Hasse gives
\[
              T^2\le\#E(\mathbb F_p)\le(\sqrt p+1)^2
                        \le (N^{1/4}+1)^2<T^2,
\]
a contradiction. This proves sufficiency for both tests.

## Implementations and cost

The Gaussian calculation uses affine addition for its short scalar.
For each subsequent doubling in \(x=X/Z\), take
\[
 A=(X+Z)(X-Z),\quad B=2XZ,\quad C=(A+B)^2,\quad D=(A-B)^2,
 \qquad (X',Z')=(C+D,C-D).
\]
The ratio is \((X^2+Z^2)^2/(4XZ(X^2-Z^2))\).
This takes two products and two squares per doubling, or
**664,384,636 modular products including squares** at the target r,
before the short scalar. The formula defines doubling everywhere
on the projective x-line in odd characteristic.

For the rational calculation first apply the doubling ratio directly
to \(x=5\) for \(r-1\) steps. Write \(S=[T/2]P\).
Test that \(x(S)\) is finite and nonzero at every prime divisor.
At a prime it must be, since \([d^{16}]S=(-1,0)\) and the
multiplier is odd. Keep adjacent multiples of S and use the chord
identity
\[
 x(U+V)x(U-V)=\frac{(x(U)x(V)+1)^2}{(x(U)-x(V))^2}
\]
in homogeneous coordinates with \(U-V=\pm S\). The sum output is
\((Z_S(X_UX_V+Z_UZ_V)^2,X_S(X_UZ_V-Z_UX_V)^2)\).
The excluded differences have x zero or infinite, so neither
coordinate pair degenerates. This binary calculation adds at most
623 suffix bits after its leading bit.

All labels share the unreduced doubling sequence for S. Explicit
integer growth prevents computing it once in full. For coprime
positive coordinates of opposite parity the displayed direct
doubling ratio is already reduced, since no odd prime can divide
both numerator and denominator and the numerator is odd. Starting
at 5, the first reduced pair is \((169,120)\). Thereafter the
numerator grows at least as its fourth power. The direct replay
reduces modulo each N.

## Scaled checks

Use \(r=32,48,\ldots,144\), \(1\le a,b\le23\) and the two
conditions on d. For all 828 distinct N, direct cyclotomic
resultants with \(c=1,3\) matched the sparse expression. Both
elliptic checks matched FLINT primality on every input.
An independent affine rational multiplication and the explicit
order-64 root were checked on all 23 primes. The first was
\(N=3,855,336,818,063,134,120,497,529,284,564,414,314,046,602,346,497\)
at \((a,b,r)=(1,4,48)\).

One low-priority run used 0.449 CPU seconds for the Gaussian check,
0.971 for the rational check and 0.098 for FLINT primality.
The timings compare these small implementations. The target-size
replay checks the count, size and first label's norm formula at
seven small moduli. Primality at that size remains open.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_gaussian_twist.py
~~~
