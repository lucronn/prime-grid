# A uniform exclusion for six blocks of binary digits

The [small determinant test](proth_diffusion_fareywindowradix.md)
checks individual choices and lines of centers. The argument
below covers **all five coefficients at once**, even if chosen
adaptively. It uses a [finite elliptic-curve calculation](proth_diffusion_fareywindowelliptic.md)
in the last algebraic case. The removal of the exceptional
case is essential to the uniform claim.
[Algebraic controls](proth_diffusion_fareywindowbox.py)

## Statement and meaning for the search

Put \(Y=2^{55\,365\,467}\), \(s=3073+6i,\ 0\le i<2^{26}\),
\(D=928s^2\) and \(n=1+DY^6\). For integers \(c_1,\ldots,c_5,e\)
set
\[
      E=e+\sum_{i=1}^5 c_iY^i,\qquad g=\gcd(n,E).
\]
In each row below, if \(|c_i|<2^B,\ |e|\le X\), then
**no proper gcd \(g\) reaches \(\sqrt n\)**.

| \(B\) | \(X\) |
|---:|---:|
| 93 | \(2^{55\,364\,603}\) |
| 4,125 | \(2^{55\,340\,417}\) |
| 1,000,000 | \(2^{49\,365\,167}\) |

In particular these choices cannot put a multiple of a
large proper divisor into the [endpoint search](proth_diffusion_fareyjump.md)
unless the endpoint is already a multiple of the whole label.
The restriction applies to an arbitrary decision rule for
choosing the signed blocks. An ordinary gcd can still return
a smaller divisor. No candidate is certified prime by this test.

The result allows the widest block to occupy any of the six
positions, at a cost of 68 bits in the other five. For a wide
coefficient at \(Y^j,\ 1\le j\le5\), multiply the expression
by the unit \(D Y^{6-j}\bmod n\). The wide coefficient becomes
the negative constant term. The lower coefficients gain a factor
of \(D<2^{68}\), the upper ones just change sign. Any additional
binary shift is a unit as well.

## Irreducibility and short equations

Let \(V(t)=1+Dt^6\), \(C(t)=\sum c_it^i\). The reciprocal
polynomial \(t^6+D\) is irreducible over the rationals.
A monic factor of degree \(r\) would have integer constant term
of absolute value \(D^{r/6}\), by the absolute values of the
complex roots. Since \(s\) is odd, \(\nu_2(D)=5\), and
\(6\mid 5r\). Thus \(V\) is also irreducible.

For \(\deg C\le2\) we have \(|E|<\sqrt n\). Assume
\(\deg C\ge3\) and a proper hit \(g\ge\sqrt n\).
Write \(v=2B+71\). The bounds in every row give
\[
     11v+95<\log_2Y,\qquad X\le Y/2^{3v+80}.
\]
Use the three high rows and five columns of the [determinant
construction](proth_diffusion_fareywindowradix.md). For any
of the indicated signed-minor kernel vectors, its polynomial
\(H(t,z)\) satisfies
\[
 V\mid H(t,-C(t)),\quad H(Y,e)=0,\qquad
 H=a(t)z^2+b(t)z+c(t).
\]
The coefficients of \(a,b\) have absolute value below
\(2^{3v+71}\), and those of \(c\) below \(2^{4v+6}\).
The degrees in \(t\) are at most 1, 2 and 2, respectively.

**Linear equations.** A nonzero linear relation \(L(t)z+J(t)\)
with the same divisibility, vanishing at \((Y,e)\), degrees at
most three and at most twice the displayed coefficient bounds
is impossible. Indeed each coefficient of \(eL+J\) has magnitude
below \(Y\). Repeated reduction modulo \(Y\) gives
\(eL+J=0\) as a polynomial. It follows that \(V\mid L(C+e)\),
impossible by irreducibility and degree, unless \(L=J=0\).

If the first three columns of the high matrix are dependent,
choose a maximal independent subset and one further column
among these three. Signed minors in independent rows give a
nonzero integer kernel vector with entries at most
\(2\cdot2^{2v}\), using a unit vector for rank zero.
Its relation is linear, and the same norm and divisibility
bounds hold. This excludes the singular case.

## The last possible quadratic

Otherwise denote the first three columns' determinant by
\(\delta\ne0\). Use these three columns and each remaining
column in turn, orienting the minors so the last entry equals
\(\delta\). The two quadratic coefficients are \(a=D\delta\)
and \(ta\). Subtract \(t\) times the first relation from the
second. This is a linear relation of the preceding type and
must be zero identically. Consequently the first relation has
the form
\[
           H(t,z)=a z^2+(b_0+b_1t)z+c_0+c_1t .
\]
There are three cases.

* If \(b_1\ne0\), then \(|e|<2^{4v+10}\). Otherwise
  \(|b_1 e+c_1|Y\ge |e|Y/2\) while
  \(|a e^2+b_0 e+c_0|<|e|Y/2\). With the smaller bound on \(e\)
  both coefficients of \(H(t,e)\) have magnitude below \(Y\),
  so \(H(t,e)\) vanishes identically. Then \(H(t,-C)\) factors
  into \((-C-e)(a(e-C)+b_0+b_1t)\). Both factors are nonzero
  and have degree below six, contradicting \(V\mid H(t,-C)\).
* If \(b_1=c_1=0\), the integer \(e\) is already a root of the
  constant-coefficient quadratic. The same factorization gives
  the contradiction.
* If \(b_1=0,\ c_1\ne0\), take \(V(\theta)=0\).
  Completing the square gives
  \[
     \left(C(\theta)-\frac{b_0}{2a}\right)^2
       =\frac{b_0^2-4ac_0}{4a^2}-\frac{c_1}{a}\theta .
  \]
  The coefficient of \(\theta\) is nonzero. This is exactly
  the binomial square excluded by the
  [elliptic descent and exhaustive modular check](proth_diffusion_fareywindowelliptic.md).

This exhausts the coefficient box.

## Exact evaluation when all six blocks are short

If also \(|e|<2^B\), a simpler norm gives a sharper bound and
a way to compute the actual gcd. Take \(Z(t)=C(t)+e\ne0\)
and write \(m=\deg Z\). By irreducibility
\[
     R=|\operatorname{Res}_t(V,Z)|
       =D^m\prod_{V(\theta)=0}|Z(\theta)|\ne0.
\]
The integer Bézout identity for the resultant implies \(g\mid R\).
Since \(D<2^{68}\) and \(|\theta|<1\), we have
\(R<2^{6B+356}\). Calculate
\[
             g=\gcd(R,n\bmod R,Z(Y)\bmod R).
\]
Only \(Y\bmod R\) is needed. At \(B=1\,000\,000\) this uses
at most 6,000,356-bit remainders. For the wide low block in
the main theorem the corresponding direct norm can exceed
\(\sqrt n\), which motivates the polynomial and elliptic steps.

For example, take two integer polynomials \(P,Q\) of degree
at most five with each coefficient below \(2^{499\,999}\)
in absolute value. If \(Q(Y)\) is a unit modulo \(n\), all
offsets \(|z|\le2^{500\,000}\) at \(P(Y)/Q(Y)\bmod n\)
reduce to \(P(Y)+zQ(Y)\) after multiplication by that unit.
Unless this polynomial is identically zero it fits the short
norm bound even when the ratio and offset are adaptive.

On the actual [denominator examples](proth_diffusion_fareyjumprows.md),
\(Z(t)=d\pm232s t^3\) rechecks the signed factors because
\(232sY^3=58s\cdot2^{166\,096\,403}\).
The selected indices 22,909, 6,681,758 and 66,997,237 gave gcds
99,791,389, 4,656,834,139 and 28,547,251 respectively on one
sign and one on the other. The three resultants had just 229,
278 and 298 bits. The replay also checked 4,368 exact gcds
against direct expansion at reduced sizes. These are known
examples. The [local screening model](proth_diffusion_fareybudget.md)
places even complete free access to all trial divisors through
\(2^{6\,293\,000}\) below the 50% target for twelve final
attempts under its assumptions.

## Reduced symbolic checks

Try all 243 coefficient tuples in \(\{-1,0,1\}^5\) at each of
\(s=1,3073,402656251\). The first is an additional small
control. At each value the two determinant tests together
leave 29 tuples. Of those, nine have degree at most two,
18 have dependent linear columns and two give a constant
quadratic. The other 214 comprise 42 dependent-column cases
and 172 with a nonzero linear difference. The replay verifies
each ideal relation before classification. Changing \(D\) to
two gives a quadratic with \(b_1\ne0\) on digits
\((0,-2,-1,-2,2)\). Changing \(D\) to four gives a binomial
square on \((0,-1,0,0,2)\). These examples test why the last
two algebraic cases must be addressed.

The low-priority M4 replay took 0.049946 internal CPU seconds,
0.35 elapsed, 41,582,592 peak resident bytes. GPU and Colab
use was zero. The separate elliptic replay is linked above.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywindowbox.py
~~~
