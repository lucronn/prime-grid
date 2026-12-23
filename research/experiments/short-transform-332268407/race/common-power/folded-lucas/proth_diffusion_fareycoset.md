# Grouping the full Fourier calculation by slope

A whole group of \(q\sqrt q\) Fourier terms at the final precision
reduces to **at most one signed norm point across all 67,108,864
labels**. Its label can be recovered by two modular square roots
and an ordinary square test. The groups can be combined further
for known small factors. One such calculation at 154,579 certifies
**231 additional composites**, leaving **19,610,915 unresolved**.
The number of possible groups is still exponential.
[Replay](proth_diffusion_fareycoset.py)

## A common window for all candidates

Write \(u=166\,096\,403,\ s=3073+6i,\ \lambda=2^{u-1}s\),
\(n=1+232\lambda^2\) and \(K(a)=a(29a+1)/2\).
Take \(H=39\) or 60 for the [shortened screens](proth_diffusion_fareydepth.md).
For the full composite test take \(H=u-1\).
Use
\[
 R=2^{u+30},\quad q=R^2,\quad P=2q,\quad M=q/2,\quad
 A=R/16,\quad B=R/4,\quad F=K(a)+j^2-\lambda^2.
\]
The new weights \(w(a)=(A-|a|)_+\) and
\(v(j)=(B-|j|)_+[2^H\nmid j]\) have the same center and support
for every label. Both signs of \(j\) are kept. The start
\(a=0,\ j=\pm\lambda\) is excluded.
On their support \(|F|<q/4\), since \(K(a)\le15a^2\) and
\(\lambda<B\). Every exact point has
\[
 |a|\le(\sqrt n+1)/58<4A/5,\qquad |j|\le\lambda<19B/25 .
\]
These inequalities follow at the largest \(s=402\,656\,251\)
using \(\sqrt n<7.62\cdot 2^u s\).
The integer sum
\[
 J=\frac12\sum_{a,j}w(a)v(j)
      \left([F=0\bmod q]-[F=q/2\bmod q]\right)
\]
therefore gives zero or more than \(AB/25\). Each retained
positive point contributes \((A-|a|)(B-|j|)\).
Thus \(J>0\) proves compositeness. With the full depth the converse
holds by the [norm bijection](proth_diffusion_fareywhole.md).
At the two shorter depths a zero can include a composite.

## The high phase uses just 62 label bits

Put \(\rho=29^{-1}\bmod P\). For \(r\bmod M\) compute
\[
 D_r^2=\frac{1+232\lambda^2}{1+232r^2}\bmod 8q,\quad
 D_r=1\bmod4,\quad
 b_r=rD_r\bmod M,\quad x_r=(D_r-1)/116\bmod q,\quad
 \alpha_s(r)=x_r+2r b_r\bmod q.
\]
The root is unique modulo \(4q\), enough to make division by
116 well-defined by removing four first. Let \(G_r\) be the
root of \(1+232r^2\) equal to one modulo four. Then
\[
        \boxed{\alpha_s(r)=\alpha_0(r)+2^{2u-2}s^2G_r\bmod q.}
\]
Indeed \(116\alpha_s(r)+1=D_r(1+232r^2)\bmod4q\).
The selected root of \(1+232\lambda^2\) equals
\(1+116\lambda^2\bmod4q\), since the square of the added term
is divisible by \(8q\). Subtract at \(\lambda=0\) and divide.
As \(q=2^{2u+60}\), only \(G_r\bmod2^{62}\) is needed for the
change. Computing the common phase \(\alpha_0(r)\) is a separate cost.

## Exact sum over all odd harmonics of one slope

Define \(\sigma(z)=[z=0\bmod P]-[z=q\bmod P]\).
Let \(a^\circ=a\) for even \(a\), and \(a^\circ=-\rho-a\)
for odd \(a\). Each is even and \(K(a^\circ)=K(a)\bmod q\).
For slope \(r\) put
\[
 L_r=\sum_{a,j} w(a)v(j)\sum_{\delta=0,1}
      \sigma\big(2\alpha_s(r)-4rj-a^\circ-\delta q/2\big).
\]
Then
\[
                    J=\frac{1}{2R}\sum_{r\bmod M}L_r .           \tag{1}
\]

To see this, expand \(w,v\) after periodization at \(P,M\),
respectively. Use Fourier coefficients
\(\widehat w(i)=P^{-1}\sum_a w(a)e_P(-ia)\), and likewise for
\(v\), with \(e_p(z)=\exp(2\pi\mathrm i z/p)\).
The difference of congruences in \(J\) retains just odd \(i\)
because adding \(q\) to \(a\) toggles the two residues of \(F\).
At \(F=0\bmod q\) the two possible \(a\)'s are \(2x(j)\)
and \(-\rho-2x(j)\), where \(x+58x^2=\lambda^2-j^2\bmod q\).
The [even-exponent mode formula](proth_diffusion_fareybreak.md)
gives, for \(h=ir\bmod M\),
\[
 \sum_{j\bmod M}e_q(i x(j)+2hj)
   =\frac R2 e_q(i\alpha_s(r))(1+e_4(-i)).
\]
This includes \(h=0\). On the reflected branch change \(i\)
to \(-i\) first. Substituting the coefficient sums leaves
\(\sum_{i\bmod P,\ i\ {\rm odd}}e_P(iz)=q\sigma(z)\).
The factor is \(Rq/(2PM)=1/(2R)\), proving (1).

A single \(L_r\) needs only a constant number of weighted
Euclidean floor sums after computing its phase. Summing over
\(a\) gives the periodized triangle at a linear function of
\(j\), once for each branch and sign of \(\sigma\). For example
the two branch arguments for the positive part are
\(z=2\alpha_s(r)-4rj-\delta q/2\) and \(z+\rho\) since \(w\)
is even. Sum separately on positive and negative \(j\), subtract
multiples of \(2^H\), and use the
[weighted floor recurrence](proth_diffusion_fareybreak.py).

Keeping only a few unmodified individual Fourier terms cannot
reach the one-point threshold. In the expansion before grouping,
each pair of frequencies including both branches has absolute
contribution at most
\[
       2\sqrt M\,\frac{A^2}{P}\frac{B^2}{M}
           =\frac{\sqrt2(AB)^2}{R^3}.
\]
Even \(R/2\) such pairs together give magnitude below \(AB/50\),
using \(AB=R^2/64\). This bound concerns direct truncation.

## The complete sum for a residue class of slopes

For \(c\bmod R/2\), collect all slopes \(r=c\bmod R/2\).
The following identity also works with arbitrary finite weights
and arbitrary \(\lambda\), at \(q=R^2\) a power of four at least 16.
\[
 \boxed{
 \frac1{2R}\sum_{r=c\bmod R/2}L_r
   =\frac12\sum_{\substack{a,j\\j=b_c\bmod R/2}} w(a)v(j)
       \left([F=0\bmod q]-[F=q/2\bmod q]\right).
 }                                                               \tag{2}
\]
There are \(R\) slopes modulo \(M\) here, each collecting \(q\)
odd frequencies. The residue \(b_c\) is well defined and bijective
as a function of \(c\bmod R/2\). In fact subtracting the defining
square identities shows \(D_r-D_{r'}\) has valuation at least
\(\nu_2(r-r')+2\) at the required precision, so \(rD_r\)
preserves valuations of differences.

First collect \(r=r_0+Rz\), \(z\bmod R/2\).
The quantities \(b_r-b_{r_0}\) and \(x_r-x_{r_0}\) are multiples
of \(R\). Subtraction in \(x+58x^2+b^2=\lambda^2\bmod q\) yields
\(\alpha_s(r)=\alpha_s(r_0)+2Rz b_{r_0}\bmod q\).
The argument of \(\sigma\) thus shifts by \(4Rz(b_{r_0}-j)\).
Summing over \(z\) kills every term except
\(j=b_{r_0}\bmod R/2\), as is immediate from the odd-frequency sum.

For these \(j\), put \(h=j-b_{r_0}\). Then
\[
 x(j)=x_{r_0}-2r_0 h-h^2/D_{r_0}\bmod q .
\]
Indeed \(x(j)-x_{r_0}\) is divisible by \(R\), by the equation
for the difference and \(R/2\mid h\). Its squared term vanishes.
Now \(h^2/D_{r_0}\) is zero or \(q/4\bmod q\). Passing from
\(r_0=c\) to \(c+R/2\) changes \(b_{r_0}\) by \(R/2\bmod R\).
Thus the two values of \(h^2/D_{r_0}\) occur once each.
With \(z_0=2x(j)-a^\circ\), their combined signed sum over
\(\delta\) is
\[
  2\sigma(z_0)+\sigma(z_0-q/2)+\sigma(z_0+q/2)
            =2\sigma(z_0).
\]
The signs at \(a^\circ=2x(j)\) and \(2x(j)+q\bmod P\)
are \(+1,-1\) in \(\sigma(z_0)\). These correspond exactly
to \(F=0,q/2\bmod q\), respectively. Multiplying by \(R/2\)
from the first sum and dividing by \(2R\) proves (2).

## Recovering a label and the size of the search

At the chosen \(R\), \(b_c\bmod R/2\) is independent of \(s\)
since \(1+232\lambda^2=1\bmod 2^{2u+1}\). The centered lift
determines the only possible \(j\) in \((-B,B)\). If
\(2^H\mid c\) discard it, since \(b_c\) has the same valuation
up to the modulus. For all other \(c\) compute the root of
\[
             x^2=1-232j^2\bmod 2^{2u+1}
\]
equal to one modulo four. It is unique modulo \(2^{2u}\).
Use the smaller of its two absolute sign representatives.
Any exact positive \(x\) is below \(2^{u+32}<2^{2u-1}\), so
it must equal this integer. Finally test whether
\((x^2+232j^2-1)/(58\cdot4^u)\) is an integer square
\(s^2\) with \(s\) in the requested progression. This gives the
unique possible label.

The calculation recovers an entire class of Fourier terms, but
finding the nonempty classes remains costly. There are
\(R/2=2^{166096432}\) classes. The [split-prime bound](proth_diffusion_fareymix.md)
gives fewer than \(2^{12188602}\) signed points per original
survivor. Even \(2^{100}\) independent uniform class queries
have probability below \(2^{-153907705}\) of reaching any of
those points over fewer than \(2^{25}\) survivors.
The formula is also a reindexing of the signed second coordinates,
so a sweep still scales with the coordinate range.

## Grouping many classes by the same divisor

At an exact point choose the sign of the first coordinate \(X\)
so that \(X=1\bmod4\). Then \(c=j/X\bmod R/2\) by the
definition of \(b_c\). Group again by \(c\bmod N\),
\(N=2^{u-1}\), taking both signs together.

Use the smaller divisor \(d\) of a nontrivial pair and the
[oriented representation](proth_diffusion_fareyphase.md)
\(d=g b^2+(58/g)l^2,\ g=1,29\), with
\(d\mid gbS+\epsilon l\), \(S=2^u s\). Put
\[
   D=g b^2-(58/g)l^2,\quad V=-2\epsilon b l,\quad
   X=(D+58VS)/d,\quad 2j=(DS-V)/d .
\]
The last two numbers are integral by the orientation and
\(D^2+58V^2=d^2\). Their norm is \(n\), and \(D=d\bmod4\)
gives \(X=1\bmod4\). These are the two coordinates of the
[divisor lift](proth_diffusion_fareywhole.md), allowing a choice of
sign for \(j\). For the sign displayed,
\[
        c=\frac{\epsilon b l}{D}
          =\frac{\beta}{1-58\beta^2}\bmod N,\qquad
        \beta=\frac{\epsilon l}{gb}\bmod N .
\]
The last map is bijective because its difference quotient is an
odd unit. For two different rows at the same residue the determinant
of \((gb,\epsilon l),(g'b',\epsilon'l')\) is a nonzero multiple
of \(N\) and, for equal types, of \(gN\). Collinearity would give
the same reduced fraction since \(gb,l\) are coprime. Across types,
\(29\nmid l\) when \(g=29\), and \(29\nmid b\) when \(g=1\),
so the reduced denominators distinguish the types. The determinant
has square at most \(gg'dd'/58\), by scaling the second coordinate
by \(\sqrt{58}\). Thus distinct rows require
\[
                 dd'\ge 2N^2 .
\]
As every smaller divisor is below \(2^{u+32}\), each
\(d\le2^{u-33}\) occupies its coarse class without any other
row. The corresponding label incidences are exactly its two
[progressions](proth_diffusion_fareypool.md) if \(d\) is below
every candidate square root, as it is in this range.

### One actual class

Use \(p=154579=61^2+58\cdot51^2\), from the
[earlier collision at a smaller exponent](proth_diffusion_fareyfirst.md).
Here \(D=-147137,\ V=\pm6222\), and the two coarse slopes are
\(\pm3111/147137\bmod N\). Since \(51\) is odd the point is
in layer zero. The label residues are 85,665 and 119,416 modulo
\(p\). Direct modular powering verifies all new exclusions.

| First label | Raw incidences | Passed the original sieve | New exclusions |
|---:|---:|---:|---:|
| 85,665 | 434 | 112 | 111 |
| 119,416 | 434 | 120 | 120 |

The one overlap at label 54,497,473 already had factor 102,979,949.
An independent pass scanned all residues modulo 154,579, checked
the 868 labels against 38,826 primes each and verified the product
of the two factors at the overlap. Both calculations gave this
SHA-256 over the 231 new labels in increasing order encoded
as little-endian unsigned 32-bit integers.

~~~text
49a3e6d150cf5309d9710ba6feeb3c914ee036e5da79f8387cded635acc98267
~~~

This gives 47,497,949 composites among 67,108,864 candidates.
The factor for this example was already available from a small
control. The new exclusions use ordinary progression arithmetic.
An efficient method to sum or locate the unknown classes is open.

## Checks and resources

The replay formed 2,720 slope sums, compared 112 with the
weighted floor algorithm, and matched all 120 complete class sums
with independent physical enumeration, including the two signed
residues. It checked 240 phase shifts at exponents from 33 to
1,024. At \(u=10\) with every odd \(1\le s<16\), it decoded
all 16,384 classes and compared with positive integer solutions
including the known centers. Exactly 30 signed classes were
nonempty. There were 258 additional comparisons with the
divisor formula, including 14 distinct-row collisions satisfying
the determinant bound.

The one-thread low-priority M4 run used 0.5874 CPU seconds on the
controls and 1.1715 on the target, 2.92 seconds elapsed and
120,651,776 peak resident bytes. An earlier run before adding
the divisor checks used 1.7030 CPU seconds. The independent
factor check took 0.5632 CPU seconds, 1.82 elapsed and
60,358,656 peak resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycoset.py
~~~
