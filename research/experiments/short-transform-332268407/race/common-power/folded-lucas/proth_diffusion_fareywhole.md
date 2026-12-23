# Two exact inequalities for the whole multiplier-29 candidate

Take \(S=2^u,\ u=166\,096\,403,\ n=1+58S^2=1+29\cdot2^{332192807}\).
Positive integer solutions of
\[
                     x^2+58y^2=n
\]
correspond bijectively to unordered factor pairs of \(n\).
The point \((1,S)\) is always present. **Any other point gives
two proper factors, and the absence of any other point proves
primality.** Their count including the initial point has parity
equal to the [full raw screening bit](proth_diffusion_filter.md).
The count of primitive points has parity equal to the primality
indicator. The first candidate's answer remains open.
[Arithmetic and controls](proth_diffusion_fareywhole.py)

The [earlier real quadratic calculation](proth_diffusion_orbits.md)
uses \(x^2-58y^2\) with a cutoff from its fundamental unit.
Here the positive form uses the known point, a direct map from
every divisor and two tests on differences of squares. The
[eight interval tests](proth_diffusion_fareywedges.md) concerned
a single coordinate in the earlier expansion.

## Two wedge tests

Apart from \((1,S)\), count
\[
 \boxed{j^2+Av=4^{u-t},\qquad
         |Uv-W2^{2t-1}A|=1,\qquad
         (U,W)\in\{(1,29),(29,1)\}}
\]
with \(j,A,v\) positive odd and \(1\le t\le\lfloor u/2\rfloor+1\),
\(t<u\). Since the tested quantity is odd, its indicator is the
XOR of the strict comparisons \(Uv-W2^{2t-1}A>-2\) and
\(Uv-W2^{2t-1}A>2\). Each product is
\((2^{u-t}-j)(2^{u-t}+j)\), with coprime factors.

Indeed \(x\) is odd and \(x^2=1\bmod29\), so \(x=58a+\epsilon\)
with \(a>0,\ \epsilon=\pm1\) at every extra point. Reduction
modulo eight forces \(y\) even. Write \(y=2^t j,\ B=2^{2t-1}\)
and \(X=2^{u-t}\). Then \(0<y<S\) and
\[
                   a(29a+\epsilon)=B(X^2-j^2).
\]
Exactly one factor on the left is even and its exact power of
two is \(B\). When \(a\) is even set \(A=a/B,\ v=29a+\epsilon\).
When \(a\) is odd set \(A=(29a+\epsilon)/B,\ v=a\). These give
the first and second tests respectively. Conversely let
\(\delta=Uv-WBA\). The two tests recover \(x=58BA+\delta\)
and \(x=58v-\delta\) respectively, with \(y=2^t j\) in both.
The bound \(B\le WBA\le Uv+1<29X^2\) implies \(4t<2u+6\),
giving the stated last layer.

## Why the positive norm sees every factor

The argument works for any positive integer \(S\) such that
\(n=1+58S^2\) is nonsquare. This holds for every dyadic \(S\)
because \(n=2\bmod3\).

For any point define \(g_\pm=\gcd(n,Sx\pm y)\).
Then \(g_+g_-=n\). To see this, their underlying product is
\(n(S^2-y^2)\). If a prime \(p\mid n\) divides both expressions,
then \(p\mid x,y\), so \(S^2-y^2\) is a unit modulo \(p\).
If it divides just one expression, that one contains the full
power of \(p\) in \(n\). These statements also cover the known
point, which gives \(\{1,n\}\).

Two points with the same unordered pair can be given signs on
\(y\) making both ordered pairs identical. The cross products
\((Sx_1-y_1)(Sx_2+y_2)\) and \((Sx_1+y_1)(Sx_2-y_2)\) are both
divisible by \(n\). Their difference shows
\(n\mid x_1y_2-x_2y_1\), since \(2S\) is a unit. The determinant
has absolute value at most \(n/\sqrt{58}<n\) by scaling the
second coordinates by \(\sqrt{58}\). It must vanish, and the
vectors have equal norm and positive first entries. This proves
uniqueness for each unordered pair.

For existence take \(d\mid n\), \(s=S^{-1}\bmod d\), with
\(s=0\) allowed at \(d=1\). On the lattice \(P=dZ+sU\) use
\[
             \frac{P^2+58U^2}{d}
          =dZ^2+2sZU+\frac{s^2+58}{d}U^2 .
\]
It is integral since \(s^2+58=0\bmod d\) and its Gram determinant
is 58. Reduce a basis by subtracting nearest multiples and swapping
the shorter vector first. For the resulting Gram matrix
\((a,b;b,c)\) we have \(2|b|\le a\le c\), so \(3a^2\le232\).
Checking \(a=1,\ldots,8\) with \(ac=b^2+58\) leaves just
\((1,0,58)\) and \((2,0,29)\). Thus the first vector has
\(P^2+58U^2=q d\) for \(q=1\) or 2.

Set
\[
                H=(P^2-58U^2)/q,\qquad V=2PU/q .
\]
If \(q=2\) then \(P\) is even, so both are integral. We have
\(H^2+58V^2=d^2\) and \(H\equiv sV\bmod d\) by substitution.
No prime \(p\mid d\) divides \(V\). Otherwise \(p\mid P,U\)
by the norm equation and \(p\nmid58\). In the integral form
above \(p\mid U\) forces \(p\mid q\), impossible since \(d\)
is odd. Now put
\[
                   x=(H+58SV)/d,\qquad y=(SH-V)/d .
\]
The congruence for \(H\) assures integrality, and the norm is
\(n\). Neither coordinate vanishes since \(n\) is odd and
nonsquare. Finally \(Sx-y=nV/d\), giving \(g_-=n/d\).
Taking absolute values preserves the unordered pair. This
proves the claimed bijection.

A point is primitive exactly when its two factors are coprime.
Indeed a common prime of the factors divides both coordinates,
and the converse follows from the norm. Hence the total count
is \(\tau(n)/2\), and the primitive count is
\(2^{\omega(n)-1}\) by assigning each entire prime power to
one of the factors. A dyadic candidate with just one distinct
prime divisor \(p\) has \(n=p^e\) with odd \(e\). Then
\(p\equiv1\bmod 2^{2u+1}\) since the geometric sum is odd.
If \(e\ge3\), already \(p^3>n\) for \(u\ge1\).
This proves the exact parity criterion.

## Cost of a local square screen

Take any positive odd modulus \(M\le2^{83\,048\,201}\). At the
target, the second wedge at \(t=1\) alone has at least
\(2^{83\,048\,193}\) admissible indices \(A\) passing the
real bounds, the divisibility rules, and square tests at every
power of two and modulo \(M\).

Write \(M=29^e m,\ 29\nmid m,\ X=2^{u-1}\). Take \(0<A<X\)
in the single progression
\[
          A=1\bmod8,\quad A=0\bmod m,\quad
          2A+1=0\bmod 29^{e+1}.
\]
Then \(v=(2A+1)/29\) is positive odd and \(Av<X^2\).
The proposed square \(X^2-Av\) equals \(X^2\bmod M\) since
\(M\mid Av\). It is \(1\bmod8\), so it has a square root
modulo every power of two. This last assertion follows by
induction, adding \(2^{k-1}\) to an odd root modulo \(2^k\)
when needed to toggle the next bit for \(k\ge3\).
The progression has period \(232M\), leaving at least
\(\lfloor X/(232M)\rfloor\ge2^{83\,048\,193}\) terms. The
obstruction applies to enumerating the survivors of these fixed
local tests. Computing their combined answer remains open.

## Checks

Direct enumeration matched 1,778 lifts through \(1\le S\le512\),
including 377 extra points and three imprimitive points on
the positive lists. For dyadic \(S\) through \(u=16\), direct
enumeration matched all 36 points from the wedge tests, and
the primitive parity matched four primes identified by FLINT.
At \(u=39\) the composite
\(31^2\cdot18\,240\,816\,216\,870\,055\,185\,473\) has three
points, of which two are primitive. Across 35 small local
progression checks, 18,850 indices passed the stated tests
and one gave an actual square. These counts include overlapping
progressions.

The final low-priority single-thread M4 replay used 0.089
internal CPU seconds, 0.45 seconds elapsed and 34,701,312 peak
resident bytes. Pilots were additional. GPU and Colab use was
zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywhole.py
~~~
