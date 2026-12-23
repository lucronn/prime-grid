# Prime-order contributions that survive summing 2,048 rows

Take the rational terms in [(2) of the cyclic calculation](proth_cm58wrapbatch.md).
For each \(r=1,\ldots,R\) sum over **all** allowed \(m\), then XOR
these rows. At \(R=2048\) a single periodic row reproducing that
aggregate over the actual \(2^{26}\) labels needs **at least
66,056,189 entries**. Even an XOR of rows of arbitrary periods
needs **at least 208,987 entries** in total.

A separate theorem applies to any sufficiently large \(R\) as
\(n\) varies over \(1\bmod4\). Every prime \(p>44\) in
\(((R+3)/2,R]\) divides the period in \((n-1)/4\) of the aggregate.
The product has natural logarithm \(R/2+o(R)\) by the prime number
theorem. The prize inputs fix more low bits. The finite calculation
above checks them separately. These are restrictions on periodic
tables for a prefix. Further terms can cancel it in the full prime
test. [Replay](proth_cm58wrapwave.py)

## Continuing a row to smaller arguments

Use
\[
 P_r=(1+X^r)(1+X^{r+3})\prod_{j=2}^r(1+X^j),\quad
 D=\deg P_r=(r+1)(r+4)/2,\quad W=(n-5)/4 ,
\]
\[
 t_r(m,n)=(m-r/4)(n+r)-D/2,\qquad
 A_R(n)=\sum_{r=1}^R\sum_{m=\lfloor r/4\rfloor+1}^{W}
                     c_r(t_r(m,n)).
\]
Work over \(\mathbf F_2\). The coefficient \(c_r(t)\) of \(1/P_r\)
extends periodically in both directions. Indeed \(P_r\mid1+X^T\)
for a common multiple \(T\) of the odd root orders times a
sufficiently large power of two. The numerator \((1+X^T)/P_r\)
has degree \(T-D\). Consequently coefficients at \(-D+1,\ldots,-1\)
are zero in the continuation. Every index in the original range
has \(t_r>-D/2\). Thus for \(n\ge R+6\) this is exactly the prefix
of the rational part, including all negative-index cutoffs.

For arbitrary \(n=1\bmod4\) interpret an inverted interval
\(\sum_{m=a}^b\) as \(\sum_{m=b+1}^{a-1}\) when \(b<a\).
This agrees with differencing prefix sums over the binary field.
By partial fractions a row is an XOR of components of odd root
orders \(d\le R+3\), each with period \(P=d2^h\) in coefficient
index. Increasing \(n\) by \(8P\) fixes each old coefficient modulo
its period and adds \(2P\) terms with step \(n+r\). The latter
cancel in pairs. This proves periodicity even for inverted intervals.

## A difference that isolates the double pole

Fix \(p>44\) prime with \((R+3)/2<p\le R\). Only root order \(p\)
can contribute a period divisible by \(p\). In \(P_r\) this order
appears at \(r=p-3\) and \(p\le r\le R\). It has multiplicity one
except at \(r=p\), where it has multiplicity two. Write \(G_p(n)\)
for the sum of these order-\(p\) contributions. It has period \(8p\)
in \(n\). At a simple pole put \(H=P_r/(1+X^p)\).
The component coefficient at index \(t\) is
\[
              \sum_{z^p=1,\ z\ne1} z^{-t}/H(z).
\]
Indeed its numerator over \(1+X^p\) equals \(1/H\) at nonidentity
roots and zero at one. Fourier inversion gives the formula since
\(p=1\) in the field.

On replacing \(n\) by \(n+4p\) the old terms of a simple component
agree and the extra \(p\) terms sum to zero if \(p\nmid n+r\).
Otherwise \(2t=-D\bmod p\) and the summands at \(z,z^{-1}\)
agree by reciprocity of \(H\), so each extra term is zero.

At \(r=p\) write \(H=P_p/(1+X^p)^2\) and use numerator \(B\)
over \(1+X^{2p}\), with \(B=0\bmod(1+X)^2\) and
\(BH=1\bmod\Phi_p^2\). Here \(\Phi_p=1+\cdots+X^{p-1}\).
The sums of the even and odd coefficients of \(B\) separately
vanish, by \(B(1)=B'(1)=0\). When \(p\nmid n\), the step \(n+p\)
is even and prime to \(p\), so the extra \(p\) terms again vanish.
At each old term the change in index is \(p(4m-p)=p\bmod2p\).
Adding the two coefficients amounts to reducing \(B\) modulo
\(1+X^p\). At the nonidentity roots,
\[
   H(z)=(1+z^3)/(1+z),\qquad t=mn-1\bmod p ,
\]
using \(\prod_{j=1}^{p-1}(1+z^j)=1\). Thus for \(p\nmid n\),
\[
 G_p(n+4p)+G_p(n)=\sum_{m=\lfloor p/4\rfloor+1}^W b_p(mn),
 \qquad
 b_p(v)=\sum_{z^p=1,\ z\ne1}\frac{z^{-v}}{1+z+z^{-1}}
       =[(v\bmod p)\equiv-p\bmod3].
\]
For the last equality pair inverses to obtain \(b_p(0)=0\).
The sum of three adjacent values is one away from zero and
zero at zero. Starting at zero this gives the repeated pattern
\(0,b,1+b\) through index \(p\). The endpoint \(b_p(p)=0\)
determines the displayed answer.

At \(n=4\lfloor p/4\rfloor+5\) the difference is zero. For
\(p=3\bmod4\) take \(n=p+6\), giving the single argument
\((p+3)/2\bmod p\) and difference one. For \(p=1\bmod4\)
take \(n=p+16\), giving \(12,28,44\) and again one.
If \(G_p\) had a period prime to \(p\) in \((n-1)/4\), it would
have period dividing two in that variable. Its difference under
a shift by \(p\) would be constant. This contradiction proves
the asserted period requirement since all the other components
together have some period prime to \(p\).

## Computing the contributions on the actual progression

The difference above changes \(n\bmod8\). For
\(n_i=1+29\cdot2^{332192807}(3073+6i)^2\), evaluate each \(G_p\)
directly, using the representative \(n=1+8((n_i-1)/8\bmod p)\).
Only small modular powers enter. The following formulas collapse
the product of the first \(p-1\) factors at every relevant simple
root \(z\). They give \(1/H(z)\) for the corresponding row.

* At \(r=p-3\) the value is \((1+z)^4/(1+z^3)\).
* At \(r=p+s,\ s>0\), it is \(1/P_s(z)\). Hence one can
  maintain the reciprocal of \(\prod_{j=2}^s(1+z^j)\) across all
  such rows, using two more divisions per row.

For \(r=p\) use
\[
 B=H\frac{1+X^2}{1+X^6}\pmod{\Phi_p^2}
\]
with the zero component at one. This holds by squaring the simple
identity for \(H(z)^{-1}\). In the word of length \(2p\) first
divide \(1+X^2\) by \(1+X^6\) on that component, then multiply
by the factors of \(H\) using rotations and XOR.

In either word length, when \(Y=X^a\) has order \(p\) in the
rotation group, the multiplier
\(\sum_{j=0}^{(p-3)/2}Y^{2j+1}\) inverts \(1+Y\) on the primitive
part. Multiplying back gives \(1+\sum_{j=0}^{p-1}Y^j\), and the
full orbit sum annihilates the working word. Each inverse is
checked by multiplication. A geometric sum of rotations is
computed by binary doubling. The same routine sums over \(m\)
with stride \(n+r\), taking the bit at \(Wn-1-r(r+5)/2\)
with the starting shift adjusted for inverted intervals.

At \(R=2048\) there are 137 primes in the stated range. Their
product has 1,445 bits. Every \(G_p(n_i)\) differs from its
value at label zero by some \(1\le i\le9\). The latest first
difference was \(i=9\) for \(p=1217\). For increasing primes,
SHA-256 received \(p\) in four little-endian bytes, the initial
bit in one byte, and the first differing label in four
little-endian bytes. The digest was

~~~text
3559af91f9bb55410f980215588e702f58cb9cc498782a261881e7352d0a0c18
~~~

One more exact check works on the unrestricted index progression.
For \(p=1\bmod12\), the first simple component at \(r=p-3\)
has coefficient \(1+[t=0\bmod p]+b_p(t-2)\), by expanding its
numerator and using the three-term identity. At \(n=p+4\) the
single index is \(1\bmod p\), giving one. At \(n=p+8\) the
indices are \(3,8\bmod p\), giving zero together. When
\(3,7,58\) are squares modulo \(p\), the two residues \(4,8\)
of \(n\) occur on the quadratic progression since the power of
two in the coefficient has odd exponent. The simple component
is unchanged by adding \(4p\), so \(n\bmod8\) is immaterial
here. This argument certifies the first appearance of a period
and allows later rows to cancel it.

## From periodic extensions to the finite interval

For each odd order \(d\) all components together have period \(d\)
in \(i\). Indeed \(n_{i+d}-n_i\) is divisible by \(d2^{332192807}\),
which absorbs the required \(8\cdot2^h\) even if the pole
multiplicity is bounded only by \(\deg P_R\).
Each of the 137 tested \(G_p(n_i)\) therefore has exact period
\(p\). All other orders are prime to that \(p\), so the aggregate
period is a multiple of every one of the tested primes.

On the finite interval suppose an XOR of periodic rows of total
length \(L\) agrees with this prefix. The difference has a
monic annihilating polynomial in the shift of degree at most
\[
               L+\sum_{\substack{d\le2051\\d\ {\rm odd}}}d
                     = L+1,052,676.
\]
Take the product of one polynomial \(1+X^d\) per allowed order
and one for each proposed row length. If the degree is at most
\(2^{26}\), agreement on the interval forces agreement forever
by the recurrence. Then each required prime divides some proposed
length. A length divisible by several of these primes is at least
their product and hence at least their sum. This gives
\(L\ge208,987\). For one row the length would have to reach
the 1,445-bit product. If the degree exceeds \(2^{26}\), the
length already reaches 66,056,189. The finite bounds follow.

## Checks and cost

At all primes \(5\le p\le67\) an independent polynomial inversion
using the original factors checked 529 component words. Literal
oriented sums checked 47,654 terms, including the shift identity.
The final single-thread nice-19 replay used 2.38 CPU seconds,
2.46 elapsed and 30,277,632 peak resident bytes. Pilots were
additional. No GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapwave.py
~~~
