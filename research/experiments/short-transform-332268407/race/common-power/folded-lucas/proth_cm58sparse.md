# Sparse squares for the two theta examples

Starting from the two indices in the [theta calculation](proth_cm58theta.md)
and \(u=12\), a square-relation search recovered **\(R_3=1,0\)**
without supplied factors. It inspected 57,278 and 24,332 pairs,
respectively, taking 0.471 CPU seconds together.

At the prize exponent the same method fails on **every** label,
even after increasing the coordinate bound from 256 to \(2^{1024}\).
After division by all primes through 4,096 every nonconstant row
still exceeds \(2^{163754690}\) in absolute value. Pairing equal
cofactors of arbitrary size also fails. An independent argument
bounds the rank even when allowing unknown square factors.
[Arithmetic replay](proth_cm58sparse.py)

## Producing a second point

Write \(S=2^u s,\ s=3073+6i,\ n=1+58S^2\). The built-in
square root \(58S\) of \(-58\) yields the integer identity
\[
    (a+58Sb)^2=58b^2 n+T_{a,b},\qquad
    T_{a,b}=116Sab+a^2-58b^2 .
\]
The [earlier inverse search](proth_diffusion_fareyinversejump.md)
tests for an individual small square after a transformation.
Here we seek a product of signed \(T\)'s that is a perfect
square. The two sparse terms also let us bound the entire prime
support through a cutoff by just one modular power per odd prime.

Take \(|a|,b\le H,\ b>0,\ \gcd(a,b)=1\), dropping \(29\mid a\)
except for the constant \(T_{0,1}=-58\). The restriction removes
proportional rows as shown below. Strip all primes through
\(B\) from each \(T\) by repeated gcd with a primorial. When
the absolute remainder is at most \(B^2\), it is one or a prime.
Keep a parity column for the sign, for each small prime and
for each such larger prime. Binary elimination with the subset
of originating rows attached returns dependencies. Check
\[
       z^2=\prod T_{a,b},\quad X=\prod(a+58Sb)\bmod n,\quad
       d=\gcd(X-z,n)
\]
and stop at the first proper \(d\). For \(H=256,\ B=4096\)
the two runs gave the following results.

| Index | Probes | Rows kept | Dependencies tried | Winning length | \(d\) |
|---:|---:|---:|---:|---:|---:|
| 1,203 | 57,278 | 3,928 | 5 | 125 | 446,253,013 |
| 1,369 | 24,332 | 3,194 | 2 | 127 | 1,259,270,417 |

FLINT certified that \(d\) and \(q=n/d\) are distinct primes.
Their complementary primes were 230,930,813 and 98,443,249.
Take \(r\equiv58S\bmod d\) and \(r\equiv-58S\bmod q\).
Apply Euclidean division to \(n,r\) until the first remainder
\(x\) with \(x^2\le n\), and take \(y\) to be the absolute
coefficient of \(r\) in that remainder. In both cases direct
substitution verifies an extra point. By the
[point count](proth_diffusion_fareywhole.md) exactly two points
exist, and the known one contributes zero. Thus the other
point's weight gives the whole answer.

| Index | \((x,y)\) | \(A\) from \(\pm x=1+58A\) | \(5^{v_4(A)}\bmod125\) |
|---:|---:|---:|---:|
| 1,203 | (151602431, 37155376) | 2,613,835 | 1 |
| 1,369 | (287865601, 26619952) | 4,963,200 | 0 |

The computation goes through a factor discovery. Exhausting
the row box by itself gives no value for the coefficient.

## Bounding the small-prime part of every row at once

Set \(u=166096403,\ s_{\max}=402656251,\ H=2^h\).
For nonconstant rows put \(D=a^2-58b^2,\ Y=sab\). Then
\[
   |D|\le58H^2,\qquad 0<|Y|\le s_{\max}H^2,\qquad
   T=116\cdot2^uY+D.
\]
For each odd prime \(p\le B\) take the first power \(Q=p^k\)
above \(2^{4h+68}\). Calculate
\[
  m_p=\min_{1\le j\le s_{\max} H^2}
               \left|116\cdot2^u j\bmod Q\right|_{\rm centered}.
\]
Do this by Euclidean division of \(Q\) by \(116\cdot2^u\bmod Q\),
tracking absolute coefficients of the second argument. The last
remainder with coefficient at most the cutoff gives the minimum
by best approximation of the second kind. This includes the
zero remainder if its coefficient is allowed. The replay checks
all multipliers modulo 2 through 35 at five small cutoffs against
exhaustive search.

In both full-sized tests every \(m_p>58H^2\). Consequently
\(p^k\nmid T\) on the **whole box**. Define \(M\) by summing the
bit lengths of \(p^{k-1}\) over the tested primes. The product
of their powers dividing \(|T|\) is below \(2^M\). Primitivity
also gives \(v_2(T)\le1\) by reduction modulo four. Since
\(|T|>2^{u+18}\), the cofactor \(V\) after stripping the full
base satisfies \(V>2^{u+17-M}\).

| \(h\) | \(B\) | Odd primes | Minimum bit length of \(m_p\) | \(M\) | Exponent in lower bound on \(V\) |
|---:|---:|---:|---:|---:|---:|
| 128 | 65,536 | 6,541 | 283 | 3,749,657 | 162,346,763 |
| 1,024 | 4,096 | 563 | 2,083 | 2,341,730 | 163,754,690 |

For two distinct normalized nonconstant rows of the same label,
\[
 \gcd(T_{a,b},T_{c,d})\mid
 (a^2-58b^2)cd-(c^2-58d^2)ab=(ad-bc)(ac+58bd).
\]
The first factor is nonzero by primitivity and positive
denominators. The second is nonzero because \(29\nmid ac\).
The absolute determinant is at most \(116H^4<2^{4h+7}\).
Thus no two rows have equal \(V\). More generally, suppose every
remaining factor occurrence must pair with an equal occurrence
in a **different** row. For a selected row, its cofactor divides
the product of its gcds with the other rows. This requires at
least \(2+\lfloor(u+17-M)/(4h+7)\rfloor\) rows, respectively
312,808 and 39,912. This bound concerns external matching.

## A second obstruction allowing arbitrary square factors

For every prize label the 239,972 normalized nonconstant rows
through \(H=451\) have rank at least **239,884** in
\(\mathbb Q^\times/(\mathbb Q^\times)^2\). To prove this, a
relation means a subset whose product is a square. Assign
each subset its length modulo two and the prime exponent
parities of the product of all its \(|ab|\). This linear map
is injective on the space of relations. Indeed, the following
argument excludes every nonempty relation in its kernel.

Take \(H\le 2^h\) and \(2m\) distinct rows. Set
\[
 L_j=|a_j|b_j,\quad D_j=\operatorname{sgn}(a_j)(a_j^2-58b_j^2),
 \quad F(Z)=\prod_{j=1}^{2m}(L_j Z+D_j),\quad Z_*=116S .
\]
Here \(F(Z_*)=\prod|T_j|\), and all roots are distinct by the
determinant argument. Suppose \(\prod L_j=c^2\). Let
\(L=\operatorname{lcm}_j L_j\le2^\ell\). We claim \(F(Z_*)\)
cannot be a square if
\[
                  u\ge 1+2m(3h+11+\ell).                      \tag{1}
\]

Expand at infinity using the analytic branch with constant one,
\[
 \prod_j(1+(D_j/L_j)t)^{1/2}=\sum_{i\ge0}c_i t^i,\qquad
 P(Z)=c\sum_{i=0}^m c_i Z^{m-i}.
\]
The binomial denominators divide \(4^i\) at degree \(i\)
by the Catalan formula. Hence \(D=(4L)^m\) clears the denominators
of \(P\). Since \(|D_j/L_j|\le58H\), on \(|t|=2^{-h-7}\)
the product has absolute value at most \((3/2)^m\). Cauchy's
estimate gives \(|c_i|\le2^{m+(h+7)i}\). With \(c\le2^{2hm}\)
the omitted tail satisfies
\[
   |\sqrt{F(Z_*)}-P(Z_*)|\le
       2^{m(3h+8)+h+8-u}< 1/D .
\]
Thus an integer square root would equal \(P(Z_*)\) exactly.

But \(E=D^2(F-P^2)\) is a nonzero integer polynomial since \(F\)
has simple roots. The sum of absolute coefficients of \(P\)
is at most \(2^{m(3h+9)}\), and that of \(F\) is at most
\(2^{2m(2h+6)}\). Hence every coefficient of \(E\) has absolute
value at most \(2^{1+2m(3h+11+\ell)}\le2^u<Z_*\). If \(E(Z_*)=0\),
its lowest nonzero coefficient must be divisible by \(Z_*\),
a contradiction.

For \(H=451\), coprimality implies each \(L_j\) divides
\(\operatorname{lcm}(1,\ldots,451)\), of bit length 653.
With \(h=9\), (1) requires at most \(u=165820653\) even using
every row. There are 87 primes through 451, so nullity is at
most 88. For the two larger boxes one may take \(\ell=4hm\)
by bounding \(L\) by the product. This excludes even relations
with square leading product through lengths 804 and 284,
respectively. Other leading square classes remain possible.

The final nice-19 single-thread M4 replay used 1.477123 internal
CPU seconds, 1.57 elapsed and 30,638,080 peak resident bytes.
The reduced calculations used 0.470677 CPU seconds and the two
full-box checks used 0.326339 and 0.652134. Pilots were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58sparse.py
~~~
