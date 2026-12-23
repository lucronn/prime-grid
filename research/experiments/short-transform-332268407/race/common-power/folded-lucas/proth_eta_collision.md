# Additive collisions of roots of unity in characteristic two

For \(n=1+2^m h,\ m=332192807,\ h=2+3t,\ 0\le t<2^{26}\),
the existence of \(x\) with \(x^n=(x+1)^n=1\) over
\(\overline{\mathbf F}_2\) proves compositeness. One polynomial gcd
of degree at most 402,653,182 decides this. Across the whole family,
every positive detection requires a factor of one shared integer.
Even granting its prime divisors for free, a rough-number model gives
less than **1.728×** filtering after the [31-bit sieve](proth_eta_band31.py).
The required polynomial arithmetic further reduces its value for
prime discovery. [Replay](proth_eta_collision.py)

## Exact reduction and prime safety

Set \(y=x^{2^m}\). Frobenius commutes with addition, permutes the
odd-order roots of unity, and preserves their orders. On the \(n\)-th
roots its inverse is \(x=y^{-h}\), since \(-h2^m=1\bmod n\).
The second condition becomes \((1+y^{-h})(1+y)^h=1\). Thus the
polynomial to evaluate is
\[
 C_h(Y)=(Y+1)^h(Y^h+1)+Y^h.
\]
Write \(h=2^v u\) with \(u\) odd. Then \(C_h=C_u^{2^v}\), and
\(Y^n+1\) is squarefree. In particular
\[
 \gcd(X^n+1,(X+1)^n+1)
       =\gcd(X^n+1,C_u(X)).
\]
Indeed the collision set is stable under Frobenius, and both gcds
are monic and squarefree. Neither 0 nor 1 is a root of \(C_u\).
One can compute \(X^n\bmod C_u\) by binary powering before the gcd,
using \(O(m+\log h)\) polynomial multiplications. The exponent
\(2^m\) acts here in the residue field of characteristic two.
There is no need to lift an additive identity to the 2-adic integers.
In characteristic zero two complex roots of unity differing by one
would include an element of order six, impossible for odd \(n\).

For \(u>1\), let \(q\mid n\) be prime and suppose \(q>2^b\). In
\(\mathbf F_q^\times\), \(-h=2^{-m}\), so every
\(2^i(-h)^j\) with \(i,j\ge0,\ i+28j<b\) belongs to
\(\langle 2\rangle\). These **signed** integers are distinct by
the odd part of \(h\). Their magnitudes are less than \(2^{b-1}\),
except possibly \(2^{b-1}\) itself at \(j=0\), so they remain distinct
modulo \(q\). This proves
\[
 \operatorname{ord}_q(2)\ \ge\ (J+1)(b-14J),
 \qquad J=\lfloor(b-1)/28\rfloor .
\]
If \(q=n\), taking \(b=m\) gives 1,970,572,684,356,035. But the
degree of a primitive \(q\)-th root over \(\mathbf F_2\) is
\(\operatorname{ord}_q(2)\), far above \(\deg C_u=2u\).
Thus a prime at the target size cannot give a collision.

If \(u=1\), \(C_1=Y^2+Y+1\) has only roots of order three and
\(n=2\bmod3\). All 14 candidates with \(h=2^v\), \(v=1,3,\ldots,27\),
already have a factor among \(5,17,257,65537,274177\).
The order argument matters at smaller sizes. At the prime
\(178481=1+2^3\cdot22310\), take a root \(a\) of the irreducible
\(Z^{23}+Z^5+1\). Then \(x=(a^4+a^3+a^2+a)^{47}\) is a collision.

## Using all six transforms

A collision \(x\) gives the six collisions
\[
       x,\quad x+1,\quad 1/x,\quad 1/(x+1),\quad
       x/(x+1),\quad (x+1)/x.
\]
These transformations form \(S_3\). The only possible coincidences
outside \(0,1,\infty\) occur at the roots of \(X^2+X+1\), excluded
by \(3\nmid n\). Let \(j\) be the first positive integer for which
the \(2^j\)-power map sends \(x\) back into these six. Frobenius
commutes with the six transformations, so the first \(j\) sets of
six are disjoint. All satisfy \(C_u=0\), giving
\[
               6j\le2u,\qquad j\le L=67108863 .
\]
The returning transformation has order \(1,2\) or \(3\). In the
first and third cases \(x^{2^{3j}}=x\), so its order divides
\(\gcd(n,2^{3j}-1)\). In the second case all transpositions are
conjugate. Choose a member \(z\) of the six for which
\(z^{2^j}=1/z\). Then
\[
               z+1/z=(z+1)^2/z
\]
is itself an \(n\)-th root fixed by the \(2^j\)-power map. It
differs from 1 because \(z\) has order other than three. Thus here
too \(\gcd(n,2^{3j}-1)>1\).

Every collision therefore exposes a prime factor \(q\) shared with
\[
       P=\prod_{j=1}^{L}(2^{3j}-1),\qquad
       \log_2 P<3L(L+1)/2=6755399340392448.
\]
This claim needs only one factor per detection. Since
\(\operatorname{ord}_q(2)\le3L\), the order bound at \(b=106180\)
also gives \(q<2^{106180}\) for all these detections.

## A wider family of screens and its cost limit

Suppose a screen must expose a nontrivial \(n\)-th root in a field
defined by an irreducible factor of degree \(d\le D\) over
\(\mathbf F_2\). The root order divides \(2^d-1\). Thus all possible
detections require at least one prime of
\(\prod_{d=1}^{D}(2^d-1)\), whose binary logarithm is less than
\(D(D+1)/2\). This covers multiple adaptive polynomial queries,
repeated factors after passage to their residue fields, and Frobenius
images of roots. Over \(\mathbf F_{2^k}\) use \(kD\) in place of \(D\).
For a tower or a tuple one must bound the total field degree containing
the exposed root. A short encoding of a very high-degree factor is
outside a small degree cap.

For a common integer with binary logarithm below \(A\), the number
of distinct prime divisors above \(2^b\) is less than \(A/b\), so
their reciprocal sum is below \(A/(b2^b)\). This inequality is
deterministic. For the following planning estimates, grant all
trial exclusions through \(2^b\) with modeled retention \(31/b\)
starting from 5,262,516 eligible labels. Assume conditional
probability at most \(1/q\) for divisibility by each larger prime
in the shared integer. The union bound then gives modeled retention
at least
\[
                  \frac{31}{b}\left(1-\frac{A}{b2^b}\right).
\]

| Detection rule | \(b\) | Reciprocal tail below | Modeled positions above | Modeled gain below |
|---|---:|---:|---:|---:|
| Additive collision with six transforms | 52 | 0.028847 | 3,046,771 | 1.728× |
| Arbitrary degree cap \(D=402653182\) | 56 | 0.020090 | 2,854,654 | 1.844× |

The estimates concern expected filtering under the specified model.
The large exponents and the 31-bit selection alone give no such
frequency guarantee.

## Replay

The direct gcd and the reduced gcd agree on all 180 cases at
\(m=1,3,5\) and \(0\le t<60\). The 32 collisions give 91 irreducible
factors, with 30, 9 and 52 first returns of orders 1, 2 and 3.
The replay also checks the small prime collision, the 14 power-of-two
exceptions and both modeled bounds using exact rational arithmetic.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_collision.py
~~~
