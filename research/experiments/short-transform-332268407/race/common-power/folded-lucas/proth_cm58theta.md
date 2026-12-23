# A single weighted theta coefficient for the CM levels

For \(S=2^u s\) with \(s\) positive, odd and prime to three, put
\(n=1+58S^2\). Level \(k\) of the [CM test](proth_cm58.md)
requires **every** prime \(p\mid n\) to have the form
\(x^2+58\cdot4^k y^2\). For \(1\le k\le u\), the following
one-coordinate weight detects failure whenever \(n\) contains
at most one squared prime and no prime to the fourth power.

Let \(v_4(a)=\max\{j:4^j\mid a\}\) for \(a\ne0\), and put
\(w_k(a)=5^{v_4(a)}\bmod5^k\), \(w_k(0)=0\). Compute
\[
 R_k=[z^{S^2/4}]
 \left(\sum_{a\in\mathbf Z} w_k(a)z^{a(29a+1)/2}\right)
 \left(\sum_{j>0}z^{j^2}\right)\pmod{5^k}.
\]
Then \(R_k\ne0\) always proves compositeness. Under the stated
multiplicity condition \(R_k=0\) exactly when level \(k\) passes.
A residue modulo **125** covers levels 1 through 3. A residue
modulo **15,625** covers all six levels in the
[conductor-depth estimates](proth_cm58depth.md).

This gives a small output with no square roots modulo the candidate
in the coefficient formula. A fast algorithm to extract it at the
prize exponent is still needed. [Single-thread replay](proth_cm58theta.py)

## Decoding the first coordinate

Each positive point \(x^2+58y^2=n\) contributes once. Choose the
unique sign \(X=\pm x\equiv1\bmod58\) and write \(X=1+58a\),
\(y=2j>0\). The norm equation becomes \(a(29a+1)/2+j^2=S^2/4\).
The known point has \(a=0\). Also the weight has period \(4^k\)
by the identity
\[
             w_k(a)=1+4\sum_{\ell=1}^k5^{\ell-1}[4^\ell\mid a]
                         \pmod{5^k}.
\]

Use the [typed divisor rows](proth_diffusion_fareyphase.md) for
\(1<d<n,\ d\mid n\). Write \(g=1\) or \(29,\ h=58/g\),
\(d=gb^2+hc^2,\ b,c>0,\ b\) odd. Choose the sign \(\epsilon\)
giving integer \(Q=(gbS+\epsilon c)/d\) and
\(P=(hcS-\epsilon b)/d\). Then \(P\) is odd,
\(hcQ-gbP=\epsilon\) and \(x=gbP+hcQ\). Consequently
\[
  a=\begin{cases}
       \epsilon bP & g=29,\\
       -2\epsilon cQ & g=1.
     \end{cases}
\]
The first type has \(a\) odd. In the second, \(d\) and \(gb\)
are odd, so \(v_2(Q)=v_2(c)\) whenever \(v_2(c)<u\), and both
are at least \(u\) otherwise. Thus
\[
 [4^\ell\mid a]=[g=1,\ 2^\ell\mid c],\qquad 1\le\ell\le u.       \tag{1}
\]
The trivial pair has identity class at all these levels too.

For the [ideal classes](proth_cm58depth.md) choose the prime
orientation at each \(p\mid n\) dividing \(1+S\sqrt{-58}\).
The class of its divisor \(d\) records \(g\) and signed slope
\(\pm c/(gb)\) modulo \(2^\ell\). This is additive in
\(C_2\times C_{2^\ell}\), with phase law
\((t+t')/(1-58tt')\). Reversing the orientation negates the
phase and preserves (1). Since the total class is zero, the
complementary divisor has inverse class. The
[norm bijection](proth_diffusion_fareywhole.md) counts each
pair once. A prime factor fails a level precisely when its
class is nonidentity there. Hence **every point** has
\(4^k\mid a\) if and only if the level passes. This statement
allows all multiplicities.

## Why one residue retains the first failure

Let \(\ell\) be the earliest failed level among \(1,\ldots,k\).
For \(\ell>1\) every divisor has identity class at level \(\ell-1\).
At \(\ell=1\) the first available quotient is \(C_2\times C_2\),
combining the ordinary genus and the first phase bit. At later
levels the kernel of reduction to the previous level is \(C_2\).
Write \(C\) for the number of points with \(v_4(a)=\ell-1\).
Then \(R_k=5^{\ell-1}C\bmod5^\ell\).

Draw one divisor uniformly, by choosing its exponents independently.
Every prime with odd multiplicity supplies a fair parity bit.
Their sum is uniform on a subgroup \(H\) of order 1, 2 or 4.
Under \(\sum_{p^e\parallel n}\lfloor e/2\rfloor\le1\), at most
one remaining multiplicity is even and it must be two. This
supplies its class with probability \(1/3\) and zero otherwise.
If there is no such class outside \(H\), the chance of a nonzero
total is \(1-1/|H|\). With such a class it is \(1-2/(3|H|)\),
where \(|H|\le2\). Since a failure occurs,
\[
           2C/\tau(n)\in\{1/2,3/4,1/3,2/3\}.
\]
The only prime divisors of \(\tau(n)\) here are two and three.
Thus \(C\) is a unit modulo five. This proves the criterion.
The [earlier phase-only counts](proth_diffusion_fareydepth.md)
use the second coordinate and a separate residue per layer.

For the current trial cutoff \(B=2^{24}\) and \(T=2^{26}\)
labels, assume the [joint lift bounds](proth_diffusion_fareyraw.md)
above \(B\). Namely use \(2/(p^3(p-1))\) for fourth powers and
the product of \(2/(p(p-1))\) for two distinct prime squares.
The expected number of additional exceptions in the whole pool
is at most
\[
 T(2/B^3+2/B^2)<4.77\cdot10^{-7},
\]
using \(\sum_{m>B}1/(m(m-1))=1/B\). This is a model assumption
on prime-power incidences. For an actual exception at \(u=34\),
index \(1\,702\,225\), a fourth power of 31 gives \(R_6=230\).
Its reduction modulo five misses the first failure.

## Two limitations on simpler masks

At \(u=12,\ s=3073+6i\) the following two squarefree composites
have **identical counts at every dyadic conductor** for the
second coordinate. Each has the known point with \(v_2(y)=12\)
and one other with \(v_2(y)=4\). All factors exceed \(2^{24}\).
The genus test separates them.

| Index | Prime factors | Extra point \((x,y)\) | CM depth | \(R_3\) |
|---:|---|---|---:|---:|
| 1,203 | \(230930813\cdot446253013\) | \((151602431,37155376)\) | −1 | 1 |
| 1,369 | \(98443249\cdot1259270417\) | \((287865601,26619952)\) | 3 | 0 |

There is also an obstruction to one uniform weight over a small
prime field. For the finite check use \(u=9,\ 0\le i\le11070\)
and retain the 10,978 squarefree inputs. Give a point one of
five types according to odd \(a\), \(v_2(a)=1,3,5\), or the
remaining passing type including \(a=0\). The 64 different
failing count vectors and three passing vectors admit **no**
linear score over any of \(\mathbf F_2,\mathbf F_3,\mathbf F_5,
\mathbf F_7\) from which level three can be recovered. The
replay checks each of the 3,734 nonzero weights up to scaling.
Every weight gives the same score to some passing and failing
inputs, ruling out arbitrary decoding of that score.

A separate algebraic obstruction permits even weights on individual
classes, where opposite classes have equal weight. In an abstract
cyclic subgroup of order four generated by \(g\), consider any
zero-sum list of squarefree prime classes, counting subsets up
to complementation. Suppose an additive score must vanish exactly
when every class is zero. One identity input forces weight zero
at the identity. The list \(2g,2g\) forces a nonzero weight at
\(2g\). Let \(A,B\) count unordered pairs with classes \(\pm g\)
and \(2g\), respectively. The list \(g,g,2g\) has \(B/A=1/2\).
For \(m\ge2\), take \(m\) copies of each of \(g,-g\), or
\(m+2,m-2\) copies. Then
\[
           A=4^{m-1},\qquad B/A=1/2\mp2^{-m}.
\]
For instance evaluate \(\prod_j(1+X^{r_j})\) at the four fourth
roots, with classes \(r_jg\). At \(1,-1,i,-i\) the values are
\(4^m,0,\pm2^m,\pm2^m\), yielding the formula by inversion.
Over any odd prime field generated multiplicatively by \(2,-1\)
these ratios cover the whole field, forcing a cancellation.
This last argument concerns all zero-sum class lists. Its use
on actual labels would require realizing the chosen lists.

## Checks and cost

Direct square scanning at \(u=7\), for \(s=1+6i,\ 0\le i<64\)
and the first four archive multipliers, recovered 178 points on
68 inputs. The weighted coefficient, divisor lifts, Cornacchia
depths and actual modular root chains using known factors agreed.
The larger \(u=9\) check used factorizations and divisor lifts.

| Level | Labels passing CM at \(u=9\) |
|---:|---:|
| 1 | 2,724 |
| 2 | 2,154 |
| 3 | 1,935 |
| 4 | 1,843 |
| 5 | 1,812 |
| 6 | 1,800 |

There were 1,791 primes. Across all 11,071 labels the only
coefficient discrepancy occurred at level one on the sole input
outside the multiplicity condition. The other 92 nonsquarefree
labels agreed on every level.

The direct scan still visits \(S/2\) positions per label, at
least \(2^{166\,096\,402}\) at prize scale. The replay took
0.372838 internal CPU seconds, 0.49 elapsed, and 35,471,360
peak resident bytes. Pilots were additional. GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58theta.py
~~~
