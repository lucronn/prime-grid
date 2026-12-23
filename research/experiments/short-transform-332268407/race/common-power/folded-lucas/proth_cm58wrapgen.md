# A shared rational series for the integer Gaussian traces

Write \(n=1+2^M a,\ M=332192807\). For the
[quadratic list](proth_cm58wrapfirst.md), \(a=29(3073+6i)^2<2^{63}\).
A single rational function of \(Z\) gives any chosen weighted sum
of the integer traces \(B_k(n)\) at dyadic cutoffs \(k\le K\),
modulo \(2^{128}\). Construct the function before selecting \(a\).
Each query uses at most 63 polynomial sections with the **same
denominator**. It needs only the bits of \(a\).

The direct denominator has degree \(K^2/4-1\). For all positive
multipliers \(a\), every constant-coefficient recurrence over
\(\mathbb Z/2^{128}\) computing this sum has order **above
\(K^2/16\)** when \(K\ge2^{20}\) and its weight is nonzero.
This lower bound applies even when the last weight is even.
At the next cutoff \(K=2^{27}\) this exceeds \(2^{50}\).
A full polynomial expansion therefore remains expensive.
[Arithmetic replay](proth_cm58wrapgen.py)

## One identity for all cyclic reductions

In the integral cyclic ring \(X^n=1\) set
\[
 G_k=[w^k]\prod_{j=1}^{n-1}(1+wX^j),\qquad
 B_k(n)=([X^0]-[X^1])(1-(-1)^kG_k).
\]
Use \(B_k(1)=0\). For \(n>1,\ k\ge n\) the definition gives one.
Put \(h(d)=\varphi(d)-\mu(d)\). There is a bivariate identity
\[
 (1-T)\sum_{n\ge1,k\ge0} n B_k(n) X^n T^k
 =
 \sum_{d>1}h(d)\left(
 \frac{1}{1-X^d}-\frac{1}{1-X^d+(XT)^d}\right).                 \tag{1}
\]
Indeed at a root of order \(d\mid n\) the generating function for
the signed product is \((1-T^d)^{n/d}/(1-T)\). The sum of the
coefficient-difference weights at those roots is \(h(d)\), by
the [integer trace formula](proth_cm58wrapfirst.md).
After multiplying by \(1-T\) the two geometric sums over \(n/d\)
give (1). The coefficient of \(T^k\) only uses \(d\le k\).

## Jumping over the fixed binary suffix

Work modulo \(Q=2^{128}\) through degree \(K\) in \(T\), with
\(M\ge128+\lfloor\log_2 K\rfloor\). For odd \(d>1\) define
\[
 u_d=-2^{-M}\bmod d\quad(1\le u_d<d),\qquad
 A_d(t)^d=1-t,\qquad A_d(0)=1 .
\]
An odd \(d\) is invertible in the coefficient ring. Newton
iteration doubles the precision of this uniquely determined
power series. Then
\[
 \sum_{a\ge1,\ k\ge0} B_k(1+2^M a) Z^a T^k
 =
 \sum_{\substack{3\le d\le K\\d\ {\rm odd}}}
 h(d)\frac{Z^{u_d}}{1-Z^d}\frac{1-A_d(T^d)}{1-T}
 \quad\bmod (Q,T^{K+1}).                                       \tag{2}
\]
To see this take \(n=1+2^M a\) in (1). The multiplier \(n\)
disappears modulo \(Q\). For \(d\mid n\),
\((1-t)^{n/d}\) is a \(d\)-th root of \((1-t)^n\).
Through degree \(K\), the latter equals \(1-t\bmod Q\).
Indeed the nonconstant coefficients of \((1-t)^{2^M a}\)
have valuations at least \(M-\lfloor\log_2 K\rfloor\) by
\(\binom{b}{j}=(b/j)\binom{b-1}{j-1}\). Finally the exponents
\(a\) satisfying \(d\mid n\) form the progression
\(u_d+d\mathbb Z_{\ge0}\).

Taking a linear combination of the \(T\)-coefficients gives
\(P(Z)/D(Z)\), with
\[
 D(Z)=\prod_{\substack{3\le d\le K\\d\ {\rm odd}}}(1-Z^d).
\]
The total lengths required to store all the individual root
series are \(O(K\log K)\), since only \(\lfloor K/d\rfloor\)
coefficients after the constant are needed. Combining their
fractions uses a larger polynomial. Since all \(d\) are odd,
\[
                 D(Z)D(-Z)=D(Z^2).
\]
With \(b=a\bmod2\), replace \(P\) by
\(\sum_{j\ge0} Z^j[Z^{2j+b}](P(Z)D(-Z))\), and \(a\) by
\(\lfloor a/2\rfloor\). This preserves the requested coefficient
of \(P/D\) while leaving \(D\) fixed. At zero return \(P(0)\).
For the first 27-bit step the degree of this denominator is
\(2^{52}-1\). At \(K=2^{166096435}\) even the lower bound
below exceeds \(2^{332192866}\) in recurrence order.

## A lower bound valid after lifting

Let \(K\) be the largest dyadic cutoff with nonzero weight
\(\beta\) modulo \(Q\), and \(d\) any odd squarefree integer in
\((K/2,K]\). Smaller cutoffs have no contribution at \(d\).
The coefficient multiplying \(Z^{u_d}/(1-Z^d)\) in the combined
answer is \(\beta h(d)/d\) since \(A_d(t)=1-t/d+O(t^2)\).
Here \(h(d)\) is odd.

If a recurrence of order \(L\) generates the sequence on all
positive \(a\), there is a polynomial \(H(Z)\) of degree at most
\(L\), with \(H(0)=1\), such that \(HP/D\) is a polynomial.
Multiply through by \(D\) and reduce modulo \(\Phi_d(Z)\), the
cyclotomic polynomial. In this quotient every \(1-Z^e\) for
other odd \(e\le K\) is a unit. Indeed its reduction modulo two
has no common root with \(\Phi_d\), since \(d\) is odd and no
other such \(e\) is a multiple of \(d\). An inverse modulo two
lifts by a finite geometric series. Only the term belonging
to \(d\) survives. Thus \(\beta H=0\) in this quotient.

The cyclotomic polynomial is monic, so the quotient is free
over \(\mathbb Z/Q\). As \(\beta\ne0\), reducing \(H\) modulo
two must give a multiple of \(\Phi_d\bmod 2\). Distinct odd
orders give coprime factors modulo two. Consequently
\[
                 L\ \ge\!
 \sum_{\substack{K/2<d\le K\\d\ {\rm odd},\ \mu(d)\ne0}}\varphi(d).
\]
For each odd \(d\) in the range the ratio \(\varphi(d)/d\)
times the squarefree indicator is at least
\(1-\sum_{p\mid d}1/p-\sum_{p^2\mid d}1\), with primes \(p\).
There are \(K/4\) odd integers there, and at most \(K/(4b)+1\)
of them are divisible by any fixed odd \(b\). Thus the sum of
these ratios is at least
\[
 \frac K4\left(1-2\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}\right)
         -\log K-\sqrt K
 =\frac K4(3-\pi^2/4)-\log K-\sqrt K>K/8
\]
for \(K\ge2^{20}\). Multiplying by \(K/2\) proves the bound.

Every period must contain each such \(d\) as a factor, by
taking \(H=1-Z^{\rm period}\). The minimal period is odd since
(2) is a sum of odd-period sequences. Its logarithm is at least
\(K/2+o(K)\) from the primes in the interval. A deterministic
finite automaton reading the binary digits of arbitrary \(a\)
from the most significant end needs at least the minimal period
in states. Indeed if prefixes \(r,s>0\) end in the same state,
append all words of length \(b\) with \(2^b\) at least the period.
Agreement on these suffixes forces \(2^b(r-s)\) to be a period.
Oddness makes \(r,s\) equal modulo the minimal period.

## Restricting to the quadratic progression

For the sequence of **all** integer labels \(i\ge0\), any split
prime \(K/2<p\le K,\ p>29,\ (-58/p)=1\) forces degree \(p-1\).
Indeed the condition on \(a=29(3073+6i)^2\) becomes two distinct
residues \(u,v\bmod p\), replacing the numerator \(Z^{u_p}\)
by \(Z^u+Z^v\). This polynomial is nonzero at every primitive
\(p\)-th root modulo two. The same unit argument applies.

At the already computed [26-bit stage](proth_cm58wrapfirst.md),
946,391 such primes give order at least 31,755,612,454,912.
These are bounds for unbounded streams. The intended finite
list contains \(2^{26}\) positions, and an algorithm specialized
to that list can use other representations.

## Controls and cost

Literal cyclic products agreed with (1) on 1,495 coefficients.
At the prize exponent the replay combined cutoffs \(4,8,16,32,64\)
with weights \(1,3,9,27,81\) and constructed a denominator of
degree 1,023. Ten selected raw labels agreed with independent
direct divisibility and integer binomial checks. Five gave
nonzero values. These labels were chosen to exercise both
outcomes at small cutoffs.

For \(\beta_K=1,\ \beta_{K/2}=3\), binary polynomial GCDs
provided the following checks.

| \(K\) | Forced degree from the upper interval | Actual reduced degree |
|---:|---:|---:|
| 8 | 10 | 13 |
| 16 | 30 | 41 |
| 32 | 126 | 157 |
| 64 | 510 | 612 |
| 128 | 2,066 | 2,513 |

The final single-thread nice-19 replay used 0.32344 internal
CPU seconds, 0.64 elapsed and 33,472,512 peak resident bytes.
Earlier controls were additional. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapgen.py
~~~
