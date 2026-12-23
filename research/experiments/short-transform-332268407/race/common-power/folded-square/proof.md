# Recovering bits of prime powers by counting squares in a band

For an odd \(n>1\), fold a residue toward zero by taking the smaller
of \(r\) and \(n-r\), with \(0\le r<n\). Write
\[
 C_n(B)=\#\{1\le i\le(n-1)/2:\ 0<\min(i^2\bmod n,(-i^2)\bmod n)\le B\}
 \qquad (0\le B\le (n-1)/2).
\]
The strict exclusion of zero matters for repeated prime factors.

**Interval identity.** For every such \(n,B\),
\[
 \boxed{\displaystyle C_n(B)\equiv
 \sum_{\substack{q^e\parallel n\\q\equiv3\bmod4}}
 \sum_{a=1}^e \left\lfloor\frac{Bq^a}{n}\right\rfloor\pmod 2.}
\]
In particular, for any integer \(b\ge2\), taking \(B=\lfloor n/b\rfloor\)
replaces the summand by \(\lfloor q^a/b\rfloor\). For \(b=2^h\) this
reads bit \(h\), starting at bit zero, of the bitwise XOR of the prime
powers on the right. Bit zero itself is \((n-1)/2\bmod2\).
For \(n=2047=23\cdot89\), these bits decode 23. More generally, for a
semiprime \(n=qr\equiv3\bmod4\) with \(q\equiv3\bmod4\), they recover
the entire factor \(q\). This also shows the strength required of an
algorithm for arbitrary widths. The [batch construction](batch.md)
uses one fixed modulus with adjustable width to locate individual primes.

## Proof

Let \(\rho_n(c)\) count all roots of \(i^2=c\bmod n\). For \(0<c<n\)
the paired multiplicity \(T(c)=(\rho_n(c)+\rho_n(-c))/2\) is the number
of roots up to sign of the two equations together. Define
\(T(0)=\rho_n(0)\), so the total mass is \(n\).

At \(q^e\parallel n\), a zero residue has \(q^{\lfloor e/2\rfloor}\)
roots, an odd number. If \(s=v_q(c)<e\), there are zero roots unless
\(s\) is even and the unit part is a square, in which case there are
\(2q^{s/2}\) by lifting the two unit roots. If two or more prime powers
fail to divide \(c\), each root count is divisible by four. When exactly
one fails, the two equations have the same number of local roots for
\(q\equiv1\bmod4\); for \(q\equiv3\bmod4\) exactly one has roots when
\(s\) is even. Hence \(T(c)\) is odd precisely when just one prime power
fails, that prime is 3 modulo 4 and \(s\) is even.

Equivalently, in \(\mathbf F_2[X]/(X^n-1)\) one has
\[
 J(X)=\sum_{i=1}^{(n-1)/2}(X^{i^2}+X^{-i^2})
 =\sum_{\substack{q^e\parallel n\\q\equiv3\bmod4}}
   \sum_{a=1}^e\sum_{j=1}^{q^a-1}X^{jn/q^a}.
\]
Indeed at \(c\ne0\) exactly \(s+1\) terms on the right contribute in
the single missing prime case. The two contributions at zero cancel on
the left. Summing coefficients from 1 to \(B\) proves the formula.
For \(B=\lfloor n/b\rfloor\), nested division by the integer \(n/q^a\)
gives \(\lfloor q^a/b\rfloor\).

## The high bits of a Mersenne number

For \(n=2^p-1\) with odd prime \(p\), no proper power is possible.
An even power conflicts with \(n\equiv7\bmod8\). For an odd exponent
\(e>1\), the factor \((q^e+1)/(q+1)\) would be an odd divisor of
\(2^p\) greater than one. Every prime factor is \(1\bmod 2p\) by the
order of 2. If \(n\) is composite then every prime power dividing it is
at most \(n/(2p+1)\). Thus for **any** \(1\le B<2p+1\) the count
\(C_n(B)\) is even on composites, while on primes its parity is \(B\bmod2\).

In particular, with \(B=2^{p-h}-1\), each of the top
\(\lfloor\log_2(2p+1)\rfloor\) bit positions separately decides primality.
This gives 29 choices at both large exponents. Taking the [reported
trial depths](../../broad-screen/ranking.json) as correct increases
the counts to 82 for \(332268407\) and 84 for \(337223773\). These are
alternatives for extracting the same bit, hence provide no independent
statistical evidence. For \(B=1\) the condition recovers the familiar
count of square roots of unity up to sign.

## Why directly sampling the polynomial fails

At an \(n\)-th root of unity \(x\) in characteristic two with order
\(t\), the block of exponents for \(q^a\) sums to 1 exactly when
\(t\nmid n/q^a\), by a geometric sum. Consequently
\[
 J(x)=\sum_{q\equiv3\bmod4}v_q(t)\bmod2=(t-1)/2\bmod2.
\]
For a Mersenne modulus all nonzero elements of \(\mathbf F_{2^p}\)
are available. When \(n\equiv3\bmod4\), returning 0 requires at least
one prime \(q\equiv3\bmod4\) to divide the index \(n/t\). The probability
of that event for a given \(q\) is \(1/q\). With all factors above
\(2^b\) the union bound is at most \(\lfloor p/b\rfloor 2^{-b}\).
For the two reported depths the respective bounds are **below
\(2^{-60}\) and \(2^{-62}\)**, even conditional on a composite input.
Without any trial information, the odd order of 2 forces every such
\(q\) to be \(7\bmod8\). These possible primes are at least \(2p+1\)
and spaced by \(8p\). The sum is bounded by
\(1/(2p+1)+(1+\log p)/(8p)\), below \(10^{-8}\) at both exponents.

## The real Fourier transform and a second exact test

A prime \(n\equiv3\bmod4\) has \(T(c)=1\) everywhere. The deviation
from this flat sequence on composites has a simple formula. The Fourier
transform of \(T\) at \(k\) is the real part of the quadratic Gauss sum
\(G_n(k)=\sum_{x\bmod n}\exp(2\pi i kx^2/n)\). For \(g=(k,n)\),
\(d=n/g\), it equals the real part of \(gG_d(k/g)\). A primitive
quadratic Gauss sum at odd \(d\) has squared magnitude \(d\), by the
invertible substitution \((x-y,x+y)\), and conjugation multiplies it
by \((-1/d)\). The latter follows at a prime by counting square roots,
at prime powers by the recurrence \(G_{\ell^a}(u)=\ell G_{\ell^{a-2}}(u)\)
for \(\ell\nmid u,\ a\ge2\), and at coprime products by CRT.
Hence for \(k\ne0\bmod n\)
\[
 |\widehat T(k)|^2=
 \begin{cases}
 ng& d\equiv1\bmod4,\\
 0&d\equiv3\bmod4 .
 \end{cases}
\]
If \(n\equiv3\bmod4\), **every nonzero frequency with a nonzero
coefficient gives a proper factor by one gcd**. For the 58 known
prime factors in the saved large Mersenne records, the formula gives
a nonzero coefficient at the factor itself in 35 cases and a zero
real part in 23. This classification uses the known factors.

By Fourier inversion, with \(c_d(s)\) the Ramanujan sum of primitive
\(d\)-th roots raised to \(s\),
\[
 \sum_{a\bmod n}(T(a)-1)(T(a+s)-1)=
 \sum_{\substack{d\mid n,\ d>1\\d\equiv1\bmod4}} (n/d)c_d(s).
\]
At \(s=0\), divide by \(n\) to obtain the sum of \(\varphi(d)/d\).
Every composite has a divisor of the indicated kind, either a prime
1 modulo 4 or a product of two primes 3 modulo 4, with repetitions
allowed. Thus the mean square deviation is zero for primes 3 modulo
4 and at least \(4/9\) for composites. Estimating it from samples of
the nonzero spectrum faces the same factor obstruction.

For \(n=qr,\ q\equiv3,\ r\equiv1\bmod4\) prime, CRT gives
\(T(a)=1+(a/r)\) even when \(a\) is divisible by either factor.
In this case the second moment is \(n-q\), and the cumulative count
equals \(B+\sum_{a=1}^B(a/r)\). Finding the bit at general widths
without knowing the factor remains open.

## Checks

[check.py](check.py) checks the coefficient and interval laws for
all 1,024 odd moduli from 3 through 2,049, including 194 with a repeated
prime factor. All 524,800 interval counts and 6,561 autocorrelations
agree. A second scan computes the bits from integer distances for
\(2^p-1,\ 2\le p\le20\). A separate check tests all 101,493 positions
in 35 semiprime examples. The large-size bounds use small integers and
Arb intervals, and the archive checks use modular powers of 2.
[Results](result.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
