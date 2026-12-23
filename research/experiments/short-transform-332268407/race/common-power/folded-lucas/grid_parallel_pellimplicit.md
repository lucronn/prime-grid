# Two shared series detecting small orders on the ternary grid

One signed Gaussian binomial at index \(B=2^{219278982}\)
gives an exact primality test for **every** label
\(n=1+2^s3^j\), \(s=332192932,\ 1\le j\le67108863\).
A second formula counts the roots whose order is at most B. Its output
fits in **243,643,314 bits** after the [uniform screen](grid_parallel_pellseed.md).
Both methods use a bivariate rational series common to all positions.
The label changes only the places where coefficients are read. Neither
method carries modular powers from one squaring to the next.

The [replay](grid_parallel_pellimplicit.py) tested both shared series on
ten smaller ternary labels. The first formula still uses
\(2^{219278983}\) coefficient rows at prize size. Extracting the answer
by visiting them all is prohibitively expensive.

## Why small orders suffice

Take any odd \(n>1\) and choose an integer
\(\lfloor\sqrt n\rfloor\le B<n/2\). Define integer polynomials
\[
 F_k(X)=\prod_{a=1}^k\frac{X^n-X^a}{1-X^a}
       =[z^k]\prod_{a=1}^{n-1}(1-zX^a).
\]
This is the signed and shifted Gaussian binomial, by the finite
q-binomial theorem. At an nth root of unity \(\xi\) of order d put
\(m=n/d,\ l=\lfloor k/d\rfloor\). The generating polynomial evaluates
to \((1-z^d)^m/(1-z)\), so
\[
 F_k(\xi)=(-1)^l\binom{m-1}l.
\]
At all orders larger than k this is exactly one. A
[primitive projector](proth_cm58wrapgauss.md) must distinguish order n
from every proper order d, which forces at least one index \(k\ge d\)
when only these evaluations are available. Here all orders above B may
remain indistinguishable. A composite always has an order strictly
between one and \(B+1\) dividing n.

Let \(\operatorname{ct}_n\) denote the constant coefficient modulo
\(X^n-1\). It equals the average over the nth roots. Then
\[
 L_n=n\operatorname{ct}_n\big((1-X)(F_B^2-1)\big)
 =\sum_{\substack{1<d\mid n\\d\le B}}
  (\varphi(d)-\mu(d))
  \left(\binom{n/d-1}{\lfloor B/d\rfloor}^2-1\right).
\]
The sum of primitive dth roots is \(\mu(d)\), by inversion of the sum
of all dth roots. The factor \(1-X\) excludes order one. Every displayed
term is strictly positive, since d is odd and at least three, and
\(1\le\lfloor B/d\rfloor < m-1\). Thus \(L_n=0\) exactly at primes.
This test uses the ordinary integer value. Reducing this number modulo
a small base can lose positivity.

## A bounded output by a dyadic cutoff

Set
\[
 P(X)=\prod_{r\ge0} F_{\lfloor B/2^r\rfloor}(X)
\]
with zero indices omitted. For \(d\le B\), put
\(a=\lfloor B/d\rfloor\) and \(r=v_2(a)\). Then
\(\lfloor\lfloor B/2^r\rfloor/d\rfloor\) is odd and \(m-1\) is even.
The corresponding binomial is even. Consequently P takes even
integer values on the small orders including one, and equals one on
every larger order. For an integer w greater than zero,
\[
 n(1-\operatorname{ct}_n(P^w))
    \equiv C_n=\sum_{\substack{d\mid n\\d\le B}}\varphi(d)
      \pmod{2^w}.
\]
Again \(C_n=1\) exactly at primes. For the screened grid
\(n<2^H,\ H=438557964\) and every prime divisor exceeds \(2^{18}\).
Counting factors with multiplicity gives
\(\tau(n)\le 2^{\Omega(n)}<2^{H/18}\).
It suffices to use \(w=219278982+\lceil H/18\rceil=243643314\)
because \(C_n\le B\tau(n)<2^w\). The replay brackets the largest n
with interval arithmetic and checks \(2B<2^s\).

One might try reading just the coefficient at X in P modulo two.
When \(B=\lfloor\sqrt n\rfloor\) this equals
\(\sum_{d\mid n,d>B}\mu(d)\bmod2\), by the same primitive-root sum.
At squarefree n the larger divisors are exactly half the divisors,
which gives the prime bit. The eight false positives among odd n from
3 to 255 were **45, 63, 75, 135, 147, 175, 189 and 245**.

## Reading a common series

For a list of indices k, let \(M_a\) be the number of indices at least
a and \(D=\sum_{a=1}^B M_a\). Use two copies of B for the square, or w
copies of the dyadic list for the cutoff. Set
\[
 V(X,Y)=\prod_{a=1}^B\left(\frac{1-X^aY}{1-X^a}\right)^{M_a},
 \qquad
 T_n(A)=n\sum_{h=1}^D [X^{hn}Y^{h-1}]\frac{A(X)V(X,Y)}{1-Y}.
\]
With the square list, \(L_n=T_n(X-1)\). With the dyadic list,
\(C_n=T_n(1)\bmod 2^w\). These are different series, each fixed
across the entire row.

Indeed write \(V=\sum_{u=0}^D v_u(X)Y^u\), so \(\sum v_u=1\).
The product of the selected \(F_k\) is
\(Q(X)=X^{Dn}V(X,X^{-n})\), an ordinary polynomial of degree
\(Dn-\sum aM_a\). For \(A=1\) or \(X-1\), the degree of AQ is at
most Dn. Summing its coefficients at all multiples of n yields
\[
 \operatorname{ct}_n(AQ)
 =\sum_{h=0}^D [X^{hn}]A(X)\sum_{u=h}^D v_u(X)
 = A(0)-T_n(A)/n.
\]
This proves both readouts including their signs.

The common square series has \(D=2B\). For the cutoff list
\(D=w(2B-1)\) at the chosen power-of-two B, with
\(2^{219279010}<D<2^{219279011}\). For a general pointwise cutoff the maximum Gaussian
index is within a factor of two of a necessary one. Indeed, by
Bertrand's postulate there is a prime \(B/2<p<B\). At \(n=p^2\)
the only nontrivial proper order is p, and every \(F_k\) with \(k<p\)
is one at both orders p and n. This synthetic input gives a limit
for a general cutoff. The row counts above price the displayed sums.
Fast direct extraction of either scalar remains open.

## Checks

The two series used \(B=16\) and \(w=8\) on
\(n=37,49,55,73,97,109,145,163,193,217\). Both selected the six
primes. An independent cyclic computation used elementary symmetric
polynomials and multiplication modulo \(X^n-1\). On all 127 odd
integers from 3 to 255, with \(B=\lfloor\sqrt n\rfloor\), the cyclic
counts matched literal root orders and both the count and the
nonnegative divisor expression agreed with FLINT primality.

| Composite n | Small-order count | Integer \(L_n\) |
|---:|---:|---:|
| 49 | 7 | 1,568 |
| 55 | 15 | 72,160 |
| 145 | 5 | 53,660,875 |
| 217 | 7 | 1,324,568 |

A replay on one low-priority thread took about 0.24 CPU seconds.
The [common-base proof](grid_parallel_pellseed.md#one-exact-power-for-every-subset)
provides a separate verification path if a position can be selected
at the target size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellimplicit.py
~~~
