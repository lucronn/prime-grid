# One parity bit from an ideal norm

For the [single-base family](proth_divisor_order.md), the product
of selected ideal norms gives the prime product exactly. A single
quadratic character reads the parity of the prime count. I tested
a way to compute that bit by finding a small explicit generator for
the product ideal. Every generator formed from at most three integer
multiples of roots of unity has an odd norm part equal to one or
**larger than the product of all 67,108,864 candidates**.

This rules out the proposed sparse generator, including after
removing powers of two. The ideal and its sign remain well-defined.
Computing the sign directly, using more terms or taking ratios of
norms are open here. [Arithmetic replay](proth_divisor_norm.py)

## What a small norm would give

Use \(m=332192816,\ B=2^m,\ q=134217773\) and the 26 factors in
the single-base construction. For each divisor \(h\) of their
product let \(n_h=1+Bh\). Every \(h\equiv1\bmod q\), and
\(1+B\equiv85879510\bmod q\) is a nonsquare.

Write \(\zeta_d\) for a primitive \(d\)-th root of unity. In
\(\mathbb Z[\zeta_{Bh}]\), the ideal
\((n_h,\zeta_{Bh}-a)\) has norm \(\gcd(n_h,\Phi_{Bh}(a))\).
Substitution of \(a\) gives the quotient ring directly. Every
prime \(\ell\mid n_h\) is coprime to \(Bh\), so a common prime
factor requires order exactly \(Bh\) modulo \(\ell\). Thus
\(\ell=n_h\). This gives precisely the primitive-order contribution
of the [order selector](proth_divisor_order.md).

There is also an exact version with one field for every \(h\).
In \(K=\mathbb Q(\zeta_B)\) let
\[
 \mathfrak d_h=(n_h,\zeta_B-3^h),\qquad
 \mathfrak D=\prod_h\mathfrak d_h .
\]
By the same substitution,
\[
 \mathrm N\mathfrak d_h=\gcd(n_h,3^{Bh/2}+1)
       =\begin{cases}n_h&n_h\text{ prime},\\1&\text{otherwise}.\end{cases}
\]
Indeed \(n_h\equiv17\bmod24\), so 3 is a nonsquare at every
prime input. A common prime divisor \(\ell\) requires order \(B\)
for \(3^h\) modulo \(\ell\), so \(\ell\equiv1\bmod B\).
The cofactor \(n_h/\ell\) is one modulo \(B\) and less than \(B\)
since \(h<B\). Thus it is one. By multiplicativity,
\[
             \left(\frac{\mathrm N\mathfrak D}{q}\right)
                   =(-1)^{\#\{h:n_h\ {\rm prime}\}} .
\]
A negative sign would certify that a prime exists. An even number
of primes gives the same sign as zero. The direct norm calculation
uses the original Proth powering chain on each candidate.

If \(\mathfrak D\) had an explicit generator with very few terms,
one could evaluate its norm modulo \(q\) without first factoring
the ideal. Even allowing a factor supported over 2, the following
size bound excludes one-, two- and three-term generators whenever
there is a hit.

## Size bound

Let \(B=2^m\) with \(m\ge64\). For any nonzero
\[
        \alpha=\sum_{j=1}^r a_j\zeta_B^{i_j},
      \qquad r\le3,\qquad a_j,i_j\in\mathbb Z ,
\]
write \(P\) for the odd part of its absolute field norm in \(K\).
Then
\[
                 P=1 \qquad\text{or}\qquad
                 P\ \ge\ 2^{B/2^{64}} .                       \tag{1}
\]
At the prize exponent the second alternative has
\(\log_2 P\ge 2^{332192752}\). In comparison,
\(\log_2\prod_h n_h<(m+3225)2^{26}<2^{55}\).

### Reduction and the ramified factor

Merge terms equal up to sign and drop zero coefficients. Any common
odd factor above one in the coefficients already gives (1), by
multiplicativity of the norm. Divide away common powers of two.
A single term satisfies (1) immediately.

Multiply by a root of unity to make one exponent zero. Take the
smallest power of two \(d\mid B\) containing all remaining ratios
as \(d\)-th roots. If \(d\le2^{64}\), any odd norm part above one
is at least \(3^{B/d}\) on lifting to \(K\), for \(d\ge2\). The
rational case has degree multiplier \(B/2\). Hence assume
\(d>2^{64}\) below. It suffices to bound the odd norm in
\(\mathbb Q(\xi)\), with \(\xi\) primitive of order \(d\), since
lifting repeats this norm \(B/d\) times.

For two terms we may use \(A+C\xi\) with positive coprime
coefficients. The norm is \(A^{d/2}+C^{d/2}\). It is odd if one
coefficient is even, and has just one factor of two otherwise.
The only small case is \(A=C=1\), giving odd part one.

For three terms some exponent differences are odd. Translate one
of the two same-parity exponents to zero, then choose a primitive
root making the other parity's exponent one. Signs can be absorbed
by shifts of \(d/2\), which preserve parity. Thus we have
\[
        \alpha=A+U\xi+C\xi^e,\qquad A,U,C>0,\quad (A,U,C)=1,
\]
with \(e\) even, \(0\le e<d,\ e\ne0,d/2\). Put
\(k=\gcd(d,e),\ t=d/k\ge4,\ V=|\mathrm N_{\mathbb Q(\xi)/\mathbb Q}\alpha|\).

At the unique prime above 2, \(\pi=1-\xi\) is a uniformizer with
norm 2 and \(v_\pi(2)=d/2\). This follows from the Eisenstein
polynomial obtained by translating \(X^{d/2}+1\) by one. For
\(r\not\equiv0\bmod d/2\), the norm of \(1+\xi^r\) is
\(2^{\gcd(d,r)}\) by lifting from the order of \(\xi^r\).
When two coefficients are odd, replacing them by ones and the
third by zero changes the element by a multiple of 2, whose
valuation is higher. With one or three odd coefficients the
reduction modulo \(\pi\) is one. Therefore
\[
 v_2(V)=
 \begin{cases}
 0 & A+U+C\text{ odd},\\
 1 & A+U+C\text{ even and }U\text{ odd},\\
 k & A+U+C\text{ even and }U\text{ even}.
 \end{cases}                                                    \tag{2}
\]

### Pairing opposite roots

Set \(Z=A\xi^{-1}+C\xi^{e-1}\) and \(\tau=Z-\bar Z\).
The embeddings pair \(\xi\) with \(-\xi\), changing \(Z\) to
\(-Z\). There are \(d/4\) such pairs. Each contributes
\[
 |Z^2-U^2|,\qquad
 |Z^2-U^2|^2=(|Z|^2-U^2)^2+U^2|\tau|^2 .
\]
If \(\tau\ne0\), the product of \(|\tau|\) over the pairs is
the square root of a nonzero absolute integer norm. Thus
\(V\ge U^{d/4}\). Since \(1,\xi,\ldots,\xi^{d/2-1}\) are independent,
cancellation in \(\tau\) requires \(e-1\equiv\pm1\bmod d/2\).
The excluded exponents remove \(e\equiv0\bmod d/2\), and
\(e=2+d/2\) gives coefficients of the same sign in the difference.
Only \(e=2,A=C\) has \(\tau=0\). Treat that case separately below.

For \(U\ge2,\ \tau\ne0\), (2) leaves an odd part at least
\(2^{d/8}\), except possibly when \(t=4\) and \(A,C\) are odd
with \(U\) even. Here \(k=d/4\) and \(\xi^e=\pm i\).
For each fixed value \(Y=\pm i\), the \(k\) conjugates of \(\xi\)
giving that value are the roots of \(X^k-Y^j\), where \(j\) is
the odd inverse of \(e/k\bmod4\). The product of the corresponding
absolute values of \(\alpha\) is at least
\[
       |(A^2+C^2)^{k/2}-U^k|\ge 2 U^{k-2}\ge 2^{k-1}.
\]
Indeed \(A^2+C^2\) and \(U^2\) differ by at least two modulo four,
and factoring the difference of powers gives the bound. Multiplying
both products and removing \(2^k\) leaves at least \(2^{k-2}\).

For \(U=1\) valuation (2) costs at most one bit.

* If \(A=C\ge2\) and \(\tau\ne0\), divide \(\tau\) by \(A\)
  before using its nonzero integer norm, giving \(V\ge A^{d/4}\).
* If \(A\ne C\), then
  \(|Z|^2-1=(A-C)^2-1+AC|1+\xi^e|^2\ge AC|1+\xi^e|^2\).
  The product of the last squared moduli over pairs is
  \(|\mathrm N(1+\xi^e)|\ge1\), giving \(V\ge(AC)^{d/4}\).

### Three unit coefficients

For \(A=U=C=1\), the case \(e=2\) gives the unit
\((1-\xi^3)/(1-\xi)\). Otherwise set
\(Y=\xi^e,\ R=2+2\operatorname{Re}Y,\ H=\xi^{2-e}\).
Each pair contributes \(|R-H|\). The product of the lower
bounds \(|R-1|\) over pairs is one, since
\[
             |R-1|=\left|\frac{1-Y^3}{1-Y}\right|
\]
and cubing permutes the primitive \(t\)-th roots.
At least three quarters of pairs have \(R\ge2-\sqrt2\).
For \(t=4,8\) this holds everywhere, and for higher powers of
two the excluded open arc occupies one quarter of the odd
residue classes. Also \(H\ne1\), so at least half the pairs
have \(\operatorname{Re}H\le0\). Both powers are unchanged by
negating \(\xi\). On at least one quarter of pairs,
\[
 \frac{|R-H|^2}{|R-1|^2}
       \ge 1+\frac{2R}{(R-1)^2}\ge\frac{17}{9}>2^{2/3}.
\]
The middle inequality holds on \(2-\sqrt2\le R\le4\) for \(R\ne1\),
and \(R=1\) would require a cube root of unity of order three.
The norm is odd and at least \(2^{d/48}\).

### The reciprocal polynomial

The remaining case is \(A+U\xi+A\xi^2\). If \(U>2A\), every
absolute value is at least one and at least half are at least
three, by considering the sign of \(\operatorname{Re}\xi\).
If \(U=2A\), primitivity gives \((1+\xi)^2\) of norm four.
If \(U<2A\), we handled \(A=1\) above. Take \(A\ge2\).
The quadratic \(AX^2+UX+A\) has conjugate roots \(\beta,\bar\beta\)
on the unit circle. They are not roots of unity since their sum
\(-U/A\) is a nonintegral rational. With \(n=d/2\), taking the
resultant with \(X^n+1\) gives
\[
                        V=A^n|1+\beta^n|^2 .
\]

Use the Baker–Wüstholz bound in the explicit version of
[Ouaknine and Worrell, Appendix A, Theorem 7, p. 16](https://arxiv.org/pdf/1309.1550v3#page=16).
The height there is the largest absolute coefficient of the
primitive minimal polynomial. For two principal logarithms in a
quadratic field their constant is \((16\cdot2\cdot2)^8=2^{48}\).
Choose an odd integer \(j\) nearest to \(n\arg(\beta)/\pi\), so
\(|j|\le n+1\) and
\(0<|\Lambda|\le\pi\) for
\(\Lambda=n\log\beta-j\log(-1)\).
The heights are bounded by \(2A\) and \(\exp(1)\), and both
integer coefficients in the logarithmic form by \(d\). Hence
\[
 \log|\Lambda|>-2^{48}\log(2A)\log d
               \ge -2^{49}\log A\log d .
\]
As \(|1+\beta^n|=|1-\exp\Lambda|\ge|\Lambda|/2\),
\[
 \log V>(d/2-2^{50}\log d)\log A-2\log2 .
\]
For \(d=2^s,\ s\ge64\), \(2^{50}\log d<2^{50}s\le d/256\).
Equation (2) costs at most two further bits here. This leaves
an odd part above \(2^{d/4}\). All large-\(d\) cases therefore
give odd part one or at least \(2^{d/48}\), proving (1) on lifting.

## Checks

* The sign of the norm product matched prime-count parity after
  every prefix of 1,587 small candidates, with 287 prime hits.
  These use \(h\equiv1\bmod42\) and a nonsquare tag modulo seven.
* At orders 8, 16, 32 and 64 the replay paired opposite roots
  recursively for 2,860 normalized triples. It checked the exact
  valuation in every case, all nine proof branches, and the
  reciprocal polynomial formula against an integer trace recurrence.
  The logarithmic bound is used only at large order.
* Independent multiplication-matrix determinants checked the
  normalized triples through order 32 and all 64 binomials.
  Another 768 signed and shifted triples included common factors,
  repeated terms, two cancellations to zero and lifting to the
  next field. The bound excludes the zero element.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_norm.py
