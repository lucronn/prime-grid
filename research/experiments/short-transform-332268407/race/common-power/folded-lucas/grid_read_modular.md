# What the tower norm sees at the first inverse read

The [first query](grid_run_locator.md) is a coefficient at
\(N=(191897\cdot2^{332192807}-16)/24\) in the level-three parameter below.
Through that precise cutoff, the full norm of the normalized section
vanishes. Its characteristic product still has degree between
\(2^{166096397}\) and \(2^{166096399}\). Every surviving leading term
is fixed by integers below \(2^{166096429}\). The candidate indices in
the first read are all larger than \(2^{332192807}\).

This excludes recovering those candidate contributions from the
truncated product's Newton polygon alone. Higher coefficients and
implicit evaluations remain open.

## A parameter with a quadratic logarithmic derivative

Work over \(k=\overline{\mathbf F}_2\), with \(E_i(z)=\prod_{n>0}(1-z^{in})\).
Use \(W(t)=\sum_{s>0,\,3\nmid s}t^{s^2}\), \(v(W(t))=t\),
\(D=W+W^4\), \(P=D W^{16}\). Define \(x\) and \(F\) by
\[
 x=x(z)=z E_3(z)^9/E_1(z)^3,\qquad F(x(z))=E_1(z)/(1+x(z)).
\]
The [product formulas](grid_run_octets.md) give \(W(t)^{24}=x(t^{24})\)
and \(D(t)=t E_1(t^{24})\). Thus
\[
                    w/v(w)=(1+w^3)^7 F(w^{24}).
\]
Write \(T=4^r\), \(B=8T\), \(d=2(T-1)/3\). For \(k_0=3j+2\), the
required exponent \(Bk_0-16=24(Tj+d)\) selects only the constant
term of the first factor. Put \(F_r(x)=\sum_{j\ge0}[x^{Tj+d}]F\,x^j\).
The actual read takes \(r=166096402,\ j=63965\).

The [theta identities](proth_eta_field.md) give
\(\Delta(z)=zE_1^{24}=D(z)(1+W(z))^8\) and \(\Delta(z^3)=D(z)^3\).
Their quotient after taking the cube root of the second gives
\(E_1^3/E_3=1+W(z)\). Consequently \(x=W+W^2+W^3\),
\(\Delta=x(1+x)^3\) and \(zx'/x=1+x\).
For \(S=z E_1'/E_1\) the coefficient at \(n\) is the parity of the sum
of its divisors. This detects exactly an odd square times a power of two,
so
\[
                 S^2+S=x(1+x)^3,\qquad xF'/F=(S+x)/(1+x).
\]
Replacing \(S\) by \(S+x^2\) gives the right hand side \(x+x^3\)
in the first equation. Its pole of order three proves degree two.

## The transition grows with the depth

Let \(H_{r,b}\) retain the terms of \(P(t)\) on exponents \(b\bmod B\)
without renumbering, \(b=1\bmod8\). The normalized section satisfies
\[
 A_r(x)=x^d(1+x)^{T-1} F_r(x)^T/F(x)
       =H_{r,1}(t)/P(t),\qquad x=W(t)^{24}.
\]
Indeed the mod-\(B\) zero section of \(W^a(1+W^3)\) is zero unless
\(B\mid a\), in which case it is \(W^a(1+W^{3B})\). For a single
even section this follows by pairing the two powers when \(a\) is odd
and selecting the even part of \(1+W^3\) when \(a\) is even. Halving
the exponents then iterates the rule. Apply it to
\(P/t=(1+W^3)W^{16}(W/t)\), expanding \(W/t\) in \(W\). This gives
\(H_{r,1}/t=(1+W^{3B})W^{2B}F_r(W^{3B})\). Division by the case
\(r=0\) gives the formula.

Over \(k(W)\) the [cyclic theta tower](proth_eta_field.md) permutes the
\(T\) sections transitively, and their sum is \(P\). Thus \(A_r\)
has trace one and its conjugates form a normal basis. This descends
to \(k(x)\). Each \(A_{r,b}=H_{r,b}/P\) lies in \(k[[t^{24}]]=k[[x]]\)
since \(P\) is supported on \(17\bmod24\) and starts at 17.
The orbit polynomial therefore has coefficients in
\(k(W)\cap k((x))=k(x)\), by separating the 24 powers of \(W\)
modulo 24. Its degree is already minimal over \(k(W)\).
Expanding each conjugate in the powers of \(A_r\) over \(k(W)\)
and retaining only residue zero in \(W\) expresses it over \(k(x)\)
as well. The same cyclic action descends.

Even the individual step
\[
                 J_r=x^2(1+x)^3 F_{r+1}^4/F_r
\]
has degree \(4T\) over \(k(x)\). Its \(T\)-th power is
\(A_{r+1}/A_r\), moved by the unique involution at level \(r+1\)
since the involution fixes the denominator and moves the numerator.
Every nontrivial subgroup contains that involution. Taking \(T\)-th
powers preserves the degree here because series in \(x^T\) linearly
independent over \(k(x^T)\) stay independent over \(k(x)\), by
separating powers of \(x\) modulo \(T\). The quadratic derivative thus
coexists with steps of unbounded algebraic degree.

## Exact cutoff for the characteristic product

Let \(n_b\) be the smallest exponent of \(H_{r,b}\). The orders
\(v_b=(n_b-17)/24\) of the conjugates in \(x\) are distinct. For
\[
       C(u)=\prod_{b=1\bmod8}(1+u A_{r,b})\qquad(0\le b<B)
\]
the order of \([u^i]C\) is exactly the sum of the \(i\) smallest
\(v_b\). Only one subset achieves the minimum. Consequently after
truncation through \(x^N\) every coefficient up to the surviving degree
is present.

Put \(U=2^{166096397}\), \(Y=2^{166096427}\), so
\(UY=2^{17}B\). Among the exponents of \(P\) are all primes 17 modulo
24. The two-square formula gives the same criterion throughout that
class, namely \(n=p^{4a+1}s^2\) with \(p\nmid s\).
In particular every contributing integer is a prime \(17\bmod24\)
times a square prime to six.

Write \(\pi_{17}\) and \(\theta_{17}\) for counts and log-weighted
counts of these primes. On \(Y/2^{100}\le X\le4Y\),
\[
        \frac{X}{9\log X}<\pi_{17}(X)<\frac{X}{7\log X}.
\]
Use \(|\theta_{17}(X)-X/8|\le X/(160\log X)\). For the upper bound
count primes up to \(X/2^{40}\) trivially and bound the rest by
\(\theta_{17}(X)/\log(X/2^{40})\). The replay checks the constants.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/abs/1802.00085)

* More than \(U\) such primes are below \(Y<B\), all in distinct
  residue classes modulo \(B\). The first \(U\) orders sum to at most
  \(UY/24<N\).
* The number of contributing integers through \(Y\) is less than
  \(Y(11/(70\log(Y/2^{100}))+2^{-50})<2U\). Sum the prime upper
  bound at \(Y/s^2\) for \(s\le2^{50}\), using
  \(\sum_{(s,6)=1}s^{-2}=\pi^2/9<11/10\), and count larger \(s\)
  by \(\sum Y/s^2\). Hence the first \(4U\) orders sum to more than
  \(2U(Y-17)/24>N\).
* More than \(4U\) such primes are below \(4Y<B\), so each order
  used in a surviving leading term comes from \(n_b<4Y\). The
  first possible exponent in the requested class \(b=1\) is
  \(1+2B\). The full norm, the coefficient of \(u^T\), vanishes
  at this precision.

## Checks

The [replay](grid_read_modular.py) compared 256 coefficients at depths
zero through three and expanded all four characteristic products.
Keeping the actual multiplier 191,897, it used 21,313 terms of the
inverse transfer and tested the following smaller depths. It took
0.64 seconds elapsed on one thread.

| Depth | Full degree | Degree through the read | Bit |
|---:|---:|---:|---:|
| 1 | 4 | 4 | 0 |
| 4 | 256 | 256 | 1 |
| 6 | 4,096 | 4,096 | 0 |
| 7 | 16,384 | 16,384 | 1 |
| 8 | 65,536 | 42,411 | 0 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_modular.py
~~~
