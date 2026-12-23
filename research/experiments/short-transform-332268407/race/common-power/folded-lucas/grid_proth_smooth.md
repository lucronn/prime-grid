# How much can the common smooth exponent reach?

For the [grid extension](grid_proth_diagonal.md), the primes \(q>2^{256}\)
at which base 3 reaches one have **\(\sum 1/(q-1)<0.000748\)**.
This covers the exponent \(2^{m-1}3^{15}L^2\) and every positive exponent
whose prime factors are at most \(N=50,331,647\). It allows unlimited
multiplicities of those factors. [Numerical replay](grid_proth_smooth.py)

More generally take a finite set of integer bases \(a\ge2\) with
\(\sum_a\log_2 a\le C\). Count a prime \(q>2^b\) once if the order of
some base modulo \(q\) has all prime divisors at most \(N\). Equivalently
some allowed exponent takes that base to one modulo \(q\).
The following are strict upper bounds for the sum of \(1/(q-1)\),
including the union over all allowed exponents.

| \(b\) | Base 3 | Any bases, \(C=2\) | Any bases, \(C=2^{78}\) |
|---:|---:|---:|---:|
| 160 | 0.308 | 0.479 | 6.74 |
| 192 | 0.0391 | 0.0629 | 1.517 |
| 224 | 0.00546 | 0.00887 | 0.312 |
| 256 | 0.000748 | 0.001221 | 0.0582 |
| 288 | 0.0000978 | 0.000160 | 0.00988 |
| 320 | 0.00001211 | 0.0000198 | 0.001538 |
| 384 | \(1.58\cdot10^{-7}\) | \(2.59\cdot10^{-7}\) | \(2.97\cdot10^{-5}\) |
| 512 | \(1.50\cdot10^{-11}\) | \(2.46\cdot10^{-11}\) | \(5.13\cdot10^{-9}\) |

## Cost of a single order

Write \(X=2^b\). Assign each qualifying prime one witnessing order \(d\).
It divides \(\prod_a\Phi_d(a)\), since a prime of exact order \(d\)
cannot divide any earlier factor of \(a^d-1\).
The cyclotomic formula gives \(\Phi_d(a)<4a^{\varphi(d)}\). After
extracting the leading power, all denominator factors together are at
least \(\prod_{r\ge1}(1-2^{-r})\ge(1/2)(3/4)(1-1/4)>1/4\).
Hence at most \(M=C(\varphi(d)+2)/b\) primes have this order.

For every \(d\) the bins below give \(U=2^t\) with
\(\varphi(d)\le U,\ d\le8U\). Define \(z=C U(U+2)/(bX)\). Then
\[
   \varphi(d)\sum_{q\text{ assigned }d}\frac1q
      \le \min\{z,\log(1+24z)\}.
\]
The first bound uses \(q>X\). For the second, write \(q=1+kd\).
If \(d<X\), the first possible \(k=\lceil X/d\rceil\) has predecessor
at least \(X/(2d)\). Summing \(1/k\) over the first \(\lfloor M\rfloor\)
positions gives at most \(\log(1+2Md/X)\) by integration.
If \(d\ge X\) and \(M\ge1\), use \(1+\log M\le\log(1+3Md/X)\).
Now \(Md/X\le8z\) and \(\varphi(d)/d\le1\).

## Using the prime progression

Let \(P(y)\) count the assigned primes in \((X,X+yX]\). Write
\(k_0=(b-t-7)\log(2)/2\). When \(k_0>0\) and \(y\ge1/16\), the
interval length exceeds \(d\). Brun–Titchmarsh on the class 1 modulo
\(d\) gives
\[
  \frac{\varphi(d)P(y)}{X}\le
     \frac{2y}{\log(yX/d)}\le\frac{y}{k_0}.
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For base 3, exact order forces \((3/q)=(-1)^{(q-1)/d}\) by Euler's
criterion. Among the reduced classes 1 modulo \(d\) lifted to modulus
\(\operatorname{lcm}(2d,12)\), precisely half satisfy this unless
\(d=6\bmod12\). The replay enumerates \(k\bmod\operatorname{lcm}(2d,12)/d\)
in \(q=1+kd\) for all twelve cases. The classes and the required sign
depend only on \(d\bmod12\). Their number before restriction is the
ratio of the two totients. Thus outside the exceptional case we may
also use \(k_1=2k_0-\log12\) when positive, allowing a modulus up to \(12d\).

For either positive \(k_i\), use monotonicity below \(1/16\) and integrate
\(\varphi(d)P(y)/X\) against \(dy/(1+y)^2\). This gives precisely the
scaled reciprocal sum above. Integrating \(\min(z,y/k_i)\) yields
\(\log(1+k_i z)/k_i\). Replacing \(y\) by \(1/16\) on the initial
segment adds at most \(\int_0^{1/16}(1/16-y)\,dy/k_i=1/(512 k_i)\).
Take the smallest applicable bound and multiply by \(1/\varphi(d)\).

## Summing the bins and bounding the infinite tail

Set \(j(v)=\lceil16\log_2 v\rceil\) and \(j(1)=0\).
For each \(p^r\parallel d\), charge \(rj(p)\) units, replacing the
first \(j(p)\) by \(j(p-1)\) for \(p\le71\). For total charge \(i\)
take \(t=i/16\). The bin inequalities follow from rounding upwards
and \(\prod_{p\le71}p/(p-1)<8\).

Form a power series with a term \(u^i/\varphi(d)\) for each allowed
order. Its factor at \(p\le71\) is exactly
\[
   1+\frac{u^{j(p-1)}}{(p-1)(1-u^{j(p)}/p)} .
\]
The exceptional orders use the term for exactly one 2, of weight one
and index zero, and the nonconstant terms for 3. The replay keeps these
coefficients separately.

For larger primes let \(P_j\) be the smallest prime with charge \(j\)
in the bin, and \(h_j\) an upper bound on \(j\sum_{p\text{ in bin}}1/(p-1)\).
The product of those factors is bounded coefficient by coefficient by
\[
   G(u)=\prod_j (1-u^j/P_j)^{-P_j h_j/j}.
\]
Indeed, for one prime the exact factor is
\((1+u^j/(p(p-1)))/(1-u^j/p)\). In its logarithm the coefficient
at \(rj\) is nonnegative and at most \(1/(r(p-1)P_j^{r-1})\).
Exponentiating preserves the inequality.

Compute \(G=\sum g_i u^i\) by its logarithmic derivative. Start at
\(g_0=1\), set negative indices and \(s_{j,0}\) to zero and use
\[
   s_{j,i}=g_{i-j}+s_{j,i-j}/P_j,\qquad
   i g_i=\sum_j h_j s_{j,i}.
\]
Multiply in the exact small factors by geometric convolution. Write the
result as \(F(u)=\sum f_i u^i\). The omitted first moment
\(F'(1)-\sum_{i\le8192} i f_i\) is below \(1.41\cdot10^{-24}\).
For every later bin, the harmonic bound from \(k=1\) is at most
\(1+\log(1+C/b)+(3+i/16)\log2\) in units of \(1/\varphi(d)\),
using \(\varphi(d)+2\le8U\). Divide this expression by \(i\) at
8193 and multiply by the omitted first moment.

The replay checks integer bin boundaries and signed 64-bit sum limits,
rounds each prime reciprocal upward in units of \(2^{-52}\), and uses
192-bit Arb intervals for the series and all comparisons. It multiplies
the final bounds by \(1+1/X\) to cover \(1/(q-1)\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_proth_smooth.py
~~~
