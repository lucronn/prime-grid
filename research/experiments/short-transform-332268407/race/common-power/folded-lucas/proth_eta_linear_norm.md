# Combining linear cyclotomic norms

Suppose the same prime \(N\) has a representation
\[
 N=|\operatorname{Norm}_{\mathbb Q(\zeta_m)/\mathbb Q}(a_m-b_m\zeta_m)|
\]
for each of any collection of positive conductors \(m\) coprime to \(N\).
Here \(\zeta_m\) has order \(m\), and the integers \(a_m,b_m\) may be
chosen independently for each conductor. Write \(M=\operatorname{lcm}(m)\).
Then
\[
 10^{99,999,999}\le N<10^{100,001,000}
 \quad\Longrightarrow\quad
 \boxed{M<10^{14,169,000}<N^{1/7}}.
\]
Thus even all available linear representations together fall short of
the cube test below. This bound concerns prime values in this size
interval. Higher-degree generators and arbitrary ideal norms lie
outside the theorem.

## Why the combined conductor matters

For any integer generator in the field, if \(p^e\parallel N\) and
\(p\nmid m\), then \(p^e=1\bmod m\). Indeed, \(\Phi_m\) modulo \(p\)
has primitive roots of order \(m\), each with Frobenius orbit length
\(\operatorname{ord}_m(p)\). Each prime ideal over \(p\) therefore
contributes a multiple of this length to the exponent of \(p\) in the
norm. Combining the congruences gives \(p^e=1\bmod M\).

If \(1<N<M^3\) has two or more distinct prime divisors, group its
prime powers into two nonempty sets. Then \(N=(aM+1)(bM+1)\) with
positive \(a,b\), \(ab<M\) and \(a+b\le ab+1\le M\). Thus
\[
 K=(N-1)/M,\qquad s=1+((K-1)\bmod M),\qquad t=(K-s)/M
\]
recover \(s=a+b,t=ab\). Such a split exists exactly when \(t>0\)
and \(s^2-4t\) is a nonnegative square. If \(M\) is a power of two
and \(N=2\bmod3\), even powers are impossible. For an odd power
\(N=p^e\) with \(e\ge3\), \(p^e=1\bmod M\) implies \(p=1\bmod M\)
because the unit group is a 2-group, contradicting \(N<M^3\).
In this case the split test decides primality given the norms.

## Proof of the bound

Consider \(m\ge3\). Swapping coefficients and changing both signs
preserve the absolute norm. Write the oriented pair as \(A,b\) with
\(A\ge |b|\). They are coprime since \(\varphi(m)\ge2\) and \(N\)
is prime. Neither vanishing nor equal magnitudes are possible. In
the first case the norm would be 1. In the second, a root of
\(\Phi_m\) modulo \(N\) would be \(1\) or \(-1\), of order below
\(m\). Consequently \(A\ge2\) and \(1\le |b|<A\).

For each primitive root \(\zeta\),
\[
 |A-b\zeta|^2=(A-|b|)^2+A|b||1-\operatorname{sgn}(b)\zeta|^2.
\]
Multiplying gives \(N^2\ge A^{\varphi(m)}\), since the remaining
product is \(|\Phi_m(\pm1)|^2\ge1\). Thus \(\varphi(m)<664,400,000\).
Every prime power dividing \(M\) divides some \(m\), so
\(\ell^a\le2\varphi(\ell^a)\le2\varphi(m)<1,328,800,000\).
The same numerical bound includes \(m=1,2\). Fewer than 37,000
primes can occur with exponent at least two by taking square roots.

For a prime \(\ell>20,000,000\) dividing \(m\), write \(m=\ell u\).
The preceding bound forces \(\ell\nmid u\). With \(k=\varphi(u)\)
and homogeneous cyclotomic polynomials, the identity
\[
 N=\left|\frac{\Phi_u(A^\ell,b^\ell)}{\Phi_u(A,b)}\right|
 \quad\text{gives}\quad
 \frac{A^{\ell-2}}2<N^{1/k}<2A^\ell .
\]
In each factor the denominator has magnitude between 1 and \(2A\)
with strict upper bound, and the numerator lies between
\(A^\ell-|b|^\ell\ge A^{\ell-1}\) and \(2A^\ell\) with strict upper
bound. The lower inequality implies
\[
 \ell<332,200,000,\quad k\le16,\quad A<100,100,\quad
 A<320\ \text{if }k\ge2.
\]
For \(D=10^{100,001}\), the thousandth powers of these inequalities
suffice for all the numerical cutoffs above.
\[
 2^{332199}>D,\quad 2^{17\cdot19999}>D,\quad
 100100^{19999}>2D,\quad 320^{2\cdot19999}>4D.
\]

For fixed \(N,A,k\), two possible primes \(\ell_1<\ell_2\) satisfy
\(\ell_2-\ell_1<2+\log_A4\le4\). Hence there are at most two odd
primes per pair \(A,k\), for a total at most
\(2(100100+15\cdot320)=209800\).

Finally, \(\prod_{p\le x}p\le4^x\) for positive integers \(x\).
For \(x=2j+1\), primes above \(j+1\) divide
\(\binom{2j+1}{j}\le4^j\), so induction applies. An even \(x>2\)
adds no prime. Counting small primes, large primes and extra powers
in that order yields
\[
 M\le\left(4^{20000}\,332200000^{210}\,
                    1328800000^{37}\right)^{1000}
      <10^{14,169,000}.
\]

## Controls

The [replay](proth_eta_linear_norm.py) checked 836 linear norms at
\(3\le m\le40\), including 770 applications of the two-sided bound.
Of 150 distinct prime values coprime to their conductors, 76 occurred
with multiple conductors.

For a separate cube-test control take \(f=1+X+X^3\) and compute
\(\operatorname{Res}(\Phi_m,f)\). At \(m=16,32,64\) the norms are
17, 449 and 204353. The last gives \(s=57,t=49\) and discriminant
3053 between \(55^2\) and \(56^2\), proving primality. At \(m=16\)
multiplying \(f\) by \(1-X-X^2+X^4+X^5\) produces \(1649=17\cdot97\),
with \(s=7,t=6\) and discriminant 25. At \(m=128\) the original
cubic already gives \(42,116,007,041>128^3\).

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_linear_norm.py
~~~
