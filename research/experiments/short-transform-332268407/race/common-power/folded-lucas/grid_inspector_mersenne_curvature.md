# A real second moment of the Mersenne square residues

Let \(p\ge3\) be odd, \(M=2^p-1,\ h=(M-1)/2\), and let \(r_x\)
be the least nonnegative residue of \(x^2\bmod M\). Then
\[
 \boxed{\displaystyle
 D=\frac{M(M^2-1)}6-2\sum_{x=1}^{h}r_x(M-r_x)
 \begin{cases}=0& M\text{ prime},\\>0& M\text{ composite}.\end{cases}}
\]
This [real lift of the binary field test](grid_inspector_mersenne_field.md)
retains multiplicities. Two off-root evaluations give very different
precision requirements. At \(t=1/2\) the absolute separation is at least
one half. At \(t=e^{-1/M}\) the relative separation is below
\(2/(3\sqrt M)\), less than \(2^{-166096415}\) at \(p=332192831\).
The direct moment still visits \(2^{p-1}-1\) squares.
[Offline replay](grid_inspector_mersenne_curvature.py)

## The polynomial being evaluated

For \(0\le r<M\) put \(b_r=\#\{x\bmod M:x^2=r\bmod M\}\) and
\(n_r=(b_r+b_{[-r]_M})/2\). The \(n_r\) are integers by pairing x
and \(-x\). Define
\[
 P(t)=\sum_{r=0}^{M-1}n_r t^r,\qquad U(t)=\sum_{r=0}^{M-1}t^r .
\]
At a prime \(M=3\bmod4\), exactly one of r and \(-r\) is a square
for each nonzero r, so \(P=U\). At a composite, \(n_0\ge1\) and
\(n_1=2^{\omega(M)-1}\ge2\). Indeed \(-1\) is a nonsquare modulo M,
and each odd prime power gives two roots of 1. A composite M cannot
be a prime power. Even powers fail modulo eight and for an odd
power \(c^e\) with \(e>1\), the odd integer
\((c^e+1)/(c+1)>1\) would divide \(2^p\).

Also \(n_2=n_1\) since \(2^{(p+1)/2}\) squares to 2 modulo M.
Thus \(P(1/2)\ge5/2\) at composites and \(U(1/2)<2\). Approximation
to absolute error below \(1/4\) would suffice. Truncating by r still
requires the coefficient at one, which alone decides primality.
Truncating by x can omit large x with small residues. The reduction
of \(x^2\) to \(r_x\) must precede the real evaluation.

Both polynomials have coefficient sum M. The displayed D is
\(\sum_r(1-n_r)r(M-r)\), or equivalently the second derivative at
\(u=0\) of \(e^{Mu/2}(P(e^{-u})-U(e^{-u}))\).

## Why every composite gives positive curvature

Use the [quadratic Gauss sum](principal_mersenne_quarter.md#proof-of-the-two-bit-criterion)
\(G(k)=\sum_{x\bmod M}\exp(2\pi i kx^2/M)\). The Fourier transform
of the signed counts is \(\Re G(k)\). At \(k=(M/d)j\) with
\(\gcd(j,d)=1\), this equals \(M\chi_d(j)/\sqrt d\) for
\(d=1\bmod4\) and zero for \(d=3\bmod4\), where
\(\chi_d(j)=(j/d)\) is the Jacobi symbol. The uniform counts remove
exactly the frequencies divisible by M. In particular, when the
reported trial depth is 76, all positive frequencies below \(2^{76}\)
have zero difference.

Write \(\mathcal D=\{d\mid M:d>1,\ d=1\bmod4\}\).
Use the absolutely convergent Fourier series
\[
 y^2-y+1/6=\frac1{\pi^2}\sum_{k\ge1}\frac{\cos(2\pi ky)}{k^2},
 \qquad 0\le y\le1 .
\]
At \(y=r/M\), multiply by \(M^2(n_r-1)\), sum and group by d.
This gives
\[
 D=\frac M{\pi^2}\sum_{d\in\mathcal D}d^{3/2}L(2,\chi_d),\qquad
 \frac{\pi^2}{15}=\frac{\zeta(4)}{\zeta(2)}
 \le L(2,\chi_d)\le\zeta(2)=\frac{\pi^2}6 .
\]
The bounds follow term by term in the Euler product, including
imprimitive characters. A proper pair of factors of M contains a
member equal to one modulo four. Thus \(\mathcal D\) is nonempty
precisely at a composite. This proves the criterion.

## A smoothed real evaluation

For \(0<s\le1\) set \(t=e^{-s/M}\), \(E=P(t)/U(t)-1\) and
\[
 L_c(d)=\sum_{j\ge1}\frac{\chi_d(j)}{j^2+c^2},\qquad
 c_d=\frac{s d}{2\pi M}.
\]
Pair residues r and \(M-r\). Then \(e^{s/2}(P(t)-U(t))\) equals
\[
 (n_0-1)\sinh(s/2)+
 \sum_r(n_r-1)\cosh(s(r/M-1/2)).
\]
The correction at zero matters for repeated prime divisors.
The periodic continuation of \(\cosh(s(y-1/2))\) on \([0,1]\)
has Fourier coefficient \(2s\sinh(s/2)/(s^2+4\pi^2k^2)\) at k
by integration. Group the two signs of k and then group by d
as before. Dividing by \(e^{s/2}U(t)\) gives
\[
 E=\frac{1-t}2\left(n_0-1+
 \frac{s}{\pi^2 M}\sum_{d\in\mathcal D}d^{3/2}L_{c_d}(d)\right).
\]
For \(0<c\le1/(2\pi)\) the difference \(L(2,\chi_d)-L_c(d)\)
is positive. After division by \(c^2\), the first term is
\(1/(1+c^2)\) and the absolute tail is at most \(\zeta(4)-1\).
The difference is at most \(c^2\zeta(4)\le\pi^2/360\), hence
less than \(L(2,\chi_d)/24\) at every \(c_d\). Consequently on
a composite
\[
 \frac{23sD}{24M^2}<
      \frac{2E}{1-t}-(n_0-1)<\frac{sD}{M^2}.
\]
Finally \(n_0=\prod_{q^e\parallel M}q^{\lfloor e/2\rfloor}\le\sqrt M\)
and \(\sum_{d\in\mathcal D} d^{3/2}\le
M^{3/2}\sum_{j\ge2}j^{-3/2}<2M^{3/2}\).
Using \(1-t\le s/M\) gives \(0<E<2s/(3\sqrt M)\).

## Reduced checks and cost

All ten odd exponents 3 through 21 agreed with FLINT primality.
The six prime cases gave D equal to zero. For a second calculation
through \(p=15\) the replay builds all square counts by odd increments
and takes a 160-bit complex ball transform. The finite Fourier sum
\[
 D=\sum_{k=1}^{h}\frac{\Re G(k)}{\sin^2(\pi k/M)}
\]
follows from the same Bernoulli expansion by grouping indices modulo M
and using the partial fractions of the squared cosecant. Each interval
contained exactly the expected integer. The program also checks
\(P(1/2)\) and computes E at \(s=1\) by Horner evaluation and by
the finite geometric series on the transform. The extra modulus
\(7^2\cdot23\) exercises the nonzero correction \(n_0-1=6\).

| Exponent p with composite M | D | E at s = 1, rounded |
|---:|---:|---:|
| 9 | 44,968 | 0.000168272171 |
| 11 | 212,888 | 0.0000124063388 |
| 15 | 1,804,019,952 | 0.0000256301330 |
| 21 | 50,698,122,108,760 | — |

The single-thread replay took 0.78 CPU seconds. Direct evaluation
of D used 0.032 seconds at \(p=19\) and 0.129 at \(p=21\).
It stores a constant number of integers with \(O(p)\) bits each.
The transform comparison additionally stores \(O(M)\) entries.
Computing D or the off-root value implicitly remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_inspector_mersenne_curvature.py
~~~
