# A two-bit test from the four-point orbits

On the [19,131,876-order grid](grid_order_new.md), the exact criterion
\[
 N\ {\rm prime}\quad\Longleftrightarrow\quad
 \sum_{x=0}^{N-1}\left(\frac{x^3+1}{N}\right)=2\bmod4
\]
uses no iteration of the large elliptic scalar. The sum is a Jacobi
symbol sum with value zero on nonunits. Translation by the three
nontrivial points of order two removes all but a set of exceptional
positions. The two visible square roots of three supply a prediction
that fails on **every composite**. Even allowing 35 million signed
powers in each of two expressions cannot expose another root.
[Reproducible checks](grid_order_new_seed.py)

## Why the four-point orbits give the test

Use \(M=3^{13}\), \(r=uv\) as in the grid and
\[
 z=r^M,\qquad w=z^2,\qquad N=w^2-w+1,\qquad f(X)=X^3+1 .
\]
At each prime divisor of N, z has order 12, and all identities
below are modulo N. The three roots \(e=-1,w,1-w\) of f have
pairwise unit differences. On the x for which f(x) is a unit, use
\[
 T_e(x)=e+\frac{3e^2}{x-e},\qquad
 f(T_e(x))=\frac{9e^4}{(x-e)^4}f(x).
\]
These involutions preserve the symbol. For distinct roots e and b
their product is \(T_{-e-b}\), by direct substitution. They are the
x-coordinate translations by two-torsion on \(y^2=x^3+1\).

The fixed points of \(T_e\) are \(x=e(1+t)\) with \(t^2=3\).
They lie in the unit domain since \(f(x)=-3(3+2t)\) and
\((3+2t)(3-2t)=-3\). No two involutions share a fixed point.
Subtracting the two fixed-point quadratics would give \(x=-e-b\),
which is excluded. Each ordinary orbit has four elements and
contributes zero modulo four. Each exceptional orbit has two and
contributes two regardless of sign. Consequently the sum is
\(3\#\{t:t^2=3\bmod N\}\bmod4\). The same answer results from
counting x with f(x) a unit.

The explicit \(t_0=z+z^{-1}\) has square \(w+2+w^{-1}=3\).
At each prime power in N there are exactly two solutions, by the
unit derivative \(2t_0\), and the choices combine independently.
Thus for k distinct prime divisors the answer is \(3\cdot2^k\bmod4\).
This proves the prime-power condition, including for repeated factors.

## Excluding proper prime powers at the target size

All prime divisors q satisfy \(q=1\bmod12M\) by the automatic
order. Suppose \(N=q^b\) with \(b>1\). N lies strictly between
\((w-1)^2\) and \(w^2\), so b is odd. As \(r=4\bmod9\), each
cubing of \(r^2\) increases the three-adic valuation of its difference
from one by exactly one. Thus \(v_3(N-1)=v_3(w-1)=14\), already
required of \(q-1\), and \(3\nmid b\). Let \(\ell\ge5\) be a prime
dividing b and \(A=q^{b/\ell}\).

In the Eisenstein integers write \(\beta=w+\omega\) for
\(\omega^2+\omega+1=0\). Its norm is N. It and its conjugate
are coprime since their difference is \(\sqrt{-3}\) and \(3\nmid N\).
Unique factorization and invertibility of raising units to \(\ell\)
give \(\beta=\gamma^\ell\). Then
\(\gamma-\bar\gamma\mid\sqrt{-3}\). As a nonzero integral multiple
of \(\sqrt{-3}\), it equals \(\pm\sqrt{-3}\). Therefore
\[
 \gamma=(d\pm\sqrt{-3})/2,\qquad
 d^2+3=4A,\qquad d^2=1\bmod48M .
\]
The last condition implies \(d=\pm1\bmod 3M\); also d is odd.
Excluding \(|d|=1\) gives \(|d|\ge6M-1=9,565,937\) and \(A>2^{44}\).
Since \(r<2^{53}\), \(N<2^{4M\cdot53}\), so \(\ell\le7,681,738\).

Set \(\theta=\arctan(\sqrt3/|d|)\). The bounds give
\((\ell+1)\theta<2(\ell+1)/|d|<3<\pi\). Hence
\[
 \frac{|\gamma^\ell-\bar\gamma^\ell|}{|\gamma-\bar\gamma|}
   =A^{(\ell-1)/2}\frac{\sin(\ell\theta)}{\sin\theta}>1 .
\]
Both differences have absolute value \(\sqrt3\), a contradiction.
This completes the equivalence for the actual grid.

## Which exceptional points can be written with the supplied powers?

Suppose \(t=A(r)/B(r)\bmod N\), with B(r) a unit, and both A and B
sums of at most 35,000,000 signed monomials, allowing repetitions,
negative exponents and choices depending on the individual candidate.
If \(t^2=3\), then \(t=\pm t_0\). Here is a direct size proof in the
spirit of the [level-five comparison](grid_aurif_fourier.md).

Reduce \(A^2-3B^2\) modulo
\(\Phi_{12M}(X)=X^{4M}-X^{2M}+1\). Since \(X^{6M}=-1\), each
monomial reduces to at most two terms with coefficients of magnitude
one. Each coefficient of the remainder is thus bounded by
\(4\cdot35000000^2\le r-2\), using the minimum
\(r=4,900,044,660,075,517\). At r the absolute remainder is at most
\[
 (r-2)\frac{r^{4M}-1}{r-1}< r^{4M}-r^{2M}+1=N.
\]
Divisibility by N forces zero and successive division by r forces
each coefficient to vanish. In the field at a primitive \(12M\)-th
root \(\zeta\), factor the difference of squares using
\((\zeta^M+\zeta^{-M})^2=3\). One factor vanishes, hence its
specialization at r vanishes modulo N. The argument bounds the
expanded expressions, allowing arbitrary reuse of powers. It does
not bound general circuits with cancellations after specialization.

## Cost and checks

Only the six exceptional positions from \(\pm t_0\) are supplied by
these expressions. They contribute two modulo four on every label.
Direct summation is also prohibitive. After the 37-bit screen,
\(k<4M\cdot53/37\), and the fraction with f(x) a unit is
\(\prod_{q\mid N}(1-3/q)\ge1-3k/2^{37}>0.9998\).
Even one visit per ordinary orbit at a prime would require about
\(N/4\) visits. A practical use would require a way to obtain the
exceptional count implicitly.

I checked 1,443,473 positions on 17 smaller cyclotomic inputs,
obtaining the correct decisions for seven primes and ten composites.
There were 103,530 sampled checks of the three involutions, sign
invariance, orbit lengths and composition. Explicit enumeration
of the roots and the direct Jacobi sum agreed. Six additional controls
included powers of 13 and products of up to four distinct primes.
For \(N=169,2197\) the sum gave two modulo four as predicted, showing
why the prime-power exclusion matters. The replay took 1.18 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_seed.py
~~~
