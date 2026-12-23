# A quadratic sum on the zero-product relation

For odd \(n>1\), write \(e_n(u)=\exp(2\pi i u/n)\),
\(g_n(a)=\sum_{x\bmod n} e_n(ax^2)\). For a unit \(a\bmod n\) let
\[
 C_n(a)=\frac{\sum_{xy=0\bmod n}e_n(a(x^2+y^2))}{g_n(a)} .
\]
The probe \(C(n)=C_n(1)\) satisfies
\[
                   n\text{ prime}\quad\Longleftrightarrow\quad
                   |C(n)|<9/4 .
\]
The separation is large. Uniform sampling of its Fourier terms
still requires order \(n\) samples for constant root mean square
error on primes. [Exact replay](proth_cm58wrapkernelgauss.py)

## Prime powers and CRT

Put \(q=p^k\). The sum \(G_j\) over \(x\) divisible by \(p^j\)
of \(e_q(ax^2)\) equals \(g_q(a)\) for \(2j\le k\), since it is
\(p^j g_{p^{k-2j}}(a)\) and \(g_{p^r}(a)=p g_{p^{r-2}}(a)\)
for \(r\ge2\), with \(g_1=1\). The recurrence follows by summing
over the last base-\(p\) digit. For \(2j\ge k\), \(G_j=p^{k-j}\).

The rectangles \(p^j\mid x,\ p^{k-j}\mid y\) cover the zero-product
pairs. The covering indices of each pair are consecutive, so
subtracting adjacent intersections counts it once. The numerator is
\[
 \sum_{j=0}^kG_jG_{k-j}-\sum_{j=0}^{k-1}G_{j+1}G_{k-j}.
\]
Substitution and division by \(g_q(a)\) give
\[
 C_{p^{2m}}(a)=p^m,\qquad
 C_{p^{2m+1}}(a)=p^m(2-1/g_p(a)).
\]
For \(n=d^2R\) with \(R\) squarefree, CRT twists the additive
character at each \(q=p^k\parallel n\) by \((n/q)^{-1}\).
Consequently
\[
 C_n(a)=d\prod_{p\mid R}
       \left(2-\frac{1}{g_p(a(n/p^{v_p(n)})^{-1})}\right).
\]
For \(a=1\) and \(n=p\), the standard quadratic Gauss sum is
\(\sqrt p\) for \(p=1\bmod4\) and \(i\sqrt p\) for \(p=3\bmod4\).
Thus \(|C(p)|\le\sqrt{13/3}\). Every twisted factor has magnitude
at least \(2-1/\sqrt5\), since at 3 its reciprocal Gauss sum is
imaginary. A composite has \(d\ge3\) or at least two factors,
so \(|C(n)|\ge(2-1/\sqrt5)^2>9/4\). With all factors above
947,918,838 the composite lower bound exceeds 3.999.

## Where the signal occurs

Insert \(n^{-1}\sum_t e_n(atxy)\) for the zero-product indicator
and complete the square in \(x\). With \(A_t=1-t^2/4\bmod n\),
\[
                 C_n(a)=\frac1n\sum_{t\bmod n} g_n(aA_t).
\]
Each solution of \(t^2=4\bmod n\) contributes one to the mean.
There are \(2^{\omega(n)}\) such roots by independent signs at
each prime power, where \(\omega\) counts distinct primes.
Any root other than \(2,-2\) gives a proper factor by taking
\(\gcd(t-2,n)\). On the [remaining labels](proth_cm58wraprange.md)
\(2^M<n<2^{M+63}\), \(M=332192807\), and each prime exceeds
\(2^{29}\). Thus \(\omega(n)\le11454926\). One uniform draw
hits an extra root with probability below \(2^{-320737881}\).

Averaging \(C_n(a)\) over all unit twists gives the integer
\(d\,2^{\omega(R)}\). Indeed \(g_p(a)=(a/p)g_p(1)\) and the
local signs are independent and balanced. For squarefree \(n\)
this average is exactly the root count. For prime powers of even
exponent the other singular terms also matter.

## A real readout and its cost

For odd \(n\), switching from \(x,y\) to \(x-y,x+y\) gives
\(|g_n(c)|^2=n\gcd(c,n)\). The exact second moment is
\[
 \frac1n\sum_t |g_n(aA_t)|^2
 =\sum_t\gcd(t^2-4,n)
 =n\prod_{p^k\parallel n}\bigl(1+2k(1-1/p)\bigr).
\]
Expand each GCD as a sum of Euler totients over its divisors
and count the \(2^{\omega(b)}\) roots modulo each \(b\mid n\).
Subtracting the prime value \(3n-2\) leaves
\[
             \sum_{t\ne\pm2}\bigl(\gcd(t^2-4,n)-1\bigr).
\]
Every positive term exhibits a factor via a GCD of \(t-2\)
or \(t+2\) with \(n\). A composite always has one, for example
at \(t=2+p\) for a proper prime divisor \(p\). Scanning the
summands amounts to trying ordinary divisors.

For the direct uniform sample mean the one-draw variance on
primes is \(3n-2-|C(n)|^2\), using squared complex error.
Even adding the known contribution 2 separately and sampling
only the remaining \(n-2\) terms gives variance
\(((n-2)^2-1)/n=n-4+3/n\) after rescaling. Independent draws
divide this variance by the sample count. An efficient evaluation
of the full sum without the factorization remains open.

## Verification

The replay enumerates all pairs and all Fourier terms on the
odd moduli 3 through 127 plus 135, 169, 225, 315 and 385. It
compares integer polynomials modulo the cyclotomic polynomial,
including all unit twists in the average. All 30 primes and 38
composites passed. The checks encountered 72 extra roots and
2,138 positive factor terms. One low-priority thread took
0.203 internal CPU seconds and 0.53 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapkernelgauss.py
~~~
