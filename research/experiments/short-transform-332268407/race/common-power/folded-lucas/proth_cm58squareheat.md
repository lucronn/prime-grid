# Compressing the square factors of a diffusion sum

For \(S=2^u s,\ s=1\bmod6,\ u\ge1,\ n=1+58S^2\), write
\(D=3n,\ T=\sqrt D,\ \chi(j)=(-D/j)=(j/D)\).
For squarefree \(n\), the [heat formula](proth_cm58thermal.md)
at time one is
\[
 h(-D)=\sum_{j\ge1}\chi(j)W(j/T),\qquad
 W(x)=\frac{e^{-\pi x^2}}{\pi x}+\operatorname{erfc}(\sqrt\pi x).
\]
The [ideal class count](proth_cm58ideal.md) is two modulo four
for a prime, zero for a squarefree composite. The formula uses
a primitive character. A nonsquarefree input can have a
different theta transformation. Any use as a prime filter
can demand the prime prediction and keep a final Proth proof.

## A product for large collections of terms

Assume \(n\) prime, and let \(P\) be squarefree and coprime to
\(6n\). Retain all \(j=t m^2\) and \(2t m^2\) with \(t\mid P\)
and \(m\ge1\). These sets are disjoint by unique factorization.
Write \(H_P\) for the retained signed sum and \(q=e^{-\pi n^3/3}\).
Then
\[
 \left|H_P-\frac{2\pi T}{27}
             \prod_{p\mid P}\left(1+\frac{\chi(p)}p\right)\right|
 <2^{11}(P/T)^{3/2}+\frac{q}{(1-q)^2}.                         \tag{1}
\]
The error concerns the retained portion alone. The omitted
terms include every prime index above the largest divisor
prime of \(P\), apart from possible zero character values.

For the [prize pool](proth_diffusion_fareypool.md) we can
put every prime from five through \(2^{24}\) into \(P\).
The result has **1,077,869 factors and 24,197,141 bits**.
At \(T>2^{166\,096\,418}\) the error is below
\(2^{-212\,000\,000}\). This replaces \(2^{1\,077\,869}\)
divisor choices and both square progressions for each with
one product. This is a symbolic cost reduction for a piece
of the sum. Its [ranking test](proth_cm58arc.md) and the
[missing-sign calculation](proth_cm58band.md) address how
much of the prime information survives.

## Proof by removing the singularity

Let \(g(w)=W(w^2)-1/(\pi w^2)\), continued at zero with
\(g(0)=1\). It is smooth, even, and has integral zero. Indeed
it has the following antiderivative, zero at zero and at
both infinities,
\[
 w\operatorname{erfc}(\sqrt\pi w^2)+
                    \frac{1-e^{-\pi w^4}}{\pi w}.
\]
Consequently Poisson summation gives, for \(a>0\),
\[
 F(a)=\sum_{m\ge1}W(am^2)=\frac{\pi}{6a}-\frac12+E(a),
 \qquad |E(a)|\le\frac{\|g^{(4)}\|_1}{1440}a^{3/2}.
\]
The first term sums the removed pole. The error is
\(a^{-1/2}\sum_{k\ge1}\widehat g(k/\sqrt a)\) with Fourier
phase \(e^{-2\pi i x\xi}\). Four integrations by parts apply
since the function and its derivatives decay at least as
\(O((1+|w|)^{-2})\). Use \(\zeta(4)/(2\pi)^4=1/1440\).

For a numerical bound put \(U(w)=\operatorname{erfc}(\sqrt\pi w^2)\),
\(V(w)=w^2e^{-\pi w^4}\). Then
\[
 g(w)=U(w)-\int_0^1 t^{-1/2}V(t^{1/4}w)\,dt .
\]
The fourth derivative norm is at most
\(\|U^{(4)}\|_1+4\|V^{(4)}\|_1/5\) by scaling. In the basis
\(e^{-\pi w^4}\pi^j w^{4j-2}\) for \(1\le j\le4\) their fourth
derivative coefficients are
\[
 (240,-768,256,0),\qquad(-360,2160,-1664,256).
\]
The integral of basis element \(j\) is
\(\pi^{1/4}\Gamma(3/4)(3/4)_{j-1}/2\), with rising factorial.
Log convexity of gamma gives the leading factor at most
\(\sqrt\pi/2<1\). The bound is \(1152+4\cdot5088/5<5223\).

Now \(\chi(2)=-1\), and multiples of three in \(m\) contribute
zero. Before removing multiples of \(n\) in \(m\), the part
for each \(t\) is \(\chi(t)\) times
\[
 F(a)-F(9a)-F(2a)+F(18a),\quad a=t/T .
\]
The constants cancel and the main term is \(2\pi/(27a)\).
Summing main terms over \(t\mid P\) gives (1).
The error multiplier is at most
\(5223\cdot28(1+2^{3/2})\zeta(3/2)/1440<2^{11}\),
using \(\sum_{t\mid P}t^{3/2}\le P^{3/2}\zeta(3/2)\)
and \(\zeta(3/2)<3\).

For \(m=nk\) the absolute contribution for each \(t,k\)
is bounded by \(W(x)-W(2x)\le e^{-\pi x^2}\) at
\(x=t n^2 k^2/T\ge1\), by the standard Gaussian tail
bound. Use \(t^2k^4\ge t+k-1\) to obtain the remaining
term in (1).

## Direct controls

On all 42 even \(2\le S\le126,\ 3\nmid S\), every input
was squarefree. Summation through \(\lceil5T\rceil\) agreed
with independent primitive reduced-form counts to within
\(1.71\cdot10^{-13}\) and recovered all 23 primes with
zero composite passes. On this range the omitted absolute
tail is bounded by \(T\int_5^\infty e^{-\pi v^2}\,dv<10^{-30}\).
The observed error includes floating-point rounding. For each
prime and all 16 divisors \(P\mid5005\) the largest difference
in (1) divided by \((P/T)^{3/2}\) was 13.5371. A separate
implementation using the squarefree part of each integer
reproduced these 368 comparisons.

The term count grew roughly fourfold with each increase of
two in \(u\). The reference timing uses built-in modular
powering averaged over 2,000 calls per input. Both methods
here run on small inputs. The full heat computation uses
floating point for a diagnostic, with independently checked
answers. The Proth test is exact.

| \(s=1,\ u\) | Terms | Direct heat CPU seconds | Proth CPU microseconds |
|---:|---:|---:|---:|
| 5 | 2,111 | 0.00147 | 0.831 |
| 7 | 8,443 | 0.00612 | 1.024 |
| 9 | 33,769 | 0.02871 | 1.380 |
| 11 | 135,075 | 0.11404 | 1.447 |
| 13 | 540,300 | 0.48525 | 4.428 |

The cutoff of \(5T\) is for these small controls. At prize
size even the absolute tail bound at that cutoff scales with
\(T\). The [replay](proth_cm58squareheat.py) used 2.115
internal CPU seconds, 3.06 elapsed and 128,958,464 peak
resident bytes on one nice-19 M4 thread. The independent
control used 1.455 CPU seconds. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58squareheat.py
~~~
