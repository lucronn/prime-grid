# Counting the primes with 29 samples of a divisor sum

Take any subset of the [6,072,399 screened labels](grid_octic_strips.md) and let \(M\) be the product of their candidates. Define one function of a complex variable
\[
 f(z)=\sum_{d\mid M}\cos\!\left(\frac{\pi\log_2(d/\sqrt M)}{z}\right).
\]
The sign at \(T=332192809\) gives the parity of the number of prime labels. At most **29 evaluations of a logarithmic derivative** suffice to count them exactly, including the case of an even positive count. With **65 evaluations** one can also recover the sum of their grid labels. The number of evaluations is independent of the subset size.

On a smaller grid the [replay](grid_octic_frequency.py) recovered the prime labels in all 32 subsets, using direct sums over ordinary divisors. The query count is a reduction to evaluating a particular function. A fast way to evaluate it on the full product is open. Each full-size sum has at least \(2^{6072399}\) terms. Even with a prime present and free uniform samples, the [sampling bound](grid_octic_frequency_noise.md) puts the probability of getting the parity sign right by averaging a trillion independent draws at 53.8% or less. The direct screen for the [prize-size family](grid_octic.md) still leaves all its surviving labels unresolved.

## Why the zeros single out the prime labels

For \(p^e\parallel M\), write \(b_p=(\log_2p)/2\) and \(a_p=(e+1)b_p\). Pair each divisor with its complement. The exponential sum equals the cosine sum, and expanding the choices at each prime gives
\[
 f(z)=\prod_{p^e\parallel M}\frac{\sin(\pi a_p/z)}{\sin(\pi b_p/z)}.
\]
The inputs have \(27t^8<N_v<28t^8\) for \(t=2^R v,\ R=41524074,\ 2^{27}<v<2^{29}\). Consequently
\[
 T+3.7<\log_2 N_v<T+19.81.
\]
A prime candidate occurs once in \(M\), since its value exceeds every proper divisor of every candidate. In fact all factors of a composite exceed \(2^{28}\) after screening, so a proper prime divisor has \(\log_2 p<T-8\).

Every **composite-label contribution** has \(a_p<T-8\), even when prime factors repeat or are shared.

* For a prime appearing only in one composite with \(e=1\), use the preceding proper-divisor bound. If \(e\ge2\), then \(a_p\le3(T+20)/4\).
* A shared prime divides at most eight labels by the degree of the octic and the screen cutoff exceeding every label difference. Order its exponents in those labels decreasingly. Each exponent after the first contributes less than 1,650 bits by the [pairwise gcd bound](grid_octic_batch.md). The extra \(\log_2p\) in \(2a_p\) also costs less than 1,650 bits. Thus \(2a_p<T+20+8\cdot1650<2(T-8)\).

All denominators have \(b_p\le(T+20)/2\). On the real line at \(z=T\) just the prime candidates supply a negative numerator. In the half-plane \(\Re z>T-7\) the only zeros are the distinct, simple zeros \(\log_2N_v\) for prime labels. Indeed the next possible positive zero \(a_p/2\) is already outside. There are no poles there.

## A circle for the whole pool

Put
\[
 z(w)=T-7+16\frac{1+w}{1-w},\qquad
 W(w)=wz'(w)\frac{f'(z(w))}{f(z(w))},\qquad
 g(z)=2^{(z-8R-\log_2 28)/8}.
\]
On \(|w|=r<1\) the image is a circle with real intersections \(T-7+16(1-r)/(1+r)\) and \(T-7+16(1+r)/(1-r)\). Already at \(r=0.27\) these are approximately \(T+2.197\) and \(T+20.836\), enclosing the entire prime interval. The image of the open unit disk lies in the required half-plane. For any \(0.27\le r\le0.9\) the argument principle yields
\[
 \frac{1}{2\pi}\int_0^{2\pi} W(re^{i\theta})\,g(z(re^{i\theta}))^j\,d\theta
   =\sum_{N_v\ {\rm prime}}g(\log_2N_v)^j.
\]
For \(j=0\) this is the count. At a prime zero, \(g=v(F(t)/(28t^8))^{1/8}\). Since \(1-3/t<F(t)/(28t^8)<1\), the difference from \(v\) is at most \(3\cdot2^{-R}\). Even after summing over all possible labels the error for any of \(j=1,2,3\) is below \(2^{-100}\).

## Precision and number of evaluations

On the circles of radii 0.27, 0.5 and 0.9, the distance from \(z\) to any \(a_p\) or \(b_p\) exceeds one. For \(c=a_p\) or \(b_p\), the nearest integer to the real part of \(c/z\) is zero or one. Hence the distance of \(c/z\) from the integers exceeds \(1/|z|\). Using
\[
 |\sin(\pi(x+iy))|^2=\sin^2(\pi x)+\sinh^2(\pi y)
     \ge4\,{\rm dist}(x+iy,\mathbf Z)^2
\]
and \(|\cot u|^2\le1+1/|\sin u|^2\) gives \(|\cot(\pi c/z)|\le |z|\). Differentiating the product now bounds the logarithmic derivative by
\[
 \left|\frac{f'(z)}{f(z)}\right|
 \le\frac{\pi}{|z|}\sum_p(a_p+b_p)
 \le\frac{3\pi\log_2 M}{2(T-7)}.
\]
Here \(e+2\le3e\). Also \(|wz'(w)|\le2880\), \(|g(z)|<2^{64}\), so the integrand is bounded on both boundary circles by \(B_j=2^{38+64j}\).

Average the integrand at \(w=\tfrac12 e^{2\pi i l/s}\), \(0\le l<s\). Only Laurent coefficients with indices divisible by \(s\) survive. Cauchy's bound on the two boundary circles gives absolute error at most
\[
 B_j\left(\frac{0.54^s}{1-0.54^s}+\frac{(5/9)^s}{1-(5/9)^s}\right).
\]
Complex conjugates contribute together, so only \(s/2+1\) distinct samples are needed. Each row below also gives the smaller moments with the same samples. The error ceilings are rounded up.

| Largest moment \(j\) | Nodes \(s\) | Distinct samples | Quadrature error below |
|---:|---:|---:|---:|
| 0 | 56 | 29 | 0.00168 |
| 1 | 128 | 65 | 0.01101 |
| 2 | 208 | 105 | 0.00076 |
| 3 | 280 | 141 | 0.00577 |

An additional absolute numerical error of at most \(1/4\) in the **weighted average** still permits exact rounding. Precision in the separate divisor sums must take cancellation into account. For a single hit the first moment gives \(v\) directly. When the count is two or three, Newton's identities applied to the first two or three moments recover a polynomial whose roots are the labels. For larger counts, at most 23 additional subset counts by bisection isolate one label.

## Experiment

At \(R=93\) the five inputs from the [row controls](grid_octic_row.py) have all their prime zeros between 817 and 830, and all other positive zeros below 809. The scaled map uses \(811+10(1+w)/(1-w)\), inner radius \(1/3\), sampling radius 0.55 and outer radius 0.8. The inner real intersections are 816 and 831. The same estimates give \(|W|<2^{15}\) and \(|g|<2^{20}\). At 160 nodes all four moment errors are below \(1/16\), with less than \(2^{-50}\) additional error from replacing the approximate labels by integers.

Using 144-bit complex ball arithmetic, the replay evaluated \(f\) and \(f'\) directly from divisor lists. It also compared three logarithmic derivatives per batch with the independent sine product. All 32 subsets matched, including 28 with a prime and four without. The five-label batch yielded the moments
\[
 (3,\ 2371,\ 2144491,\ 2076261211)
\]
and recovered **375, 921, 1075**. The lists came from supplied, independently checked small-instance components. The experiment used 98,415 cosine terms and about 2.2 CPU seconds on one low-priority thread.

~~~sh
python -B grid_octic_frequency.py
~~~
