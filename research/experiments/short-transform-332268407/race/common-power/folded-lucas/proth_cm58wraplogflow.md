# Fractional heat projections with finite character transforms

The [positive heat measurements](proth_cm58wraplogheat.md)
can be computed to their required accuracy using only one
representative of each residue and a bank of imaginary shifts.
The only data required for each starting table are ordinary
complex powers of integers.

In the [replay](proth_cm58wraplogflow.py) three unfiltered
estimates rounded to 1, 2, 3. The filtered estimates gave the
correct prime counts **2, 3, 4** and recovered all nine prime
labels. The transforms took 217.695 ms together, versus 0.004 ms
for direct Proth testing. The group still has \(2^{M+28}\)
entries at prize size.

## Computing all times from the same input

Let \(M=332192807,\ Q=2^M,\ Z=2^{28},\ D=3ZQ\). Each
[wide label](proth_cm58wraplogroot.md) \(n=1+(2+3i)Q\) is a
unit strictly between one and D. For a heat time \(0<t<1\)
the desired quantity is
\[
 B_t(n)=\frac1t\prod_{p^a\parallel n}\binom{t+a-1}{a}.
\]
It lies in \([0,1]\). Use the following parameters for all
the labels simultaneously.

| Reading | Times | L | d | Shifts | Per-label alias bound | Pooled alias bound |
|---|---:|---:|---:|---:|---:|---:|
| Count | 7 | 51 | 220 | 221 | \(3.815\cdot10^{-10}\) | 0.008889 |
| Rank moments | 10 | 84 | 594 | 595 | \(1.231\cdot10^{-17}\) | 0.007518 |

For \(j=0,\ldots,d\) put \(s_j=2+2\pi i j/(L\log 2)\).
Take one character transform on \((\mathbf Z/D)^\times\),
\[
 f_j(\chi)=\sum_{1<a<D,\ (a,6)=1}a^{-s_j}\chi(a).
\]
The identity term at one is omitted before rounding.
We have \(|f_j|\le\pi^2/9-1<0.1\). Start at \(g_1=f_j\)
and halve the time by
\[
 g_t=\frac{(1+f_j)^t-1}{t}
     =\frac{2g_{2t}}{1+\sqrt{1+2t g_{2t}}}.
\]
All roots are principal. For each time read
\[
 R_{j,t}(n)=n^{s_j}\frac{1}{\varphi(D)}
           \sum_\chi\overline{\chi(n)}g_t(\chi) .
\]
A normalized inverse transform computes all these entries.
The labels have sign 1 modulo four and sign 2 modulo three.
The implementation combines the four sign channels first,
then inverts only the remaining axis of powers of five.
A weighted sum of the real parts over j gives the estimate.
The weights are specified below.

## What the fractional roots compute

Use Dirichlet convolution on positive integers and let
\(A=\sum_{(a,6)=1}[a]\), \(A_D=\sum_{1\le a<D,(a,6)=1}[a]\).
The basis elements multiply by \([a][b]=[ab]\).
Write \(c_t(m)\) for the coefficient of \([m]\) in
\((A_D^t-1)/t\), using the binomial expansion at one.
The expansion is absolutely convergent with weights \(m^{-2}\)
because the norm of \(A_D-1\) is below 0.1. Hence orthogonality
gives the exact identity
\[
 R_{j,t}(n)= B_t(n)+\sum_{\ell\ge1}
 c_t(n+\ell D)\left(\frac n{n+\ell D}\right)^{s_j}.
\]
The leading coefficient equals \(B_t(n)\) because \(n<D\).
The other terms are aliases from larger ordinary products.
Their coefficients can have either sign because the starting
sum was cut off before taking roots.

### Bounding the aliases from the finite starting sum

For \(r=5/4\) and \(D\ge384\), the following bound is uniform in
the heat time and in every unit \(1<n<D\).
\[
 \sum_{\ell\ge1}|c_t(n+\ell D)|
       \left(\frac n{n+\ell D}\right)^r <32 .
\]
To see this put \(U=A-A_D\) and use the absolute Dirichlet norm
\(\|F\|_r=\sum_m |F(m)|m^{-r}\). Set
\[
 \alpha=\zeta(r)(1-2^{-r})(1-3^{-r}),\qquad
 V=\frac{(D-6)^{1-r}}{3(r-1)}.
\]
The norm of U is at most V by integrating the decreasing
function on each progression of step six. At \(D=384\)
we have \(\alpha V<0.602\), and V decreases thereafter.
Expand
\[
 \frac{A_D^t-A^t}{t}=
   \sum_{k\ge1}\frac{(-1)^k}{t}\binom tk\,U^k A^{t-k}.
\]
The scalar coefficients have magnitude at most one.
The Euler factors give \(\|A^{t-k}\|_r\le\alpha^{k-t}
\le\alpha^k\), by bounding the absolute binomial coefficients
of \((1-x)^{k-t}\) by those of \((1-x)^{-(k-t)}\).

Fix all factors except one copy of U. The product must be n
modulo D, so that last factor belongs to a specified unit
residue modulo D and is greater than D. Its sum of inverse
r-th powers times \(n^r\) is at most \(\zeta(r)\).
Thus the projected norm of the k-th correction is at most
\(\zeta(r)V^{k-1}\alpha^k\).
The aliases of the infinite product itself contribute less
than \(\zeta(r)\) since \(B_t(m)\le1\). Adding gives
\[
 \zeta(r)\left(1+\frac{\alpha}{1-\alpha V}\right)
 <27.516<32 .
\]
This argument avoids dependence on the number of divisors of
any particular alias.

## An imaginary-shift filter with nonnegative weights

Let \(T_d\) denote the Chebyshev polynomial and \(a=\sec(\pi/L)\).
Use
\[
 P(u)=\left(\frac{T_d(a\cos(\pi u/L))}{T_d(a)}\right)^2
     =\sum_{j=0}^d w_j\cos(2\pi j u/L).
\]
The weights sum to one and are nonnegative. For a proof first
expand \(T_d(a\cos x)\) in \(a-1\). Every derivative of
\(T_d\) evaluated at \(\cos x\) has nonnegative cosine
coefficients because \(T_k'=kU_{k-1}\) and
\(U_{k-1}(\cos x)=\sum_{h=0}^{k-1}\exp(i(k-1-2h)x)\).
Multiplication by a power of \(\cos x\) preserves nonnegativity.
Squaring leaves only even frequencies by parity. The replay
gets the weights from the values at \(u=Lk/(2d+1)\).

The estimate \(\sum_j w_j\Re R_{j,t}(n)\) multiplies each
alias by \(P(\log_2((n+\ell D)/n))\). Since \(n<D\), the
argument exceeds one. On \(1\le u\le L-1\) we have
\[
 0\le P(u)\le 1/T_d(a)^2\le4\exp(-2\pi d/L).
\]
Here \(\operatorname{arcosh}(\sec x)=\int_0^x\sec y\,dy\ge x\)
for the relevant x. At larger u use \(P(u)\le1\) and
\(2^{-(2-r)u}\le2^{-3(L-1)/4}\). The preceding projected
norm bounds the entire alias error by
\[
          32\left(4e^{-2\pi d/L}+2^{-3(L-1)/4}\right).
\]
The replay verifies the table using interval arithmetic.

## Accuracy budget and cost

The two individual alias bounds are below \(2^{-b}\) for
\(b=31,56\) respectively. Allowing another \(2^{-b}\) per
label for numerical errors still gives a pooled error below
1/32 for the 23,300,718 survivors and maximum weights
1 and 26,214,400. The earlier interpolation and rounding
guarantees therefore apply.

For example suppose every complex input transform value and
each evaluated root function have absolute errors at most
\(\delta=2^{-2(M+30)-b-3}\) at their respective stages, with
the same bound for the normalized inverse transform.
On the disk \(|f|<0.2\) the derivative of
\(((1+f)^t-1)/t\) has magnitude below two. The normalized
inverse has maximum-norm operator bound one. With exact
weights and scaling this gives numerical error at most
\(4D^2\delta<2^{-b-1}\), leaving the other half for final
scaling, weighting and summation. The internal absolute
tolerances correspond to 664,385,708 and 664,385,733 bits.
These are sufficient stage tolerances. Implementing long
transforms would also require control of rounding within each
stage. Raising the real exponent alone, the same envelope
bounds aliases by \(32\cdot2^{-(s-5/4)}\), but the final
amplification then grows as \(D^s\).

For \(N=\varphi(D)=2^{M+28}\), a streamed FFT implementation
needs order N entries of working storage and
\(O((d+1)(1+\#\text{times})N\log N)\) arithmetic operations.
The filter reduces the real power needed for alias suppression.
The residue axis still makes this full transform impractical.

## Reduced experiments

| M | Labels | Raw count | Filtered count | Largest raw heat error | Largest filtered error |
|---:|---:|---:|---:|---:|---:|
| 5 | 4 | 1.36736 | 2 | 0.40111 | \(7.98\cdot10^{-13}\) |
| 7 | 5 | 2.34663 | 3 | 0.35829 | \(1.06\cdot10^{-12}\) |
| 9 | 8 | 2.73696 | 4 | 0.40176 | \(9.82\cdot10^{-12}\) |

The raw count applies the same seven-time extrapolation with
only the zero shift. The filtered counts in the table are
rounded. All 119 heat values in double precision were checked
against rational factor formulas. Direct Proth and FLINT
primality agreed on the labels.

A separate 168-bit FLINT ball calculation performed all
595 shifts at the first exponent, using direct square roots
and interval Fourier transforms. Its 40 heat values matched
the rational formulas within \(1.50\cdot10^{-20}\).
The thirteen weighted moments recovered prime ranks 3 and 4.
This calculation used 1.169 CPU seconds. The full replay
used 1.3896 internal CPU seconds, 1.94 elapsed seconds and
60,604,416 peak resident bytes on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogflow.py
~~~
