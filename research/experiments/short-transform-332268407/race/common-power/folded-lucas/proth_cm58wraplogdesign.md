# Positive character weights that cancel 512 selected aliases

A single arithmetic progression of **1,024 shifts** cancels
512 specified prime contributions to the [Gaussian
scan](proth_cm58wraplogscan.md) exactly. The weights are positive
real algebraic numbers. Rational weights would require at least
\(2^{512}\) shifts for the same exact zeros. This comparison
counts cyclic frequencies after averaging the four sign channels.

One unselected prime, **233**, still has response of magnitude
0.229847. It forces a scaled frequency error larger than
\(0.22(D/233)^2\) at some frequency used by the scan. Pairing
with the opposite shifts leaves an error larger than
\(0.12(D/233)^2\). At four small exponents the sparse design found
the correct first index once and the paired version twice.
Complete quadrature found all four. [Replay](proth_cm58wraplogdesign.py)

## Which aliases to cancel

Take \(M=332192807,\ D=3\cdot2^M,\ a=1+2^{M+1}\).
After averaging signs modulo three and four, the remaining
ordinary indices satisfy \(n=5\bmod12\). Let
\(N=2^{M-2}\) and write \(n=5^{x(n)}\bmod2^M\).
The target a has \(x(a)=0\). A weighted list of character
indices with weights \(w_k\) summing to one multiplies each
contribution by
\[
                 W(x)=\sum_{k=0}^{N-1}w_k e^{-2\pi i kx/N}.
\]
The full average keeps only \(x=0\).

For each \(t=2,\ldots,513\) choose the smallest prime
\(p_t=1+k_t2^t\) with \(k_t\) odd and \(p_t=5\bmod12\).
The replay verifies these using [exact small and Proth
tests](proth_cm58wraplogcoset.py). The largest multiplier
is 3,875. All these primes are below the cutoff D, so they
have coefficient one in the finite Dirichlet logarithm.
Since \(v_2(5^{2^j}-1)=j+2\), we have
\(v_2(x(p_t))=t-2\). Their phases have the 512 distinct
orders \(2^{M-t}\).

## A positive real quadrature

Use characters that factor through the dyadic modulus
\(2^{514}\). In the construction let \(s=512,\ R=2^s\).
A frequency k modulo R stands for the original index
\(kN/R\). The reduced exponent \(x(p_t)\bmod R\) gives
a phase of order \(2^b\) with \(b=514-t\). Write that phase
as \(e^{-2\pi i u_b/2^b}\) with \(u_b\) odd.

Choose an odd stride q so that
\(c_b=\cos(2\pi q u_b/2^b)\le0\) at every order.
Start with \(q=1\). The first two cosines are always
minus one and zero. At step \(b\ge3\), adding \(2^{b-1}\)
to q reverses the sign of \(c_b\) and preserves all earlier
phases. Use the addition only when the current sign is positive.

Form the polynomial
\[
 P(z)=\frac{1+z}{2}\prod_{b=2}^s
                    \frac{1-2c_bz+z^2}{2-2c_b}.
\]
Its coefficients are nonnegative, sum to one and occupy at
most \(2s\) positions. Give frequency \(qj\bmod R\) the
coefficient of \(z^j\). The response at each chosen prime
is zero because the corresponding phase and its conjugate
are roots of that factor. The construction works for any
one phase of each successive dyadic order.

For these primes all 1,024 coefficients were positive. An
independent evaluation of the expanded polynomial with 192-bit
ball arithmetic enclosed the selected zeros with absolute
residual bounds below \(2.32\cdot10^{-49}\).
The smallest weight has base-two logarithm about −840.531.
Exact cancellation follows from the factors above. Numerical
use at prize scale would require controlling the errors after
multiplication by \((D/p_t)^2\).

## Limits on other weights

**Exact rational zeros.** Let \(V(z)=\sum_{k<N} w_k z^k\)
with rational coefficients. Vanishing at the single prime
phase of order \(2^{M-t}\) forces divisibility by its entire
cyclotomic polynomial. The product of the 512 required factors is
\[
 \prod_{\ell=1}^{s}(1+z^{N/2^\ell})
       =\sum_{j=0}^{2^s-1}z^{jN/2^s}.
\]
The quotient has degree below \(N/2^s\), so each nonzero
coefficient of the quotient is repeated \(2^s\) times in V.
This lower bound is attained by the normalized product.
It covers signed rational weights as well.

**Independent choices of frequency bits.** Start with a fixed
shift. For each selected distinct bit j, add either zero or
\(q2^j\) with independent real weights that sum to one, where
one common q is odd. At a phase of order \(2^b\), with odd
numerator u after the stride, the factor has modulus at least
\(\lvert\cos(\pi u2^j/2^b)\rvert\). This follows by minimizing
\(\lvert1-\lambda+\lambda e^{i\theta}\rvert\) over real
\(\lambda\). Without a genuinely varying bit \(j=b-1\)
the product is bounded below by
\[
 \prod_{r=2}^b |\cos(\pi u/2^r)|
 =\frac{1}{2^{b-1}|\sin(\pi u/2^b)|}\ge 2^{1-b}.
\]
Omitting other factors only increases this lower bound.
For \(p_t<4096\cdot2^t,\ b=M-t\), the individual normalized
contribution then exceeds \(18\cdot 2^{b-24}\). Thus even
suppressing each selected contribution to magnitude below
one individually requires all 512 distinct opposite bits.
The independent choices occupy at least \(2^{512}\) frequencies
because odd multiplication permutes the binary indices. This
bound concerns termwise suppression. Other terms could cancel
in the sum.

**Average suppression of whole orders.** For arbitrary complex
weights on J frequencies with \(J\le 2^s\), the mean squared
response on all x outside the multiples of \(2^s\) is at least
\[
              \frac{1/J-2^{-s}}{1-2^{-s}}.
\]
Indeed Parseval gives total mean square \(\sum_k |w_k|^2\).
The excluded frequencies contribute
\(2^{-s}\sum_r|\sum_{k=r\bmod N/2^s}w_k|^2\) to this mean.
By Cauchy–Schwarz this is at most \(J2^{-s}\sum|w_k|^2\),
and \(\sum|w_k|^2\ge1/J\). Equality holds with J equal weights
in one such class. For the constructed polynomial the RMS over
all x was 0.124371 or less. This is a response calculation over
residues, independent of the distribution of primes.

## A surviving prime gives a deterministic error

The ball calculation gives
\[
 |W(x(233))|>0.2298,\qquad
 \Re W(x(233))<-0.1312 .
\]
Use the [one-sided Chebyshev certificate](proth_cm58wraplogcoset.md)
with \(H=2304,\ L=56,\ \delta=0.09,\ p=233\). It takes a convex
combination of the scaled frequency discrepancies after multiplying
each by \((p/D)^{s_h}\). The p contribution is \(W(x(p))\).
Every other term receives the filter at \(\log(n/p)\).

For \(n<D/2\), the target has no terms and the finite logarithm
contains only prime powers with coefficient at most one.
The only other integers \(5\bmod12\) within log distance
0.09 are \(221=13\cdot17\) and \(245=5\cdot7^2\), both
absent. The response at five vanishes exactly. From 17 onward,
the contribution through the stop interval is at most
\[
 2e^{-\pi H\delta/L}
 \left((233/17)^2+\frac{233^2}{12\cdot17}\right)
 <0.008054
\]
by summing the entire progression using a decreasing integral.
Frequencies from ordinary indices above
\(233e^{L-\delta}\) and below \(D/2\) contribute at most
\(e^{-111}+20e^{-55.5}<2^{-70}\). The global absolute
Dirichlet norm at \(3/2\) used in the one-sided certificate
bounds both series from \(D/2\) onward by
\(233^2\sqrt{2/D}<2^{-500}\).

The total leakage is below 0.0081. Since the quadrature
weights and the certificate weights are nonnegative and both
sum to one, at least one scaled discrepancy exceeds
\(0.22(D/233)^2\) in magnitude. Pairing every shift equally
with its opposite replaces W by its real part and gives the
second bound. These are failures of the specified frequency
tolerance for these particular designs.

## Reduced experiments

At exponent m use \(s=m-2\), take the corresponding initial
prime witnesses \(t=2,\ldots,m-1\) and form the same polynomial.
Some witnesses exceed the reduced input cutoff and then serve
only as phase constraints. All three estimates use the same
finite logarithm, Möbius correction and width \(1/21\).

| m | Stride | Shifts | Full first index | Sparse | Paired | Largest sparse frequency error |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | 6 | 2 | 2 | 2 | 8.04 |
| 7 | 21 | 10 | 0 | 1 | 0 | 18.63 |
| 9 | 85 | 14 | 7 | No valid estimate | 0 | 125.47 |
| 11 | 309 | 18 | 6 | 0 | No valid estimate | 5,092.41 |

The replay evaluated the full character rows as controls and
selected the indicated shifts from them. It checked 87,380
binary subproducts and verified all reduced phase zeros and
the Parseval identity. The prime prefix and 1,024-weight
calculation used 0.557 CPU seconds. Total internal CPU time
was 0.7775 seconds, with 1.14 seconds elapsed and 89,014,272
peak resident bytes on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogdesign.py
~~~
