# Packing a signed quartic square into half as many Gaussian slots

The [signed replay](prime_norm_window_wheel_quarticnegpack.py) checked
two packings on reduced lengths. Each negative-twist channel uses
one forward and one inverse transform of length \(m=n/2\), which
would be 786,432 at production width.
The frequency stage needs only independent Gaussian squares. A
matched cyclic control needs another **1,966,074 base-field products
and 4,718,579 additions** per channel there. Extra twist rotations
can consume that saving. With a simple first radix-two split and
Good–Thomas on both sides, the negative path spends 393,234 more
products and saves 786,407 adds per channel.

## Real weights and the sign of the wrap

Use \(X=2^a\), \(e_j=\lceil ja/n\rceil\),
\(n=3\cdot2^{19}=2m\), \(m=3R\), \(R=2^{18}\). For one root
\(x\) of \(x^4+t x^3+v x^2+1=0\) in a
[selected field](prime_norm_window_wheel_quarticnegfields.md), let
\(y=x2^{-a}\). The primes satisfy \(p=-1\bmod 2n\). Work in
\(\mathbb F_p[\mathrm i]\) with \(\mathrm i^2=-1\).
Choose \(\eta\) of order \(2n=4m\) with
\(\eta^m=\mathrm i\), conjugating the generator when necessary.
All its powers invert by conjugation.

For negative character \(y\), take
\(b=(-y)^{n^{-1}\bmod((p-1)/2)}\) in the prime field. This gives
\(b^n=-y\) because \(-y\) is a square and the exponent inverse
exists. Form the real values
\[
 w_j=2^{e_j}b^j,\qquad
 A_j=w_j\sum_{d=0}^3 x^d D_{j+dn},\qquad 0\le j<n.
\]
Square the polynomial with coefficients \(A_j\) modulo \(Z^n+1\).
A wrapped product contributes \(-b^n=x2^{-a}\), the required
block advance and weight adjustment. The unnormalized inverse below
contributes \(m\). Divide output \(j\) by \(m x^2 w_j\) to obtain
the [native channel](prime_norm_window_wheel_quarticprice.md).
Each inverse multiplier can be precomputed as one scalar. The
cyclic control instead takes \(b^n=y\) and a positive wrap.

For either sign \(s=\pm1\) map \(Z^m\) to \(s\mathrm i\).
This respects \(Z^{2m}=-1\) and encodes the two halves as
\(C_j=A_j+s\mathrm i A_{j+m}\). The map is bijective over the
base field since real and imaginary parts recover both halves.
Take \(\rho^m=s\mathrm i\) and \(\omega=\eta^4\). The ordinary
length-\(m\) transform of \(C_j\rho^j\) evaluates at exactly the
roots \(\rho\omega^k\) of \(Z^m-s\mathrm i\). Square each value,
invert, multiply by \(\rho^{-j}\), and take the real and \(s\)
times the imaginary part. The sign reversal is essential.

## Two ways to place the twist

**Radix three first.** Take \(\rho=\eta^{-3}\), \(s=1\).
For \(j=d+uR\) and \(k=q+3\ell\), the factor \(\rho^{uR}\)
is just \((-\mathrm i)^u\). Apply these swaps and signs, transform
the three values at fixed \(d\) using \(\omega^R\), then multiply
branch \(q\) by \(\eta^{(4q-3)d}\). Finish with three ordinary
length-\(R\) transforms at \(\omega^3\). Reverse the stages with
conjugate factors. This absorbs the twist into the existing middle
diagonal. The same cyclic layout uses \(\eta^{4qd}\).

**Good–Thomas.** Take \(\rho=\eta^3\), \(s=-1\), so
\(\rho^R=\mathrm i\). Store input \(j=d+uR\) at
\((c,d)=(j\bmod3,j\bmod R)\) and multiply it by \(\mathrm i^u\).
The coordinates are bijective by coprimality. For frequency
\(k=qR+3\ell\bmod m\) the kernel is
\[
 \rho^j\omega^{jk}
 =\mathrm i^u(\omega^R)^{cq}\rho^{d(1+4\ell)}.
\]
Thus the binary part consists of three transforms in \(Z^R=\mathrm i\).
Compute those first so each three-point forward transform, square
and inverse can run together at fixed binary frequency. Undo the
input permutation and quarter turns after the binary inverse.

The replay splits each binary input \(B_d\) at \(H=R/2\). For
\(q=0,1\) the two length-\(H\) transforms at root \(\rho^8\)
receive
\[
  (B_d+(-1)^q\sigma B_{d+H})\rho^{(1+4q)d},\qquad
  \sigma=\rho^H,\quad 0\le d<H .
\]
Here \(\sigma=\lambda(1+\mathrm i)\) and \(2\lambda^2=1\).
Fold \(\lambda\) into the input scalar weights on the upper
positions and do the two sums or differences. On exit put the
same scalar into the final inverse multipliers after the sums.
The toy arithmetic keeps these factors explicit for inspection.

## Cyclic packed control and counts

Pack even and odd real inputs as \(A_{2j}+\mathrm i A_{2j+1}\)
and call the length-\(m\) transform \(F\). At frequency \(k\)
write \(U=F_k=E+\mathrm i O\),
\(V=\overline{F_{-k}}=E-\mathrm i O\). The odd-times-odd
product advances one packed index, giving the output
\(E^2+\omega^k O^2+2\mathrm i EO\). A shared correction yields
both bins using
\[
 \Delta=(1+\omega^k)(U-V)^2/4,\qquad
 G_k=U^2-\Delta,\quad G_{-k}=\overline{V^2-\Delta}.
\]
At zero use \(2ab\) and \((a+b)^2-2ab\) for \(F_0=a+\mathrm i b\).
At \(m/2\) just square. Both cost two products and three adds.

Charge a Gaussian square at two products and three adds using
\((a+b)(a-b),2ab\). Charge a general fixed Gaussian rotation at
three products and three adds using \(c(a+b)-b(c+d)\) and
\(c(a+b)-a(c-d)\), precomputing \(c\pm d\). Swaps and sign flips
are free in this convention. Equal-magnitude components cost two
products and two adds. Each of the \(m/2-1\) nonfixed pairs
adds five products and 12 adds to two independent squares, with
one product and add saved at \(k=m/4\). This gives the quoted
center costs. The cyclic correction reads a conjugate partner.
Its actual memory traffic depends on the layout and fusion.

The following entries are cyclic cost minus negative cost per
field root, including both transform directions. They compare
the specified kernels with equal common subtransforms and scalar
weights. The quartic primary uses eight such channels.

| Cyclic schedule | Negative schedule | Products saved | Adds saved |
|---|---|---:|---:|
| Three first | Three first | 393,192 | 3,145,697 |
| Good–Thomas | Three first | −2,752,498 | 7 |
| Good–Thomas, first binary split | Good–Thomas, first binary split | −393,234 | 786,407 |

For the first two rows the middle diagonal costs \(6R-19\)
products and adds per direction in cyclic radix-three-first order
and \(9R-10\) in negative order. Count a free quarter turn when
the phase exponent is zero modulo \(m\) and a discounted eighth
turn at \(m/2\bmod m\). Cyclic Good–Thomas eliminates this entire
diagonal. For the last row the rotations in each binary branch pair
cost \(3H-8\) base-field products per direction on the cyclic path
and \(6H-6\) on the negative path. The latter also needs \(2H\) extra
adds per block and direction for the absorbed eighth turns. The
three binary blocks can spend a combined 1,966,074 extra products
before exhausting the saving at the center. A different scaled
binary kernel requires a fresh count on both sides.

## Checks

For \(v=5\) use the sign-specific pairs from both orders
\(3\cdot2^{20}\) and \(27\cdot2^{20}\). Reversing the field
selection supplies positive-character cyclic controls on the same
inputs. With \(n=12,24,48,96\), both cubic signs and
\(a=52n+1,53n-2\), the 16 distinct signed inputs and polynomial
choices were each checked four ways across the orders and signs
of the wrap. The two negative layouts agreed on all 256 negative
channels. Omitting the output sign change disagreed on every one.
There were also 256 cyclic channels. All 64 checks passed
four-root interpolation, comparison with direct weighted linear
convolution, diagonal parity and signed CRT, covering 11,520 lifted
coefficients. Each recovered integer \(Y\) passed
\(X^2Y\equiv D^2\bmod (X^4+tX^3+vX^2+1)\) for the signed body
\(D\). Top trit correction and carrying belong to the surrounding
quartic primary. Device throughput remains unmeasured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticnegpack.py
~~~

The final low-priority M4 run used 0.83 CPU seconds, 0.86 wall
seconds and 36,110,336 bytes peak RSS. The smaller field probes
and two development replays used another 1.52 CPU seconds.
