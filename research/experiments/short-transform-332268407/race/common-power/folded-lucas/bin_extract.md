# Recovering a root from selective bin predictions

Suppose a [bin predictor](bin_signal.md) on a prime \(p>2^{200}\)
answers at least 1% of uniform root draws, with at least 95% precision
on its answers. A clean quantum value query then recovers a root of
**any** supplied square with probability above **0.008986%** for
\(K=256\) or \(65536\). Independent repetitions give at least 50%
success within 7,714 queries. The accepted inputs may concentrate near
a zero of a cosine and the mistakes may be adversarial.

The result assumes a predictor meeting these rates, a coherent
implementation with its scratch space erased, and a Fourier transform
over the entire prime field. At prize size the index alone needs
332,192,839 logical qubits. Computing the [full root](bin_signal.md)
to supply the predictions already incurs the long exponentiation.

## Keep the answer register

Let the target be \(z=s^2\ne0\bmod p\). Start uniformly over \(u\)
and record the predicted bin of \(zu^2\) or a distinct abstention.
Erase the arithmetic workspace and Fourier transform the index.
Zero targets have the immediate root zero.

For analysis use \(t=su\), which is uniform. Let \(G(t)\) be the unit
basis vector of the predicted bin on \(t^2\), or the zero vector for
abstention. This describes the answered branches. Let
\[
 H(t)=e_{B(t)}-\mathbf 1/K,\qquad
 B(t)=\lfloor 2K\|t/p\|\rfloor
\]
where the double bars denote distance to an integer. With the inner
product averaged over \(t\), coverage \(c\) and precision \(\rho\),
\[
 \|G\|_2^2=c,\quad \|H\|_2^2=1-1/K,\quad
 \langle G,H\rangle=c(\rho-1/K).
\]
The subtraction makes every wrong bin contribute exactly \(-1/K\).
It also suppresses the uninformative zero frequency.

Use normalized Fourier coefficients and let \(P\) retain
\(1\le |h|\le L=2^{96}\) in centered representatives. Each coordinate
of \(H\) is a two-arc indicator minus \(1/K\). Its mean has magnitude
at most \(2/p\), and its nonzero coefficients have magnitude at most
\(1/|h|\) by the interval geometric sum. Therefore
\[
 \|(1-P)H\|_2^2\le4K/p^2+2K/L<2^{-78}.
\]
By Parseval and Cauchy–Schwarz the answered probability at frequencies
\(\lambda=hs\bmod p\) in this band is
\[
 \|PG\|_2^2\ge
 \frac{\big(c(\rho-1/K)-2^{-39}\big)_+^2}{1-1/K}.
\]
For a randomized classical predictor, fix the coins throughout each
coherent query and draw fresh coins between trials. Average the bound
by convexity in the overlap, which is the joint correct probability
minus the answer probability divided by \(K\).

For the measured frequency compute the canonical integer
\(w=\lambda^2 z^{-1}\bmod p\). Inside the band it is the ordinary
square \(h^2\), since \(L^2<p\). If \(w=d^2>0\), return
\(\lambda/d\bmod p\) after checking its square. This [frequency
decoder](readout_root.md) needs one integer square root and no
search over harmonics.

## A sign with an answer flag

Alternatively, use phase \(+1\) for the lower half of predicted bins
and \(-1\) for the upper half, retaining only an answered flag.
Compare the resulting signed amplitude function to
\(\operatorname{sgn}\cos(2\pi t/p)\). The overlap is at least
\(c(2\rho-1)\). This reference has norm one, mean of magnitude
\(1/p\) and nonzero Fourier coefficients bounded by \(1/|h|\).
The same whole-band argument gives success above **0.008099%**.
Using the sign avoids a loss in overlap on answers near the cosine zeros.

## Small controls

The [direct Fourier simulation](bin_extract.py) used \(p=3967\),
answering on the 20 square labels with centered roots nearest \(p/4\).
One answer was deliberately moved to the opposite half. It checked
both \(37^2\) and \(941^2\), all 3,967 frequencies, the total answer
mass \(40/3967\), the exact successful frequency set, and every
returned root. At 256 and 65,536 bins the measured success probabilities
with the answer register were 0.18896% and 0.03138%. The sign version
gave 0.03547% in both cases. The simulation uses
\(L=\lfloor\sqrt{p-1}\rfloor\) for these small inputs. Separate rational
checks certify the large-prime bounds. The run took 0.086 seconds.

    rtk proxy nice -n 19 uv run --offline --no-project --python 3.12 python -B bin_extract.py
