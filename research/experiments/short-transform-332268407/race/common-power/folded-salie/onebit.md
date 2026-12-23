# How much information is in a coarse interference reading?

Even a single threshold bit of the [phase signal](proof.md) can encode
a factor. The result below allows one percent of the frequencies to have
arbitrarily wrong readings. It uses a **different threshold** from the
high-precision prime screen. It applies to a fixed odd modulus with
exactly two distinct prime divisors. It does not require those divisors
to occur with exponent one.

## A hidden pair of frequencies

Let \(n=p^a q^b\ge1024\) with distinct odd primes \(p,q\).
Write \(x,-x\) for the two nontrivial square roots of 1. Then
\(D(t)=2\cos(2\pi tx/n)\). Suppose a fixed function gives an estimate of
\(D(t)\) within \(1/4\) at 99% or more of all \(t\bmod n\).
We only ask whether its absolute value is at least \(\sqrt{31}/4\).
Encode yes as \(g(t)=1\) and no as \(g(t)=-1\). The desired peak is
\(h=2x\bmod n\), which is a unit.

Put \(y_t=\cos(2\pi ht/n)=D(t)^2/2-1\) and \(c=\sqrt{31}/16\).
Because \(((\sqrt{31}\pm1)/4)^2/2-1=\pm c\), the bit agrees with
the sign of \(y_t\) whenever \(|y_t|>c\) and the reading is accurate.
Thus \(\operatorname{Re}\widehat g(h)=n^{-1}\sum_t g(t)y_t\) is bounded
below by the average of \(|y_t|\) with the sign reversed on
\(|y_t|\le c\), less \(2/100\) for the exceptional readings.
The angles run over the whole grid. The integrand has variation
\(4+8c<8\), so summing the oscillations over the \(n\) grid intervals
bounds the error in the average by \(8/n\). Integration gives
\[
 \operatorname{Re}\widehat g(h)
 \ge\frac2\pi(2\sqrt{1-c^2}-1)-\frac8n-0.02
 =\frac7{4\pi}-\frac8n-0.02>0.52922.
\]
An ideal uniform superposition with phase \(g(t)\), followed by a
Fourier transform, therefore returns \(h\) or \(-h\) with probability
**above 56%**. The two powers are equal since \(g\) is real. For either
returned value \(k\), \(\gcd(k-2,n)\) gives a proper factor.

The [two-register circuit](circuit.md) puts sums into amplitudes.
Applying a threshold to each sum would require a further operation.
This analysis grants such a bit as an input.

## A classical decoder using random frequencies

The same bit can be decoded by sampling pairs of uniform arguments
with a chosen difference. For \(L=1,2,4,\ldots\), \(W=4L\), take
\(t\) uniform modulo \(n\) and \(a,b\) independently uniform on
\(0,\ldots,L-1\). Define
\[
 H_L(j)=\mathbb E\left[g(t)g(t+a-b)
                 \cos(2\pi j(a-b)/W)\right].
\]
Fourier expansion and the equality of the powers at opposite frequencies give
\[
 H_L(j)=\sum_{k=0}^{n-1}|\widehat g(k)|^2
  \left|\frac1L\sum_{a=0}^{L-1}
    \exp(2\pi i a(k/n-j/W))\right|^2.
\]
Every term is nonnegative. Summing over \(0\le j<W\) selects \(a=b\)
and gives 4. At the nearest grid point to \(h/n\), the frequency
difference is at most \(1/(8L)\). The geometric series factor there
is at least \((\sin(\pi/8)/(\pi/8))^2\), using the decreasing sinc
on this interval. Hence the nearest bin has \(H_L(j)>0.265\).

Estimate each inspected bin to error \(0.05\) and keep those at or above
\(0.20\). This keeps the nearest bin and retains at most 26 since each
has true weight at least \(0.15\). Begin with all four bins, then double
the width and try only \(2j-1,2j,2j+1\) modulo the new width for each
retained \(j\). These include the nearest bin on the finer grid. At
\(W\ge2n\), rounding \(nj/W\) at the nearest bin recovers the peak
modulo \(n\). Test all returned integers by gcd.

For \(B\) bits, use \(B\) levels, capping the retained list at 26
or reporting failure on overflow. There are at most
\(M=4+78(B-1)\) estimates. Use fresh independent triples per level,
sharing them across its bins. For failure probability at most \(\eta\),
Hoeffding's inequality on \([-1,1]\) and a union bound permit
\[
 \left\lceil 2\log(2M/\eta)/0.049^2\right\rceil
\]
triples per level, with \(0.001\) additional error allowed for evaluating
cosines. Thus \(O(B\log(B/\eta))\) bit queries suffice. The sampler
needs the ability to request correlated pairs of arguments. Independent
observations at externally chosen locations would require separate analysis.

## Scope and checks

This gives a reduction to a coarse numerical evaluator, including one
with errors on a small fraction of frequencies for each such modulus.
It leaves open a direct compositeness test that avoids numerical readings
or an aggregate calculation returning less information about each input.

For 2,623, 3,775, 5,887 and 12,031, the [simulation](onebit.py) supplied
the signal using known roots and independently checked all 22,144 unit
readings by a Salié transform. It moved each reading toward the wrong
decision by \(1/4\) and flipped the strongest correct bits at another
1% of the grid rounded down. The paired Fourier probabilities were
57.69% to 57.78%. Using just those bit tables and the moduli, the
classical decoder recovered 43, 25, 841 and 53 respectively.
These are tests of the decoding step. [Record](onebit.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B onebit.py
