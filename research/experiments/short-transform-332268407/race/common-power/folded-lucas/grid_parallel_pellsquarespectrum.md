# Can short Fourier smoothing replace the positive square?

A bounded, nonnegative trigonometric approximation of the
[positive square input](grid_parallel_pellpositivesquare.md) with degree
at most \(2^{83043398}\) fails at **every prime** in the target range
under the peak and mask conditions below. This statement concerns
one queried coefficient at a time in the symmetric square. It allows free removal of all
operands below \(2^{80}\) and of all multiples of primes through
\(2^{35}\). The proof uses only the positive contribution of one
short interval. Signed cancellation, a separate square-root cutoff
on one operand and methods directly computing the minimum require
a separate analysis.

The [numerical replay](grid_parallel_pellsquarespectrum.py) tested
a normalized Fejér kernel with input positions reduced modulo
\(2^{15}\), a hard screen through 13 and first available operand 17.
For a kernel of order h the weight at x was
\[
 \left(\frac{\sin(\pi h z)}{h\sin(\pi z)}\right)^2,\qquad
 z=(x-17)/2^{15}
\]
with value one at the center. Every integer counted in the second
column below had an individual pair weight above \(1/16\) in the
normalized square. Even one such pair is enough to lose the prime
with the original threshold.

| Order | Prime losses certified by this pair test among 2,028 |
|---:|---:|
| 4 | 2,028 |
| 8 | 2,028 |
| 16 | 2,024 |
| 32 | 1,323 |
| 64 | 295 |
| 128 | 13 |

## A lower bound on close inverse partners

Put \(B=332192835,\ X=2^B,\ L=2^{249149427}\),
\(x_0=2^{80}+13\) and \(I=[x_0,x_0+L)\). FLINT verifies that
\(x_0\) is prime. For **every odd N** there are more than
\(2^{166105946}\) ordered pairs \(x,y\in I\) satisfying
\[
 xy=N\bmod X,\qquad
 p\nmid xy\quad\text{for every prime }p\le 2^{35}.
\]
In particular this interval lies inside the input support, even after
the \(2^{34}\) cutoff on the screened grid.

### Counting before the sieve

Take positive odd d and e. Count the pairs with \(d\mid x,\ e\mid y\)
in I subject to the displayed congruence. Put
\(e_X(t)=\exp(2\pi i t/X)\) and
\[
 K(j,k)=\sum_{a\bmod X,\ a\ {\rm odd}}e_X(ja+ka^{-1}).
\]
Expanding the two interval indicators in additive Fourier series gives
the count as the sum of products of their normalized coefficients at
j and k times \(K(j,kN)\). The zero pair contributes
\((L/d+O(1))(L/e+O(1))/(2X)\), with each cardinality error at most 1.

At other frequencies put \(v=\min(v_2(j),v_2(k))\), taking \(v_2(0)=\infty\).
Then \(|K(j,kN)|\le8\sqrt X\,2^{v/2}\).
To see this, factor out \(2^v\) and lower the modulus to \(2^n\)
with \(n=B-v\), gaining \(2^v\) repetitions. For \(n\ge2\), set
\(a=z+2^{\lceil n/2\rceil}t\). The inverse is linear in t modulo
\(2^n\). Summing over t vanishes unless the reduced frequencies
\(j',k'\) satisfy
\[
 j'z^2=k'N\bmod 2^{\lfloor n/2\rfloor}.
\]
At least one reduced frequency is odd. A solution requires both odd,
and a unit has at most four square roots at this modulus. The possible
extra lift for odd n gives at most eight choices for z. The case n=1
satisfies the bound directly.

For the progression of multiples of d inside I, a nonzero normalized
Fourier coefficient at j has absolute value at most
\(1/(2\operatorname{dist}(dj,X\mathbb Z))\) by the geometric sum.
The sum of these bounds on nonzero multiples of \(2^v\) is at most
\((1+\ln X)2^{-v}\), since d is odd and permutes these residues.
The zero coefficient is at most 1. Thus the sum of absolute products
when both frequencies are divisible by \(2^v\), excluding the zero
pair, is at most \(3(1+\ln X)^2 2^{-v}\).
Sum the bounds over v using \(\sum_{v\ge0}2^{-v/2}<4\). Including
endpoint errors, the count differs from \(L^2/(2Xde)\) by less than
\[
 96(1+\ln X)^2\sqrt X + 2 < 2^{64}\sqrt X .
\]

### Removing the small primes

Use the events \(p\mid x\) and \(p\mid y\) for odd primes up to
\(Y=2^{35}\). Parity is enforced by the congruence. The lower
Bonferroni sum through order 255 uses fewer than \(2^{9181}\) terms
because there are fewer than \(2^{36}\) events. Their combined error
is below \(2^{166105663}\). In the main terms the independent model
has event probabilities \(1/p\) with sum at most \(2\ln Y<50\).
Its exact avoidance probability is at least \(Y^{-2}\), by using
all integers from 2 through Y in the product. Its first omitted term
is at most \(50^{256}/256!<2^{-200}\). The truncated main contribution
is greater than
\[
 \frac{L^2}{2X}\,2^{-71}=2^{166105947}.
\]
Subtracting the error proves the stated pair count.

## Why smoothing loses the prime

Use real nonnegative input weights, normalized by the exact value
at \(x_0\), and allow the hard interval and divisor masks just
described. On retained positions in I suppose the approximate weight
is \(P(x/X)\), where P is a trigonometric polynomial of degree
\(H\le2^{83043398}\), of absolute value at most 2 on the real circle,
and \(P(x_0/X)\ge1/2\). The allowed weights outside I need only be
nonnegative. This treats x as the ordinary integer representative,
before arranging the powers of three.

For \(H>0\), multiplying by \(z^H,\ z=e^{2\pi i t}\) gives an ordinary
polynomial of degree at most \(2H\) bounded by 2 on the unit circle.
The maximum modulus principle applied inside and to its reversal
outside gives a bound \(2(1+1/(2H))^{2H}\le2e\) on the disk of
radius \(1/(2H)\) around each point of the circle. Cauchy's estimate
and the derivative of \(z^{-H}\) imply \(|P'(t)|<100H\).
The constant case is immediate. Since \(HL/X\le2^{-10}\), the
weight is greater than \(1/4\) on every retained point in I.

Each counted pair contributes over \(1/16\) to the normalized coefficient.
The true threshold after normalization is
\(2^{-K(H_N-2c(x_0))}\), where \(H_N\ge2B-4\) is the product cutoff,
\(c\) is the two-bit code and \(K=2^{24}\). This is below \(1/16\).
The approximation therefore reports a composite at every address,
even if only one coefficient is requested. This rules out this
particular low-frequency positive replacement.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellsquarespectrum.py
~~~
