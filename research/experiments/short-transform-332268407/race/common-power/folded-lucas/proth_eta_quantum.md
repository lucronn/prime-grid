# What one ideal Jacobi Fourier sample can recover

One ideal Fourier frequency from a normalized Jacobi state determines
the squarefree part \(R\) in \(n=R s^2\), using a gcd and exact divisions.
This can isolate the square-factor contribution to the
[52-bit construction](proth_eta.md). For squarefree candidates in that
family, including composites, the Fourier transform fixes the state
with phase **+1**. Testing that phase gives no prime selection among
them. [Classical simulation](proth_eta_quantum.py) ·
[Quantum squarefree decomposition by Li, Peng, Du and Suter](https://arxiv.org/abs/1108.5848)

## One sample after state preparation

For odd \(n>1\), grant preparation of
\[
 \frac1{\sqrt{\varphi(n)}}\sum_{x\bmod n}\left(\frac{x}{n}\right)|x\rangle
\]
and an exact positive-sign additive quantum Fourier transform modulo
\(n\). Given the measured frequency \(k\), set \(d=n/\gcd(n,k)\).
Consider each prime power \(p^e\) dividing \(n\) exactly.
The CRT factorization rescales its frequency by a unit, preserving
the divisibility statements below.

* If \(e\) is odd, the local symbol is the Legendre character repeated
  modulo \(p^e\). Summing over all lifts leaves frequencies divisible
  by \(p^{e-1}\) and the zero frequency vanishes by character balance.
  Thus \(p\) occurs exactly once in \(d\).
* If \(e\) is even, the local symbol is the indicator of the units.
  Its unnormalized Fourier coefficients are \(\varphi(p^e)\) at zero,
  \(-p^{e-1}\) at nonzero multiples of \(p^{e-1}\), and zero elsewhere.
  Thus \(p\) occurs once in \(d\) with probability \(1/p\) and is
  absent otherwise.

Consequently \(d\) is squarefree and contains every odd-multiplicity
prime. Start with \(A=n,\ R=1\). At step \(i=1,2,\ldots\) while
\(d>1\), divide \(A\) by \(d\) and put \(c=\gcd(A,d)\).
The factor \(d/c\) contains precisely the primes of the sample
with original multiplicity \(i\). Multiply \(R\) by \(d/c\) for
odd \(i\) and replace \(d\) by \(c\). Every possible ideal outcome
gives the same \(R\). The one-sample statement assumes successful
state preparation and an exact transform. The checks below are CPU
simulations.

For the candidate family the raw bit is one exactly when \(R\)
is a prime \(p\) and \(p\) has even valuation in \(s\), by the
representation count. On squarefree inputs \(R=n\), so the remaining
predicate is the original primality question. The normalized Gauss sum
of the primitive quadratic character at odd squarefree \(n\) gives
phase 1 for \(n=1\bmod4\) and \(i\) for \(n=3\bmod4\).
All candidates are \(17\bmod24\). Even a controlled transform over
a superposition of their squarefree labels introduces no relative phase.

## Why pooling the trial survivors does not produce repeated factors

The sieved labels \(n_t=1+2^m(2+3t)\) have no prime factors below
\(2^{28}\). A prime shared by two different survivors would divide
\(3\cdot2^m(t-u)\), impossible since \(0<|t-u|<2^{26}\).
The product of any set of squarefree survivors therefore remains
squarefree and still equals 1 modulo 4.

## Checks

The replay tested the gcd procedure on all 29,305 possible divisors
for the odd inputs below 50,000 and three additional high-power
examples. It separately compared the predicted frequency distributions
with 503 numerical transforms. The maximum absolute probability error
was below \(2.0\cdot10^{-14}\). It verified the Gauss phase on all
403 squarefree inputs and zero overlap on 100 inputs with a repeated
factor. Among the squarefree inputs at 17 modulo 24, **23 primes and
16 composites** had the same phase. The replay used about 0.14 CPU
seconds on the Mac.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_eta_quantum.py
~~~
