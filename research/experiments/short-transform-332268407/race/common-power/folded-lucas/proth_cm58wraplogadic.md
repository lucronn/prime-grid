# Exact pooled prime counts in 29 Dirichlet squarings

The [logarithmic comparison](proth_cm58wraplogtrace.md) has a finite
2-adic version. It recovers every prime indicator in the contiguous
list by 29 squarings modulo \(2^{56}\) and a seven-term sum. Any
subset count fits in 27 bits. In particular, one full calculation of
the vector would give the prime locations without an existence model
or a real-valued error estimate.

Each squaring uses **Dirichlet convolution with a cutoff on the
ordinary product**. This is the expensive step. On 30 small inputs
the [replay](proth_cm58wraplogadic.py) recovered all nine primes,
with 150.466 ms of median CPU time versus 0.031 ms for Proth testing.
Folding into the ordinary residue group before the squarings would
classify every slot at prize size as prime.

## The circuit

Set \(M=332192807,\ Q=2^M,\ H=26,\ X=1+3\cdot2^H Q\).
Take \(1\le n\le X\) coprime to six, and let \(A(n)=1\) on these
indices, zero elsewhere. Use
\[
 (f*g)(n)=\sum_{ij=n}f(i)g(j),\qquad 1\le n\le X .
\]
At each step discard all terms with \(ij>X\). Put \(A_0=A\)
and \(A_{e+1}=A_e*A_e\bmod2^{56}\).
For \(n=1+kQ,\ 0<k<3\cdot2^H,\ k=2\bmod3\), compute
\[
 P(n)=\sum_{e=23}^{29} w_e\,\frac{A_e(n)}{2^e}\pmod{2^{27}},
 \qquad
 w_e=\prod_{\substack{23\le j\le29\\j\ne e}}
               \frac{2^j}{2^j-2^e}.
\]
The weights in increasing order, reduced modulo \(2^{27}\), are
\[
 39845888,\ 86605824,\ 26559488,\ 59956672,\
 89336456,\ 27063462,\ 73285395 .
\]
Then **P is one for a prime and zero for a composite**. The
division can equally be done after summing the \(A_e(n)\) on any
requested subset. The entire list has \(2^{26}\) slots.

## Why interpolation extracts the log

For any n under consideration write \(p^a\parallel n\) for its
exact prime powers. The polynomial
\[
 D_n(z)=\prod_{p^a\parallel n}\binom{z+a-1}{a}
\]
at positive integers z counts ordered factorizations into z slots,
allowing ones. Thus \(A_e(n)=D_n(2^e)\bmod 2^{56}\).
This identity follows by distributing each prime exponent across
the slots. The factorization is used here to prove the result.

The coefficient of z in \(D_n(z)\) gives the Dirichlet logarithm
of A at n. Indeed \(D_n(z)\) is the n-th coefficient of
\(\exp_*(z\log_* A)\), a polynomial identity at the finite cutoff
because the series away from the identity is nilpotent. Explicitly,
for \(B_n(z)=D_n(z)/z\),
\[
 B_n(z)= z^{\omega(n)-1}
      \prod_{p^a\parallel n}\left(\frac1a
      \prod_{j=1}^{a-1}(1+z/j)\right).
\]
Hence \(B_n(0)=1/a\) on a prime power and zero otherwise.
The target n is 2 modulo 3, excluding even powers. For an odd
proper power \(n=x^d\), the odd geometric quotient shows
\(x=1\bmod Q\), which forces \(n\ge(Q+1)^3>X\).
Consequently \(B_n(0)\) is exactly the desired indicator.

At least one a is odd. For this exponent
\[
 \binom{2^e+a-1}{a}=\frac{2^e}{a}\binom{2^e+a-1}{a-1}
\]
is divisible by \(2^e\). Thus all the divisions in P are exact and
leave at least 27 usable bits. The weights are Lagrange interpolation
at zero and have odd denominators after cancelling powers of two.

## A bound on denominators for the actual exponent

For every integer d from 5 through \(2^{14}-1\) coprime to six,
the replay computed the least nonnegative
\(k=-2^{-M}\bmod d^{16}\). The minimum over all 5,460 bases was
61,367,734,208, attained at d equal to five. All k in the list
are smaller. Thus every prime below \(2^{14}\) occurs to exponent
at most 15. Larger primes have total multiplicity at most
\(A_*=\lfloor(M+28)/14\rfloor=23728059\) by the size of X.

In the coefficient of \(z^j\) in B each summand uses the
denominators a from every prime and \(j-\omega(n)+1\) further
denominators from their respective lists \(1,\ldots,a-1\).
Remove one odd a for the valuation bound. The remaining j choices
belong to the combined lists \(1,\ldots,a\). Small primes supply
valuations at most three. For large primes the number divisible by
\(2^\ell\) is at most
\(\sum_a\lfloor a/2^\ell\rfloor\le\lfloor A_*/2^\ell\rfloor\).
Consequently the eight largest valuations are bounded in order by
\[
       24,\ 23,\ 22,\ 22,\ 22,\ 21,\ 21,\ 21 .
\]
For \(j\ge7\) the valuation of the coefficient is therefore at
least \(-155-21(j-7)\).

Interpolation is exact through degree six. For \(j\ge7\) its
error on \(z^j\) is up to sign the product of the seven nodes times
the complete homogeneous symmetric polynomial of degree \(j-7\)
in those nodes. This follows from the interpolation remainder
or expansion of \(\prod_e(1-2^e t)^{-1}\).
The valuation is at least \(182+23(j-7)\) since
\(23+\cdots+29=182\). After allowing the denominator losses
the error has valuation at least \(27+2(j-7)\). This proves P.

## What ordinary residue folding loses

At depth b, \(0\le b\le H\), put \(D=3\cdot2^b Q\) and let
\(J=\sum_{u\in(\mathbf Z/D)^\times}[u]\).
The input up to X contains \(2^{H-b}\) complete periods and a
single extra identity. Its fold is
\([1]+2^{H-b}J\). Since \(J^2=\varphi(D)J\) and
\(\varphi(D)=2^{M+b}\), the square of J vanishes modulo \(2^{56}\).
Hence performing all the squarings after folding gives
\[
             [1]+2^{e+H-b}J \pmod{2^{56}} .
\]
The target has component 2 modulo 3 and so differs from the
identity. The normalized interpolated answer is \(2^{H-b}\)
at every target, exactly the number of possible slots. Each pair
of children ties. Integral powers \(n^{-s}\) give the same
conclusion by twisting each unit basis element by \(u^{-s}\)
modulo \(2^{56}\). This is well defined since \(2^{56}\mid D\),
and the weight of each target is one.

The original infinite real Euler log also has a convergence issue
over the 2-adics. Eligible prime powers have odd exponent a, so
\(p^{-as}/a\) is a unit for integral s. There are infinitely many
primes in each target progression by Dirichlet's theorem. The
unscaled terms fail to tend to zero. Multiplication by a fixed
nonzero scale does not give convergence. The finite circuit removes
this issue by retaining the size cutoff.

## Cost of truncating a dyadic power series

For the signed split from depth b to \(b+1\), retain the component
2 modulo 3 and 1 modulo 4. Write the dyadic coordinate as
\(\gamma^i\), with generator 5 modulo \(2^{M+b+1}\), and
\(N=2^{M+b-2}\). The generator has order \(2N\), since
\(v_2(5^{2^j}-1)=j+2\). Each child pair differs by
\(\gamma^N\). Thus the difference is a coefficient in
\[
       R=\mathbf Z_2[\gamma]/(\gamma^N+1),\qquad T=\gamma-1 .
\]
A generic power series in T needs exactly tN initial coefficients
to give this signed coefficient modulo \(2^t\) by truncation.
Indeed \(T^N=2\eta\) with \(\eta\) integral and constant term
minus one as a polynomial in T, by expanding \((1+T)^N=-1\).
Thus \(T^{tN}=0\bmod 2^t\), whereas
\[
 T^{tN-1}=2^{t-1}\eta^{t-1}T^{N-1}
 \equiv2^{t-1}\sum_{j=0}^{N-1}\gamma^j \pmod{2^t}.
\]
For the congruence use \(T^N=0\bmod2\) and the odd binomial
coefficients in row \(N-1\). The last term affects every output.
This is a worst-case statement for general integral series.

An obstruction already appears with individual atoms. Suppose
\(v_2(i-j)=d\). In \((1+T)^i-(1+T)^j\) the first coefficient
nonzero modulo \(2^t\) occurs at
\(2^{d+1-t}\) for \(1\le t\le d+1\). After removing a unit
and an odd factor in the exponent, use
\(v_2\binom{2^d}{k}=d-v_2(k)\) for \(1\le k\le2^d\).
At the first split, a target and a unit with exact valuation
\(v_2(n-1)=M-1\) in the same modulo-three component have
\(d=M-3\). Their moments agree modulo \(2^{27}\) through degree
\(2^{332192778}-1\) despite different signed contributions.
Even the [verified prime](proth_cm58wraplogtrace.md)
\(1+101\cdot2^{513}\) gives \(d=511\) against the target,
with first difference at \(2^{485}\) for this precision.
These bounds concern initial coefficients. They allow other
ways to use a structured expression for the entire series.

## Measurements

* At reduced \((M,H)=(5,2),(7,3),(9,4),(11,1)\) the literal
  size-cutoff vectors matched Proth and FLINT on all 30 labels
  and all 56 counts across levels. For the tiny examples all
  prime exponents are below 16 by the size of the inputs.
* At \((5,2)\) all 87 ordinary residue squarings matched the
  recurrence \(c\mapsto 2c+\varphi(D)c^2\) for \([1]+cJ\).
  The actual-exponent recurrence gave the all-prime answer at
  all 27 depths.
* For a synthetic factorization with exponents 1 and \(2^{24}\)
  every normalized sample was nonzero modulo \(2^{27}\), while
  the interpolated answer was zero. Five large multiplicity
  patterns passed. These check the algebra and need only exponent
  data. For \(\binom{2^e+2^d-1}{2^d}\) halve both powers while
  \(d\ge2,\ \min(2e,e+d)\ge27\). The removed odd factors
  \((1+2^e/j)\) multiply to one at this precision because the
  odd inverses sum to zero modulo \(2^d\). Direct binomials
  independently checked 48 cases.
* The signed quotient calculation passed at 35 sizes and
  precisions. For 39 pairs of precision and reduced exponent,
  actual prime atoms inside and outside the residue class
  first differed at exactly the predicted degree.

The replay took 0.6462 internal CPU seconds, 1.59 seconds elapsed
and 61,702,144 peak resident bytes on one low-priority CPU thread.
The prize-size truncated vectors have yet to be computed.
Even the first dense vector has more than \(2^M\) entries.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogadic.py
~~~
