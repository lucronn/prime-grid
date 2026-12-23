# Faber expansion of the paired midpoint queries

The [first two queries](grid_parallel_pelldiskmidfirst.md) each have
a Faber expansion with more than **\(2^{166096400}\)** nonzero
multipliers. Contracting that sum by the reciprocal-series identity
recovers the original weighted sum of marks. The individual section
inputs have the same obstruction.

A constant-coefficient linear recurrence generating the full prefix
through either requested input needs order **above \(2^{332192830}\)**.
This bound covers the series before taking a sparse section. It leaves
open the cost of a selected coefficient or a recurrence acting directly
on a section. The [replay](grid_parallel_pelldiskmidfaber.py) checks
the identities at reduced sizes.

## Which Laurent coefficient gives the answer?

Work over the binary field with even \(q\ge4,\ B=2^q,\ K=B/8\).
Use the [midpoint notation](grid_parallel_pelldiskmid.md#the-decoder-input)
\[
 t=\Delta(z)=z\psi(z)^8,\quad \Psi(\Delta(z))=\psi(z),\quad
 f(t)=\sum_{a\ge0}t^{4^a},\quad A=f\Psi,\quad
 G(t)=t f(t)^8,\quad J(z)=1/\Delta(z).
\]
For \(j\ge1,\ \epsilon=\pm1,\ E=4j+\epsilon\), the bare section and
the normalized contribution are
\[
 \begin{aligned}
 [z]J^{BE}G(\Delta)&=[t^{KE}]A(t),\\
 [z]J^{BE}G(\Delta)(\Delta/z)^{\epsilon B}
   &=[t^{KE}]A(t)\Psi(t)^{\epsilon B},\\
 V_j&=\sum_{\epsilon=\pm1}[z^{1+\epsilon B}]J^{4jB}G(\Delta).
 \end{aligned}                                                     \tag{1}
\]
Indeed \(z\Delta'/\Delta=1\), so changing variables in a constant
term preserves it. Replace \(1/z\) by \(\Psi^8/t\) and divide all
exponents by eight. This gives the first two identities. Aligning both
normalized extractions at \(K(4j+1)\) gives the ordinary input
\(A(\Psi^B+t^{2K}\Psi^{-B})\).

The replay at \(q=4,6,8,\ j=1,\ldots,8\) found that the two bare
inputs XOR to the wrong value for 11 of 24 queries. At \(q=4,j=2\)
the bare XOR is zero and \(V_2=1\).

## What the Faber trace computes

For each sign put
\[
 P(X)=\sum_{0\le h\le E/8}[t^h]\Psi(t)^{\epsilon}X^{E-8h}.
\]
Then the normalized answer is \([z]R\) for
\(R=G(\Delta)P(J)^B\). The omitted nonpositive powers of J cannot
affect this coefficient since G starts at degree nine. For the bare
case take simply \(P(X)=X^E\). For the pair add the two P polynomials
before taking the power B.

All powers of J occurring in R are odd. The term \(J^{-1}\) cannot
occur, since \(Be=8\cdot4^a\) is impossible for e odd and q even.
Thus through degree one in z it suffices to keep only the polynomial
part in J. Let \(F_m(J)=z^{-m}+O(z)\) be the monic Faber polynomial.
It is uniquely determined by triangular elimination. Its coefficient
at \(J^e\) equals \([z^m]\Delta^e\) for \(1\le e\le m\), by extracting
the constant term against \(\Delta^e\). With \(c_n=[z^n]J\),
\[
 [z]F_m(J)=c_m,\qquad
 [z]R=\sum_{m>0}([z^{-m}]R)c_m .                                  \tag{2}
\]
For the first identity, the constant term of \(J F_m(J)\) vanishes
by changing variables to t. Its two contributions are the desired
coefficient and \(c_m\).

These identities also fit the weight-zero Hecke trace. For odd m,n,
\[
 [z^n]F_m(J)=\sum_{d\mid\gcd(m,n)} c_{mn/d^2}.
\]
Indeed the classical modular invariant minus 744 reduces to J since
the weight-four Eisenstein series reduces to one. In the unnormalized
trace over \(ab=m,\ 0\le r<b\), the substitution
\(z\mapsto e^{2\pi i r/b}z^{a/b}\) selects indices divisible by b.
The surviving multiplier b reduces to one. The trace is invariant
because these substitutions represent all index-m sublattices, and
it has just one pole at the cusp with principal part \(z^{-m}\).
Subtracting its Faber polynomial gives a holomorphic modular function
vanishing there, hence zero. Setting \(n=1\) gives (2). The replay
checked all 4,096 odd pairs up to 127 by direct series expansion.

## Why the large convolution comes back to the same marks

The leading term of P is \(X^E\), with \(E=4j+1\) for the paired sum.
For \(0<N<B\) we have
\[
 [z^{-(BE-N)}]R=[z^N]G(\Delta).
\]
Take \(N=17u^2\) with odd \(0<u<3\cdot2^{q/2-4}\) and \(17\nmid u\).
All N are below B since \(17\cdot3^2<16^2\), and their
[positive representation parities](grid_parallel_pelldisklog.md#compressing-the-marks)
equal one. Among every three consecutive odd integers at most one is
divisible by 17, with none in the first triple. At the target exponent
this gives more than \(2^{q/2-4}\) distinct nonzero multipliers in (2).
This counts the formal weights before using the values of the \(c_m\).

Applying the trace directly at \(n=B+1\) in the last line of (1)
also retains these weights. For both requested j, \(4jB\) is not a
power of two. The first \(8\cdot4^a\) above \(4jB\) exceeds it by
at least \(4B\), so the omitted positive powers of \(\Delta\) do not
reach coefficient \(B+1\). Each \(m=4jB-17u^2\) above yields the
distinct index \((B+1)m\) from \(d=1\). Terms with \(d>1\) have
indices at most \((B+1)4jB/9\), too small to cancel any of these.
The other coefficient in (1) is already in the principal part.

To evaluate the whole convolution symbolically, use \(x=z^8\),
\(D=KE,\ g(x)=\psi(x)\sum_{v>0}x^{v^2}\), and write
\[
 R=z^{1-BE}Q(x),\qquad Q(x)=g(x)U(x^K),\qquad
 U(z)=z^E P(J(z)).
\]
Here U has only even exponents. Also \(c_{8m-1}=[x^m]\psi^{-1}\),
and every other positive c vanishes. Hence the sum in (2) is
\[
 [x^D]Q(x)(\psi(x)^{-1}+1).
\]
The first product term vanishes because a positive square cannot equal
\(K(E-h)\) for even h. Its valuation would be \(q-3\), odd. This
leaves \([x^D]Q\), exactly the coefficient we started with. Explicitly
U is \(\psi^{-8E}\) in the bare case. For a normalized sign it agrees
with \(\psi^{-32j}\) through degree E by (1). Thus the summands read
the same positive circle parities with the
[original probe weights](grid_parallel_pelldiskmidprobe.md#how-an-isolated-mark-locates-itself).
All 96 bare and normalized sign comparisons agreed across the reduced
queries, including comparison against direct circle counts for the
normalized outputs.

## Finite limits on constant-coefficient recurrences

A recurrence of order d generating a prefix of length N from its
first d terms yields \(P/Q\) agreeing modulo \(t^N\), with
\(\deg P,\deg Q\le d,\ Q(0)=1\). Here P and Q denote reduced
numerator and denominator. Write \(\theta=t\,d/dt\).
The logarithmic derivative of this rational approximation is
\(L=\theta(PQ)/(PQ)\) in characteristic two. If the series has
order one and \(N\ge2\), its logarithmic derivative agrees with L
through precision \(t^{N-1}\). For units the precision is \(t^N\).

The [Lambert identity](grid_parallel_pelldisklambert.md#the-first-sections-of-the-disk)
gives \(W=\theta\Psi/\Psi=f+f^2,\ W^2+W=t\).
Indeed \(\theta\log\psi\) counts odd divisors modulo two, selecting
positive indices whose odd part is square. The odd portion gives
\(\Delta\), and changing variables preserves the logarithmic derivative.
Consequently
\[
 Y=\theta A/A=t/f+W=(1+f)^3,\qquad Y(Y+1)^3=t^3
\]
since \(f^4+f=t\). Multiplication by any unit with only even powers
preserves Y. This covers the normalized signs and the aligned sum.

Substitute L for Y. Clearing denominators in \(L(L+1)^3+t^3\)
gives a nonzero polynomial of degree at most \(8d+3\).
Indeed L is bounded at infinity and \(t^3\) has a pole there.
Its order at zero is at least \(N-1\), yielding \(N\le8d+4\).
Similarly the equation for W gives \(N\le4d+1\) for \(\Psi\).

For \(1/\psi(z)\), the equation is \(L^2+L=z(Q/P)^8\) to
precision N. Multiplication by \(P^8Q^2\) gives degree at most
\(10d+1\). An exact rational identity is impossible. At any root of P
the right side has a pole of order at least eight, while a logarithmic
derivative has at most a simple pole. If P is constant the pole at
infinity gives the contradiction. Thus \(N\le10d+1\).

For either first-query index \(j=134201400,134135864\), the shortest
bare input ends at \(K(4j-1)\). The reciprocal needed for the leading
Faber multiplier reaches index \(K(4j-1)-1\) or higher, from the
initial mark \(N=9\). Even the weaker \(10d+1\) bound gives
\(d>2^{332192830}\).

The replay computed prefix orders by Berlekamp–Massey and checked the
annihilating polynomials by multiplication. The aligned column uses
\(q=6\).

| Prefix length | \(1/\psi\) | \(\Psi\) | A | Aligned |
|---:|---:|---:|---:|---:|
| 256 | 128 | 131 | 133 | 128 |
| 1,024 | 513 | 513 | 513 | 512 |
| 4,096 | 2,050 | 2,048 | 2,047 | 2,049 |
| 16,384 | 8,193 | 8,192 | 8,192 | 8,192 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidfaber.py
~~~
