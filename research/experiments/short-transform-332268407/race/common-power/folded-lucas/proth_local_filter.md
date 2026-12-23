# A power sum that vanishes at every composite in the list

A single finite difference takes the value **zero modulo every composite
input and minus one modulo every prime input**. Its product with a
weighted sum of reciprocals gives the same low 123 bits after rounding
as the [Wilson and Bernoulli formulas](proth_wilson_signal.md). There
is also an unweighted version for which five short windows determine
the first four power sums and the count of primes.

The shorter construction below still uses \(2^{166\,096\,419}\)
nonzero base positions. This exceeds the [collision product](proth_multiple.md)
budget by an exponential factor. The cancellation argument removes the
need to find individual divisors or to evaluate a complete sum over the
product modulus. Fast extraction of the rounded bits remains open.
[Replay](proth_local_filter.py)

## Complete sums and the local cancellation

Use the [screened list](paired_band.md) with
\(n_v=1+Bv,\ B=a2^m,\ a=5^{24},\ m=332\,192\,752\).
Let \(P=\prod_v n_v\) and let \(E=BL\) for an odd common multiple
\(L\) of the selected \(v\)'s. One choice is the [archived common
exponent](../pool.json) with one extra factor of two. Its bit length
is 333,705,335. The inputs are pairwise coprime since their prime
divisors exceed the largest multiplier difference.

For \(S_j(P)=\sum_{x=0}^{P-1}x^j\) and \(j>0\), an odd prime power
\(q^e\parallel P\) gives
\[
 S_j(P)\equiv
 \begin{cases}
 -P/q & q-1\mid j,\\
 0 & \text{otherwise}
 \end{cases}\pmod {q^e}.
\]
For \(e=1\) this follows by summing a geometric progression over a
generator. For \(e\ge2\), group each residue \(u\bmod q^{e-1}\)
with the lifts \(u+hq^{e-1}\). The linear term vanishes modulo \(q^e\)
since \(\sum_{h=0}^{q-1}h\) is divisible by \(q\). Higher powers
vanish separately, leaving \(q S_j(q^{e-1})\) for one complete block.
There are \(P/q^e\) such blocks.

If \(q\mid n_v\) is a proper prime divisor, then \(2^m\nmid q-1\).
Otherwise the cofactor would also be 1 modulo \(2^m\), forcing
\(n_v\ge(1+2^m)^2\), outside the [Proth range](proth_unit.md).
Therefore \(q-1\mid E\) implies \(q-1\mid E/2\) for all composite
inputs. A prime input divides \(P\) once, and its predecessor divides
\(E\) but fails to divide \(E/2\). CRT now gives
\[
 S_{E/2}(P)-S_E(P)\equiv
               \sum_{n_v\ {\rm prime}} P/n_v\pmod P.           \tag{1}
\]

## Replace a complete period by a finite difference

For even \(t\) with \(\sqrt E\le t<\min_v n_v\), set
\[
 A(E,t)=\sum_{j=0}^t(-1)^j\binom tj j^E
       =t!\left\{\begin{matrix}E\\t\end{matrix}\right\}.
\]
The braces denote a Stirling number of the second kind. The equality
counts surjections by inclusion-exclusion. At a prime input every
nonzero base in this sum has power one, so the sum is \(-1\).

Consider \(q^e\parallel n_v\) for a composite input.

* If \(q\le t\), the factorial supplies \(q\). For \(e\ge2\) there
  is another prime factor by the [proper-power exclusion](proth_unit.md).
  All prime factors are at least 5. Hence
  \(t^2\ge E\ge5q^e-1\ge e^2q^2\) because
  \(5^{e-1}-1/25\ge e^2\). So \(t!\) supplies at least \(e\) copies.
* If \(q>t\), then \(e=1\). Write \(n_v=qr\) and \(h=L/v\).
  For every integer \(x\), Fermat's theorem gives
  \[
       x^E=x^{h(qr-1)}\equiv x^{h(r-1)}\pmod q,\qquad
       0<h(r-1)< E/q<t.
  \]
  The \(t\)-th difference of that lower-degree polynomial is zero.

Thus \(-A(E,t)\) is an idempotent modulo \(P\) selecting just the
prime inputs. In particular the right side of (1) is congruent to
\(-A(E,t)\sum_v P/n_v\). The dyadic choice
\(t=2^{166\,852\,668}\) suffices for the archived common exponent.

## One shorter list of base powers

The same proof works at an individual exponent \(E_v=Bv\).
Take a single width \(t=2^{166\,096\,419}\), since
\(B(6\cdot2^{27}-5)<2^{332\,192\,838}\).
For small positive integer weights \(c_v\), form the sparse polynomial
\[
 G(Y)=\sum_v c_v(P/n_v)Y^v .
\]
Then
\[
 \frac1P\sum_{j=0}^t(-1)^j\binom tj G(j^B)
               =\sum_v c_v\,\frac{A(E_v,t)}{n_v}.            \tag{2}
\]
Each base uses one common \(B\)-th power. This saves a factor
\(2^{756\,249}\) in the number of bases compared with the single
common exponent above. The polynomial evaluations have their own cost.
A direct implementation storing one dense residue modulo the full
product still needs about 325 decimal TB.

## Recovering the bits

Use either \(A_v=A(E,t)\) for every input or \(A_v=A(E_v,t)\) as
in (2). Put \(Z=\sum_v c_v A_v/n_v\). The integer
\[
                 J=Z+\sum_{n_v\ {\rm prime}}\frac{c_v}{n_v}
\]
exists by the local congruences. For the [123-bit code](proth_wilson_signal.md)
there are fewer than \(2^{23}\) weights, each below \(2^{123}\).
Thus \(0\le J-Z<2^{146-m}\). Nearest-integer rounding recovers \(J\)
even with absolute error \(1/4\). Since every \(A_v\) is divisible
by \(2^{123}\) and \(n_v\equiv1\bmod 2^{123}\),
\[
                   J\equiv\sum_{n_v\ {\rm prime}}c_v
                         \pmod{2^{123}}.
\]
This takes the first 124 fractional bits of \(Z/2^{123}\). The
code returns the count and, for up to four primes, their positions.

With **all weights one**, use the same rounding and set
\(M_j=\sum_{n_v\ {\rm prime}}v^j\), including the count \(M_0\).
The factorial supplies far more than \(5m\) factors of two. Expand the
reciprocals as a geometric series to get
\[
               J\equiv\sum_{j=0}^4(-a)^j2^{jm} M_j
                                \pmod{2^{5m}}.
\]
Take \(b_j=23+30j\), so \(M_j<2^{b_j}\). To read \(M_j\), round
\(Z/2^{jm}\) to the nearest integer, reduce modulo \(2^{b_j}\)
and multiply by \((-a)^{-j}\) in that ring. The earlier terms affect
the rounding by less than \(4\cdot2^{23+4\cdot86-m}\) since \(a<2^{56}\),
and later terms are zero modulo \(2^{b_j}\). This uses
\(b_j+1\) fractional bits of \(Z/2^{jm+b_j}\), totaling 420 bits
for \(j=0,\ldots,4\). Given at most four primes, Newton identities
recover the polynomial with roots \(v\).

## Where the real rounding enters

The 2-adic value of \(Z\) itself is zero through \(t-1\) low bits.
For these widths even the valuation of each \(A_v\) is fixed.
Indeed the Stirling recurrence gives
\[
 \sum_{d\ge0}\left\{\begin{matrix}d+t\\t\end{matrix}\right\}X^d
  =\prod_{j=1}^t(1-jX)^{-1}
  \equiv (1-X^{t/2})^{-1}\pmod2 .
\]
The last step uses that \(t\) is a power of two. As the exponents
are multiples of \(t/2\), the Stirling factors are odd and
\(\nu_2(A_v)=\nu_2(t!)=t-1\).
The small **real** correction \(J-Z\) carries all the displayed
low bits of \(J\). Reducing the original rational modulo powers of
two before rounding loses that information.

## Checks

The program compared 384 direct prime-power sums with their local
formula and 648 finite differences with an independent Stirling
recurrence and its parity prediction. It checked eight small batches
containing zero through four primes. Five batches included the full
sum (1). In the batch with inputs 449 and \(833=7^2\cdot17\), both
differences removed the repeated factor. In the batch with 17 and
\(209=11\cdot19\), the factor 19 exceeded the width 16 and was
removed by the lower-degree argument.

For direct rounding on these small inputs the code uses one bit per
position. To test the full 123-bit decoder despite their small size,
take an even representative of \(A\bmod P\) and iterate
\(y\mapsto-y^2(3+2y)\) seven times. Both zero and minus one double
their modular precision because the new value plus one is
\((y+1)^2(1-2y)\). Replace each denominator by \(n_v^{128}\) and use
the weight \(c_v n_v^{128}\bmod2^{123}\). The resulting denominator
is large enough for the same real rounding bound and the changed
weight cancels it modulo \(2^{123}\). Both direct formulas and the
lifted decoder agreed with independent FLINT and base-three tests.

Two more unweighted runs recovered \((2,14,170)\) for the primes
at multipliers 1 and 13 with \(m=8\), and
\((2,20,218,2540,30962)\) for 7 and 13 with \(m=20\).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_local_filter.py
