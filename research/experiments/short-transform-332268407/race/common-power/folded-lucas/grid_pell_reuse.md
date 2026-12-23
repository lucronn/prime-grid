# Do partial power tests identify which candidates to finish?

On the [sextic grid](grid_pell_six.md), a fixed-base ranking using eight
64-bit checkpoint words and 16 Jacobi symbols found **50 primes in
882 held-out choices**, compared with 56.64 expected at random.
[Replay](grid_pell_reuse.py)

Two calculations on the wider progression give separate limits.

* For base five, even with the gcds and signs of every offset by one
  through the twentieth square, the prime probability in any resulting
  class of screened positions is at most **0.0331%**. The low words
  through the 27th square are identical across positions.
* With a fresh hidden random base, granting the low 64 bits at **all
  3,020 states** through 3,019 squarings plus both Jacobi symbols of the
  offsets by one gives at most **1.001×** improvement in prime probability
  for any selection based on those observations. This includes rare
  patterns. A free deeper screen reduces the possible improvement to
  less than \(2^{-100}\) in relative terms.

The [saved Mersenne archive](grid_reuse_inventory.md) has masked
endpoints inconsistent with primality on all 1,259 unverified
whole-parent cases. The [PrimeGrid inventory](grid_external_reuse.md)
found smaller completed levels. The same-modulus tests below use
recomputed checkpoints. The random-base bound extends the earlier
[twelve-state calculation](proth_cm58prefix.md) to many more steps
on this family.

## Fixed base five

Use the wide progression with
\[
 a=7700000,\quad s=55365436-a,\quad T=2^{a+25},\quad
 u=10^9 2^a+1+10i,\quad b=2^s u,\quad 0\le i<T,
\]
\[
 N=1-44b^2+21296b^6 .
\]
All labels have 100,000,001 digits. Use either \(B=2^{20}\) or
\(B=2^{128}\) and sample uniformly among positions surviving all
primes through B. The deeper screen is an analytic allowance. The
much shorter fixed list in the original test has different parameters.

For \(0\le j\le27\) we have \(5^{2^j}<N\). Through \(j=20\) let
\(X_j=5^{2^j}\) and observe any of
\(\gcd(X_j\pm1,N)\) and the Jacobi symbols \((X_j\pm1\mid N)\).
Let Q be the odd part of \(5^{2^{21}}-1\). The odd parts of all
these operands divide Q. Since \(N=1\bmod8\), reciprocity shows
that \(i\bmod Q\) determines all observations.

Even conditioning on an entire residue modulo Q gives a long line.
Since \(\log_2 Q<4870000\), each class contains over
\(2^{2830024}\) consecutive parameters after substitution. At any
prime dividing Q the divisibility of N is constant. If that prime
divides N it is a proper divisor as \(Q<N\). At primes outside Q
the root counts of N are unchanged.

Apply the [wide Selberg bound](grid_pell_six.md#how-much-could-a-deeper-sieve-help)
to each remaining class at \(B=2^{128}\), with \(z_0=2^{1340000}\)
and \(Z=z_0 B^{511}\). The smaller screen can only add composites.
The change in the small-prime product cancels between the Selberg
denominator and survivor count as before. The omitted large primes
dividing Q cost at most
\[
 J=\prod_{p\mid Q,\ p>B}(1-1/p)^{-6}
 \le\exp(6\cdot4870000/(128(B-1))).
\]
Both the Selberg rounding term and small-prime Bonferroni error
remain below \(2^{-1000}\) before division by the survivor fraction.
The resulting upper bound is
\[
 \frac{97e^{3/B}J(1+2^{-500})}
 {0.31559\log z_0-1}<0.000330918 .
\]
It holds for each residue class and therefore for every mixture,
including arbitrary ranking by those signs and gcds with uniform
sampling within a tie. At least 2,095 independent draws are needed
for 50% using the unrounded bound.

## A fresh hidden base

Choose a uniform unit \(A\bmod N\) subject to \((A\mid N)=-1\).
Such units exist since \(N=3\bmod5\) is nonsquare.
Let \(Y_j=[A^{2^j}]_N\) be the least residue, \(0\le j\le3019\).
The observer sees just the vector of low 64-bit words and the
Jacobi symbols of \(Y_j\pm1\) at N. This allows arbitrary joint
statistics, adaptive early stopping and equality checks on observed
words. The theorem concerns one fresh base per sample. Public fixed
bases, the remaining bits or additional arithmetic on the index
need separate arguments.

The signs are determined by 3,021 basic symbols, those at \(A-1\)
and \(Y_j+1\), since \(Y_{j+1}-1=(Y_j-1)(Y_j+1)\bmod N\).
At a prime N they are all nonzero. Indeed A has order divisible
by \(2^{2s+2}\), by its symbol and the exact power of two in \(N-1\).
There are \(2^D\) possible nonzero basic transcripts with
\(D=64\cdot3020+3021=196301\).

### Most positions have large prime components

Write \(Q_m=2^m\). Except for a fraction below \(2^{-102}\) of
screened positions, N has both a prime divisor \(p>Q_{600000}\)
and a prime divisor \(r>Q_{65536}\) of odd multiplicity. They can
coincide. Here is a counting proof.

For distinct primes \(\ell>B\) with product d up to \(2^{7200000}\),
the conditional probability they all divide N is at most
\(2\prod_{\ell\mid d}\rho(\ell)/\ell\), where \(\rho\) is the
sextic root count. Indeed use the same small-prime Bonferroni
argument through the even order 510 in this progression. There
are \(\rho(d)=\prod\rho(\ell)\) classes for the imposed divisibility,
with relative rounding error before division by the small-prime
density at most \(512(6B)^{511}d/T<2^{-1000}\). The density is
above \(e^{-35}\) and the two truncation tails are below \(2^{-900}\).

For \(m=600000\) or 65536 give each prime in \((B,Q_m]\) weight
\(w_\ell=\log\ell/\log Q_m\). The ideal convolution from the
[deep sieve](grid_pell_six.md#bounding-even-the-free-128-bit-screen)
gives
\[
 \sum_\ell \rho(\ell)w_\ell/\ell
 \le\frac{(m+22)\log2+1}{m\log2}
       \frac{R+2E_{22}}{R-2E_{22}}<1.003 .
\]
Here \(\rho(\ell)\log\ell=\Lambda_L(\ell)\) above B and the same
argument uses \(Y=2^{22}Q_m\). If the product of the distinct
dividing primes in the interval reaches \(2^h\), the sum over
ordered k-tuples of distinct such primes of their product of
weights is at least \((h/m-k+1)^k\), since each weight is at
most one. Its expectation is at most twice the k-th power of
the preceding display for \(mk\le7200000\).
The replay checks the resulting probability is below \(2^{-105}\)
for both \((m,h,k)=(600000,330000000,12)\) and
\((65536,7000000,64)\).

If every prime divisor is at most \(Q_{600000}\) and the first
threshold is missed, \(\prod_{p^e\parallel N}p^{\lfloor e/2\rfloor}\)
exceeds \(2^{1000000}\), since \(N>2^{332000000}\).
Multiplying its factors until crossing \(2^{300000}\) gives a
divisor d at most \(2^{900000}\) with \(d^2\mid N\). Roots above B
are simple since the sextic has discriminant supported on 2 and 11.
By lifting, at most \(6^{\omega(d)}\le\tau_6(d)\) classes occur.
The unconditional union bound is at most
\[
 2^{-150000}\zeta(3/2)^6+2^{1800000}/T .
\]
For the rounding term use \(6^{\omega(d)}\le d\). Conditioning
costs less than \(2^{52}\).

For the second threshold write \(N=dv^2\) with squarefree d.
Each d occurs at most once. In fact
\[
 \left|\sqrt d\,v/u^3-\sqrt{21296}\,2^{3s}\right|<2^{-s}
\]
by subtracting squares. The function \(N/u^6\) strictly increases
in u. If two positions shared d, their distinct rationals \(v/u^3\)
would differ by at least \(2^{-6(a+31)}\), since \(u<2^{a+31}\).
This exceeds \(2^{1-s}\). Thus the positions with \(d<2^{7000000}\)
are negligible even after conditioning. Otherwise absence of the
required r implies the second large-product event above.

### Uniform words and signs at the large components

Condition on the local Legendre signs of A at all primes. Under
these signs \(A=cx^2\) for a fixed unit c and a uniform unit x,
with independent local coordinates by CRT.

Take \(p^e\parallel N\) with \(p>Q_{600000}\).
Fix the other components and write \(N=Mp^e\). Then
\(Y_j=r_j+Mz_j\) with fixed \(0\le r_j<M\) and \(0\le z_j<p^e\).
A specified low word restricts \(z_j\) to a progression of step
\(2^{64}\). Its normalized constant Fourier coefficient differs
from \(2^{-64}\) by at most \(p^{-e}\), and the sum of absolute
coefficients is below \(2+\log(p^e)<2^{28}\) by the geometric sum
bound. Each nonzero frequency tuple gives, after removing common
powers of p, an additive phase with polynomial
\[
 F(x)=\sum_{j=0}^{3019} f_j x^{2^{j+1}}
\]
of degree at most \(2^{3020}\) and at least one coefficient a
unit. This follows by solving for \(z_j\bmod p^e\), absorbing
constant phases and the unit \(M^{-1}\).

If e is odd, include the local Legendre symbols for the basic signs.
Expanding their indicators \((1\pm\chi)/2\) has total absolute
coefficient sum one. Every nonempty product uses a squarefree
polynomial of degree at most \(2^{3021}\), since \(cx^2-1\) and
\((cx^2)^{2^j}+1\) are pairwise coprime and each has simple roots.
The exceptional zero set has at most \(2^{3021}\) elements modulo p.
For additive conductor p the mixed Weil bound for a nonconstant
phase of degree below p, or the quadratic character bound for a
nonempty product alone, gives absolute normalized mean at most
\(2^{3025}/\sqrt p\) including omission of zero and the exceptional
set. For higher conductor \(p^t\), summing over the last digit
\(x+p^{t-1}v\) kills every term except at roots of \(F'\bmod p\).
There are fewer than \(2^{3020}\) such roots. The character
values are constant during this digit sum.

Thus when e is odd, conditional on no other component supplying a
zero, any particular nonzero transcript has probability
\(2^{-D}(1\pm\eta)\), with \(\eta<2^{-16000}\). After removing the
constant term the relative error is bounded by
\(2^{D+28\cdot3020+3025}/\sqrt p\) plus the negligible constant-term
rounding. The local zero exception is included in that allowance.
This also proves the estimate at every prime label.

For even e, impose the words and avoid local zeros in exactly the
same estimate with the signs omitted. Every nonzero local Jacobi
contribution there is positive. At the separate odd-multiplicity r
use just the character estimate, costing at most
\(2^{3021+3025}/\sqrt r\) in relative error. Fix all components
outside these two, sum over r, and for each choice apply the
uniform word estimate at p. The combined relative error stays
below \(2^{-16000}\).

### True zeros and the posterior bound

A local zero at \(\ell\) requires \(A^{2^{3020}}=1\bmod\ell\).
Its probability given any local sign is at most
\(2\gcd(2^{3020},\ell-1)/(\ell-1)\). The contribution above
\(Q_{600000}\) is below \(2^{-1000}\) since N has fewer than
\(2^{29}\) distinct prime divisors. Below this cutoff use the
single-prime conditional bound. With \(B=2^b\) the total is at most
\[
 \delta_b=24(2b+2)2^{-b}+2^{-1000}.
\]
Indeed write \(\ell-1=2^j k\) with k odd. Summing the majorant
\(2^{-j}/k^2\) over all integers \(k\ge 2^{b-j}\) costs at most
\(2/B\) for each \(1\le j\le b\), and the remaining j contribute
at most \(2/B\) together.

Each nonzero transcript therefore has population probability at
least \(2^{-D}(1-\eta)(1-\delta_b-2^{-102})\) by conditioning on
no zeros outside the chosen large components. At primes it has
probability at most \(2^{-D}(1+\eta)\). The ratio bounds the
posterior prime probability divided by the prior. At b=20 it is
below 1.001 and at b=128 below \(1+2^{-100}\). A true zero has
zero prime probability. Taking arbitrary mixtures of observations
preserves the upper bound.

## Fixed-base holdout

Use \(u=100001+10i,\ 0\le i<8192\), screen through 1,024, and
collect 512 low-word bits and 16 signs at iterations 8 through 15.
Fit the linear score on \(s=16,20\) by summing each feature times
the prime indicator centered within its exponent. Freeze the score
and take the highest tenth in each new block before looking up
primality. All prime decisions used FLINT and every positive was
checked against the necessary base-five Euler congruence.

| s | Survivors | Primes | Picks | Hits | Uniform expectation | Reference SD |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 4,423 | 282 | 442 | 27 | 28.18 | 4.87 |
| 28 | 4,407 | 285 | 440 | 23 | 28.45 | 4.90 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_reuse.py
~~~

