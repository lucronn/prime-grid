# How much can the prescribed signs change square-grid survival?

At a common 82.6875-bit cutoff, the two square classes differ by
at most **216 parts per million in log survival after height
normalization**, conditional on the field GRH below. Each differs
from the five-prime family by at most 186 ppm. The bounds hold for
every fixed candidate, including a list selected by earlier screens.
They concern the product of the [prescribed-sign probabilities](gfn_family_square.md),
with the higher coordinates randomized. Actual primality after
screening remains a separate calibration problem.

## Exact local comparison

Write \(N=2^{21}\), \(P=C^N+1=U^D+1\).

| Family | C | D | U |
| --- | --- | --- | --- |
| Square | \(A^2\), A even | \(2N\) | \(A\) |
| Twice a square | \(2A^2\) | \(2N\) | \(A\sqrt2\) |
| [Five-prime grid](gfn_discovery_parity_grid.md) | \(C\) | \(N\) | \(C\) |

For either square family an odd prime divisor r forces C to
have order \(2N\), so \(r\equiv1\bmod 8\). Two and C are
then squares mod r, giving \(4N\mid r-1\). Conversely at every
such prime the maps \(A\mapsto A\) and \(A\mapsto A\sqrt2\)
give exactly D roots of the respective polynomial. At two,
both outputs are odd on the stated domains. The two complete
residue-class counts therefore agree prime by prime.

Let \(\zeta\) be a primitive \(2D\)-th root and \(K=\mathbb Q(\zeta)\).
The twisted polynomial \(2^N X^{2N}+1\) has root
\(\alpha=\zeta/\sqrt2\). Since \(2\alpha^2=\zeta^2\) and
\(8\mid D\), the field of \(\alpha\) contains \(\sqrt2\),
hence \(\zeta\). Its degree D proves irreducibility. The ordinary
polynomial is cyclotomic. Reduced tests of the twist should start
at \(N=4\). At \(N=2\), \(4X^4+1=(2X^2+2X+1)(2X^2-2X+1)\).
The actual square grid has two large odd primes to exponent two
in C, ruling out any odd common power of its prime exponents.

## A field that counts exactly the compatible primes

For each candidate take \(F=K(\sqrt{U\zeta})\). An aligned odd
prime has valuation one in U and is unramified in K. Thus
\([F:K]=2\), and \(d=[F:\mathbb Q]=2D\). The relative
discriminant divides the order discriminant \((4U\zeta)\).
Every conjugate of U has the same absolute value. Since the
cyclotomic discriminant has absolute value \(D^D\) and \(C<2^{159}\),

\[
\log|\Delta_F|\le 2D\log D+D\log4+N\log C
 < J=2D\log D+D\log4+159N\log2.
\]

All prime factors of \(2C\) are below the sieve cutoff X.
For a rational prime \(r>X\), write \(m(r)\) for the number
of degree-one primes of F above r. Such a prime requires
\(r=1+2Dt\), which splits completely in K. At each component
\(\zeta^{(r-1)/2}=(-1)^t\). The two possible reductions of
\(\sqrt2\) have the same quadratic character since \(-1\)
is a square. The extension splits at all D components or none.
It splits precisely when

\[
  U^{(r-1)/2}=C^{Nt}=(-1)^t \pmod r.
\]

For the twist this includes \(2^{(r-1)/4}\). Consequently
\(m(r)/(r-1)\) is exactly \(1/t\) on a compatible prime and
zero otherwise. This equality uses only algebra. To interpret
it as a strike probability, write U in a cyclic generator of
the residue field. Its exponent must equal t modulo \(2t\).
After fixing its parity, one aligned input of exponent one
with a uniform remaining coordinate supplies the factor \(1/t\).
Independence across r is a further model assumption.

## Conditional bound for the deterministic product

Assume GRH for the Dedekind zeta function of each field F used.
For \(x\ge100\), \(u=\log x\), Grenié and Molteni give

\[
 |\psi_F(x)-x|\le\sqrt{x}\left[(u/(2\pi)+2)J+
                            (u^2/(8\pi)+2)d\right].
\]

The theorem applies to arbitrary number fields. Here \(\psi_F\)
counts prime-ideal powers with weight the log of the prime ideal's
norm. [Corollary 1.2, equation (1.5), page 3, arXiv:1312.4463v4](https://arxiv.org/pdf/1312.4463v4#page=3)

For \(\theta_1(x)=\sum_{r\le x}m(r)\log r\), the discarded
terms above each \(r^j\) with \(j\ge2\) have total weight
at most \(d\log r\), by summing residue degrees. There are at
most \(\sqrt x\) underlying primes and at most \(u/\log r\)
powers each. With \(L=\log X\) and \(x\ge X\), this gives

\[
 |\theta_1(x)-x|\le\sqrt x\,u(c+eu),\qquad
 c=(1/(2\pi)+2/L)J+d,\quad e=d(1/(8\pi)+2/L^2).
\]

Put \(Y=\sqrt P\), so \(Y>2^{256}\), and
\(S=\prod_{X<r\le Y}(1-m(r)/(r-1))\) over rational primes.
Partial summation against \(1/(x\log x)\) gives

\[
 \left|\log S-\log\frac{\log X}{\log Y}\right|
 \le \frac{c+eL+2(1+1/L)(c+e(L+2))}{\sqrt X}
 +\frac{c+256e\log2}{2^{128}}+\frac dX+
 \frac{d^2}{2(X-1-d)}.
\]

The first term includes the lower endpoint and the integral
bounded to infinity using \(1+1/u\le1+1/L\). The upper endpoint
\((c+e\log Y)/\sqrt Y\) decreases for \(Y\ge2^{256}\).
Replacing \(m(r)/r\) by \(m(r)/(r-1)\) costs at most \(d/X\)
by telescoping over integers. The logarithmic remainder is at
most \(d^2/(2(r-1-d)^2)\) per prime, summed by an integral.

The first physical cutoff is \(X=442688211600\cdot2^{44}\),
the next \(2X\). All errors below are in natural-log ppm.

| Cutoff in bits | Family | Directed intervals | Rational bound | Ceiling |
| --- | --- | ---: | ---: | ---: |
| 82.6875 | Either square class | 107.737124 | 107.756394 | 108 |
| 82.6875 | Five-prime | 77.642747 | 77.655079 | 78 |
| 83.6875 | Either square class | 76.229254 | 76.243005 | 77 |
| 83.6875 | Five-prime | 54.887087 | 54.895864 | 55 |

## Implication for the yield comparison

The central product is \(2\log_2 X/\log_2 P\). Obtaining
the [campaign rate](gfn_family_square_cost.md) also assumes
terminal thinning by \(e^\gamma/2\) and a conservative common
height. At fixed depth the largest sign and height ratio across
either grid is bounded by
\((333192839/332192806)\exp(216\cdot10^{-6})<1.00323\).
Under these hypotheses neither feature can account for a 1%
relative yield difference. A family-specific terminal rate or
failure of uniform higher coordinates could change that conclusion.
The conditional product bound supplies no measured campaign saving.

The [historical calibration](gfn_discovery_history.md) excludes
bases with perfect-power odd parts. Before that exclusion and any
sieving, its two windows have only 6,592 and 6,593 even square or
twice-square bases coprime to three. Giving each a full 27-bit
survivor rate at the lowest height in its window predicts fewer
than 0.266 reports combined. For a known reference rate, roughly
\((1.96+0.842)^2/0.01^2\) or 78,500 independent positives would
be needed to resolve 1% at two-sided 5% size and 80% power in
the rare-event normal approximation. A balanced comparison needs
roughly twice that number per arm.

## Reproduction

Run [gfn_family_square_sign.py](gfn_family_square_sign.py) with
Python 3.12 and python-flint 0.9.0, assertions enabled. The second
calculation uses rational bounds for \(\pi,\log2,\log X,\sqrt X\)
and bounds \(2(J+d)/u\) by \(2(J+d)/L\) after dividing the prime
ideal estimate by u. Direct enumeration of both field equations
for \(N=4,8,16,32\) and primes 7 through 1,024 checked 2,704
cases, including 88 compatible cases and 14 actual strikes.
The final low-priority M4 run used 0.26 CPU seconds, 0.27 elapsed
seconds and 30,621,696 peak resident bytes. Development and repeat
checks were additional. All numerical work ran locally on one CPU
thread with the public geometry and small fields.
