# Recovering integral points by a small polynomial in each residue class

For the [quadratic interval](proth_diffusion_fareyreadout.md), the
[affine method](proth_diffusion_fareymahler.md) uses \(2^{110\,730\,958}\)
classes. Degree 128 reduces the sufficient count to
**\(2^{83\,528\,614}\)**. The count still grows exponentially.
On the reduced inputs, even degree two cost much more time than
a direct base-three proof. [Implementation](proth_diffusion_fareyjet.py)
and [independent checks](proth_diffusion_fareyjet_check.py).

## The common branch

Put \(r=166\,096\,402,\ M=2r+3,\ D=4^r,\ s_i=3073+6i\)
for \(0\le i<2^{26}\) and
\[
 k_i=29Ds_i^2=5D+2^M h_i,\qquad n_i=8k_i+1.
\]
In \(x^2+8a^2=n_i\) take \(a>0\) and the unique sign
\(x=1+4z\). Then
\[
 F(a,z)=a^2+2z^2+z=k_i.
\]
Each verified point contributes \(2^{17}+(h_i\bmod 2^{17})\)
by XOR to the packed interval answer. The top bit represents
the raw divisor parity. A final candidate still needs a Proth
proof and independent replay.

Write \(B=r+32,\ A=2^B\). Since \(s_i\le402\,656\,251\)
we have \(A^2-A-\max k_i\ge2^M\). All points obey
\(a<A,\ |z|<A\), since \(2z^2+z\ge z^2\) on integers.

Fix \(a_0\bmod2^L\). Over the dyadic integers form the power series
\[
 F(a_0+U,Z(U,W))=5D+W.
\]
There is a unique constant term by lifting the single root modulo
two with odd derivative \(4z+1\). Each further coefficient follows
from the preceding ones by division by that same unit at the
constant term. The series converges when \(U=2^L u,\ W=2^M w\).
Every desired point in this class uses this branch with \(w=h_i\).

## A sufficient short-vector condition

Let \(H(a,z)\) be an integer polynomial of total degree at most
\(d\), with \(N=(d+1)(d+2)/2\) coefficients. In
\(H(a_0+U,Z(U,W))\) require the coefficient at \(U^iW^j\)
to be divisible by \(2^{(P-iL-jM)_+}\). Only finitely many
constraints matter. These linear congruences give an integer
lattice of index at most \(2^{\sum_{i,j\ge0}(P-iL-jM)_+}\).
After substitution the entire series is divisible by \(2^P\)
coefficient by coefficient.

Multiply the coordinate at \(a^i z^j\) by \(A^{i+j}\), and call
the resulting 1-norm \(\|H\|_A\). The scaling adds
\(H_0=Bd(d+1)(d+2)/3\) to the base-two log determinant. The LLL
bound at parameters \(3/4,1/2\), followed by Cauchy–Schwarz,
gives a nonzero vector of 1-norm at most
\(\sqrt N\,2^{(N-1)/4}\det^{1/N}\).
Sort the weights \(iL+jM\) for all nonnegative \(i,j\),
counting ties, as \(w_1,w_2,\ldots\). Taking \(P=w_N\) maximizes
\(NP-\sum(P-iL-jM)_+\) at \(\sum_{h=1}^N w_h\).
Therefore the sufficient criterion is
\[
 \sum_{h=1}^N w_h >
       H_0+N\left((N-1)/4+\tfrac12\log_2 N\right).
\]
It gives \(\|H\|_A<2^P\), so \(H\) vanishes over the integers
at every point of interest by size and divisibility. The replay
checks each returned vector's actual norm and congruences.

## Removing a whole circle as a factor

If \(H=(F-k_i)Q\), division by the monic polynomial in \(a\)
gives integral \(Q\). Under the scaled substitution the removed
factor is \(2^M(w-h_i)\). The coefficientwise dyadic valuation
is additive, since reduction modulo two gives a power series
ring over a field, an integral domain. Thus the substituted \(Q\)
is divisible by \(2^{P-M}\). Separately the reverse triangle
inequality, taking \(2z^2 Q\) as the largest term, gives
\[
 \|H\|_A\ge (A^2-A-k_i)\|Q\|_A\ge2^M\|Q\|_A .
\]
Consequently \(Q\) still vanishes at every desired point, including
the removed circle. If \(P-M\le0\) this factorization would force
a nonzero integral polynomial to have norm below one. Repeat until
the factor is absent.

For each label reduce the surviving polynomial modulo
\(a^2=k_i-z-2z^2\) to \(C(z)+aE(z)\). The eliminant
\[
 C(z)^2-(k_i-z-2z^2)E(z)^2
\]
has degree at most \(2d\) and is nonzero because the quadratic
has distinct roots and the remainder is nonzero. Find its integer
roots, recover the positive \(a\) by an exact square test, and
verify the class and equation. When all \(N\) independent rows
are short the class is empty, since the evaluation vector contains
a one. Two quadratic relations with nonzero resultant can also
recover candidate coordinates across all labels at once.
For tests below the sufficient threshold the code refines a class
if it finds no short row, eventually checking its only possible
coordinate directly.

## Size of the search

These are the smallest integer widths satisfying the criterion
at the degrees shown. The margin is the excess of the left side
in bits of log determinant. The calculation uses small integers
for the weights and ball arithmetic for the logarithm.

| Degree | Dimension | \(L\) | \(P\) | Margin |
|---:|---:|---:|---:|---:|
| 1 | 3 | 110,730,958 | 221,461,916 | 2.12 |
| 2 | 6 | 99,657,869 | 398,631,476 | 9.75 |
| 3 | 10 | 96,889,596 | 581,337,576 | 5.89 |
| 6 | 28 | 91,132,573 | 1,087,710,994 | 59.70 |
| 12 | 91 | 87,606,436 | 2,084,321,527 | 165.40 |
| 32 | 561 | 84,898,340 | 5,414,784,358 | 6,972.51 |
| 64 | 2,145 | 83,996,764 | 10,732,614,547 | 33,818.90 |
| 128 | 8,385 | 83,528,614 | 21,363,084,752 | 471,084.65 |

With fixed multiplier range let \(M\) grow, \(L/M\to\alpha>0\)
and \(d\to\infty,\ d=o(M)\). The grid count through normalized
weight \(t\) is \(t^2/(2(L/M))+O(t+1)\), by summing floors.
Thus the sum of the first \(N\) weights is
\(M(\sqrt{L/M}\,d^3/3+O(d^2))\).
The height cost is \(Md^3/6+O(Md^2+d^3)\) and the LLL penalty
is \(O(d^4+d^2\log d)\). Every fixed \(\alpha>1/4\) eventually
suffices. For instance \(d=\lfloor\sqrt M\rfloor\) and
\(L=\lceil M(1/4+M^{-1/4})\rceil\) suffice asymptotically.
The series, lattice and univariate integer root computations
per class are polynomial in the bit parameter at these dimensions.
The total bound is \(2^{(1/4+o(1))M}\) with a fixed label range.

For \(L\le M/4\) assign each monomial \(a^i z^j\) the distinct
weight index \((2i+(j\bmod2),\lfloor j/2\rfloor)\).
Its weight is at most \(M(i+j)/2\), so the sum of the smallest
\(N\) weights is at most the height cost. This closes the route
of increasing degree to pass the same criterion with fewer bits.
Other criteria or direct computations of the parity may behave
differently.

## Verification and cost

All seven complete reduced batches used \(s_i=1+6i\). Recovered
points agreed with direct square enumeration. Their individual
parities agreed with independently factored divisor counts. The
second row used 564 refinements. The last column times the direct
Proth congruence for the entire batch, taking the median of five
runs with \(\lfloor10000/\mathrm{labels}\rfloor\) repetitions
per run on prepared inputs. FLINT confirmed the flags separately.

| \(r\) | Labels | \(d\) | \(L\) | Points | Packed | Lattice s | Scan s | Proth µs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 2 | 9 | 2 | 178 | 0.058143 | 0.000076 | 0.7630 |
| 5 | 3 | 2 | 9 | 7 | 131684 | 0.201043 | 0.000240 | 1.3627 |
| 5 | 1 | 3 | 7 | 2 | 0 | 0.079684 | 0.000026 | 0.4192 |
| 8 | 2 | 2 | 11 | 2 | 0 | 0.343306 | 0.000845 | 1.1334 |
| 9 | 1 | 2 | 9 | 2 | 0 | 0.073582 | 0.000204 | 0.6105 |
| 10 | 1 | 2 | 10 | 0 | 0 | 0.154043 | 0.000422 | 0.5570 |
| 12 | 1 | 2 | 11 | 1 | 131075 | 0.337736 | 0.002067 | 1.5427 |

Cornacchia's algorithm supplied one known occupied class for each
of four primes of 142, 214, 347 and 659 bits. All twelve single-class
tests at degrees two through four recovered the expected points
without refinements. Four forced double-factor cases exercised
the stripping step. At prize size only the thresholds were evaluated.

A separate heap merge and 64-digit decimal evaluation checked the
positive margin and its negative predecessor for each degree.
Direct bit lifting checked 2,880 monomial evaluations at positive
and negative arguments. A further independent floor-sum review
confirmed the eight thresholds and checked 120 random lifts and
120 polynomial operations. The 16-label batch of the affine
experiment took 29.552 µs for the direct Proth tests.

Final low-priority single-thread M4 runs used 1.7778 internal
CPU seconds for the lattice tests, 2.12 elapsed and 37,781,504
peak resident bytes. The check script used 0.3367 internal CPU
seconds, 0.43 elapsed and 29,179,904 peak resident bytes. The
separate review used 0.02094 CPU seconds. Pilots were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjet.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjet_check.py
~~~
