# How short can a formula for the common multiplier be?

The [multinomial search](grid_radial_multinomial.md) requires an
integer that vanishes modulo every screened composite and is a unit
modulo every prime in its band. The first band alone gives two
constraints on shortcuts that retain this property.

* For a nonzero integer fixed before the random step and multiplier,
  a sufficiently accurate filter requires more than
  \(2^{332192342}\) bits. This lower bound allows an arbitrary
  choice of integer. The first actual multinomial has more than
  \(2^{332192808}\) bits by a direct size estimate.
* Even allowing the integer to be computed from k by a fixed program
  of additions, subtractions and multiplications requires at least
  **221,461,055 gates** in the model below. The coefficients may
  depend on the certified step q. The argument also applies if the
  gates are evaluated modulo the label throughout.

The [numerical replay](grid_radial_multinomial_bounds.py) checks
the bounds and 2,142 small circuit reductions. A shortcut computing
only a rounded aggregate, an algorithm branching on k or an algorithm
using other modular reductions requires a different analysis.

## Frequent composites with one very large prime

Use the [sampling rule](grid_radial_common_density.md) and write
\(N=332192810,\ s=110731752,\ Q=2^s,\ X=2^N,\ H=2^{44}X\).
Consider just \(a=1,\ n=1+2qk\), which always lies in the first band.
Put \(K=\lceil X/(2q)\rceil,\ R=255K\), and
\[
 y_0=1+2q(K-1),\quad y_1=1+2q(256K-1),\qquad
 M=2^{10000000},\quad v=\log H .
\]
As before, the draw starts uniform on the R integers from K,
then excludes multiples of q.

For all but a set of q of probability below \(2^{-1000}\), and
simultaneously for every odd \(1\le m\le M\), we have
\[
 \Pr(n=mp\text{ for a prime }p\mid q)
              > \frac{2(1-2^{-30})}{m v}.                         \tag{1}
\]
In fact \(p\in(y_0/m,y_1/m]\) must be \(m^{-1}\bmod 2q\).
Take the [maximal character estimate](grid_circle_vaughan.md)
at scale H with fixed twist modulo 2. The [previous calculation](grid_radial_common_density.md#prime-probability-for-one-scale)
also bounds the maximum over reduced classes because the character
coefficients have modulus one and the triangle inequality precedes
averaging. With
\[
 E(q)=\max_{(c,2q)=1}\sup_{y\le3H}
 \frac{|(q-1)\theta(y;2q,c)-\theta(y;2,1)|}{H},
\]
the two previous error terms bound the expectation by
\[
 2^{452+36+12+30+6\cdot28+2-\lfloor(N+44)/24\rfloor}
       +2^{36+28-0.65(N+44)}<2^{-10003000}.
\]
Thus \(E(q)<2^{-10001000}\) except with the stated probability.
The total error of both endpoints divided by \((y_1-y_0)/m\)
is less than \(2H m 2^{-10001000}/(255X)<2^{-950}\).
For \(\theta(y;2,1)\) sum the two reduced classes modulo 4.
The explicit estimate with denominator \(160\log y\) for each
class gives relative loss at most
\((257/255)4/(160(N-10000000-1)\log2)\).
Divide by \(vR(q-1)\) and use \(y_1-y_0=2qR\).
Excluding multiples of q costs at most \(1/q+1/R<2^{-10001000}\).
These errors together give (1).
[Bennett, Martin, O'Bryant and Rechnitzer](https://arxiv.org/pdf/1802.00085#page=4)

For \(m=1\) the lower probability exceeds \(2^{-27}\).
Now take \(1<m\le M\) with no factor through \(2^{40}\).
Every \(mp\) in (1) survives trial division through this larger
cutoff. Since \(p>\sqrt H\) the events are disjoint. Also a given
p determines m for a fixed q, since \(mp=1\bmod q\) and \(m<q\).
A proper splitting into factors both equal to one modulo q is
impossible because one side is a nontrivial divisor of m.
Thus the [discriminant screen](grid_radial_common.md) retains them.

Write each integer through M as the product of its part on primes
through \(2^{40}\) and the remaining part. Extending the first
reciprocal sum to all such smooth integers gives
\[
 \log M\le \sum_{j\le M}\frac1j
 \le \prod_{p\le 2^{40}}(1-1/p)^{-1}
            \left(1+\sum_{m>1\ {\rm retained}}\frac1m\right).
\]
The explicit Mertens bound makes the product less than 49.395.
Using the unrounded bound gives reciprocal sum above 140,327
and conditional probability above **0.00121886** for these
composites. [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## A program allowed to depend on k

Fix a good q. Allow constants of at most \(N+100\) bits independent
of k. A fixed program uses k, those constants and binary gates
\(+,-,\times\) to compute an integer polynomial \(F(k)\).
On the prime and composite cases above it should be nonzero
modulo prime n and zero modulo composite n. Charge errors as a
probability over the full k draw, ignoring all other inputs.
Suppose the total error is at most \(2^{-27}\).

Specialize k to \(-1/(2q)\). Carry the rational value as an unreduced
numerator and denominator, using ordinary cross multiplication for
addition and subtraction. Each denominator is a power of \(2q\).
If the current maximum logarithmic height of a component is h, a
gate raises it to at most \(2h+1\). After g gates the output numerator
has absolute value below \(2^{(N+101)2^g}\). For any prime
\(p\mid1+2qk\), reduction at p commutes with the specialization
since k has exactly that residue and the denominator is a unit.

A zero numerator fails on all prime cases. A nonzero numerator must
contain the distinct large primes p from at least
\[
 (0.00121886-2^{-27})(1-2^{-1000})\,255\cdot 2^{N-s-2}
\]
successful composite draws, since \(K>2^{N-s-2}\). Every p exceeds
\(2^{N-10000000}\). Comparing logarithms gives
\[
 2^g >
 2^{N-s}\,(0.00121886-2^{-27})(1-2^{-1000})
     \frac{255}{4}\frac{N-10000000}{N+101}
 >2^{N-s-4}.
\]
Thus \(g\ge N-s-3=221461055\). This holds for every good q.
A randomized program chosen independently of k at fixed q is
subject to the same lower bound on its worst-case gate budget,
by averaging over its independent choices. The small replay also
checks the universal-zero case and 11 zero residues arising from
nonzero specialized numerators.

## A common integer independent of the grid

For the actual cutoff 65,536 choose \(m=65\,537\), a prime. This
case survives the screen and its lower probability from (1)
exceeds \(1.32534\cdot10^{-13}\). A nonzero integer fixed before q
and k with failure probability at most \(2^{-49}\) on this position
must include p for a probability mass at least
\(1.32534\cdot10^{-13}-2^{-49}-2^{-1000}\). For fixed p at most
two possible q divide \(65537p-1\), and then k is unique. The mass
per p is at most \(2^{453}/X\) by the sampling rule. Since
\(p>2^{N-17}\), the integer's binary logarithm exceeds \(X/2^{468}\).
This statement concerns each fixed integer with the indicated
accuracy. A random family with average failure at most \(2^{-51}\)
has at least three quarters of its members at that accuracy or better
under its draw distribution.

## Explicit residue costs

For every allowed z the actual \(C_A\) contains
\(\binom{Lz}{Lz/2}\) as a factor. This is at least
\(2^{Lz}/(Lz+1)\). Since \(Lz\ge A/2\), the binary logarithm of
\(C_A\) exceeds \(A/4\). An integer straight-line construction
from \(N+100\)-bit constants therefore needs depth at least
\(N-32\). The independently accurate universal integer bound above
would already give depth at least \(N-500\).

Consider evaluating such an integer construction modulo each
sublist's product or lcm with a full-width write for each stage
after 64 free stages. Either depth permits at most **731 positions**
in one 320 GB/s year outside the [large-gcd exception](grid_radial_common_budget.md).
The trial labels through 65,536 can be selected from the information
allowed there. In particular, if the complete initial fractional sum
is computed on all survivors by this route, having at most 731
survivors and a prime among them has probability below **0.107%**.
Indeed the first 731 survivors are a legal list of proposals, so
the same bound applies even if the full sum can be computed at
no other cost. These charges apply to evaluating the integer
construction gate by gate on dense residues. They leave open
direct approximation of the final fractional sum.
