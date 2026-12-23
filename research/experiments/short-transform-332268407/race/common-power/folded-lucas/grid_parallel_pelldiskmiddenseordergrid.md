# Generalized Fermat grid with a 126-bit prime readout

A grid of **300,540,195 distinct candidates**, each with **100,002,762
digits**, admits a common base-three test on any subset. Reading 126 bits
of the resulting prime product gives its exact hit count. For one or two
hits it also gives their addresses. For comparison the
[earlier packed axis](grid_axis_packed.md) used 144 bits for this task
on 8,388,608 addresses. The new read uses the cubic term of a binomial
expansion to separate the two addresses.

The full-width implementation for the whole grid would need over
**408,471 years of writes** at 320 GB/s. No prime product has been
computed at target size. The calculation gives a compact aggregate
output, with its expensive input still unresolved.

[Replay](grid_parallel_pelldiskmiddenseordergrid.py) ·
[Generalized Fermat example](grid_parallel_pelldiskmiddenseconductor.md)

## A common order test

Take \(K=2^{14}, a=18026, q=aK=295337984, Q=2^q\).
Let \(c=1+2^{18}\). For \(0\le j<31\) choose
\[
 u_j=2^{150}+[c^{2^j}]_{2^{112}}+\epsilon_j2^{112}
\]
where the brackets take the least nonnegative residue. Choose
\(\epsilon_j=0\) unless that gives a multiple of three, when it is one.
For each weight-15 binary address \(m<2^{31}\), let \(d_m\) be the
product of the 15 chosen \(u_j\). Define
\[
 N_m=(2^a d_m)^K+1=1+Qd_m^K,\qquad U=\prod_{j=0}^{30}u_j.
\]
The readout below proves distinctness. Each \(u_j\) lies strictly
between \(2^{150}\) and \(2^{150}(1+2^{-37})\), so \(d_m<2^{2251}\).
Using the 15 smallest and largest factors, interval logarithms place
\(\log_{10}(N_m-1)\) between 100002761.80308607 and
100002761.80308647. The unit correction changes neither floor.

Every prime divisor sees \(2^a d_m\) of order \(2K=32768\).
The second order condition selects prime labels. For any subset I put
\[
 P=\prod_{m\in I}N_m,\qquad E=2^{q-1}U^K,\qquad G=\gcd(P,3^E+1).
\]
At a prime label three is a nonsquare since \(N_m=5\bmod12\).
The ratio \(E/((N_m-1)/2)=(U/d_m)^K\) is an odd integer. Thus each
prime label divides G. Conversely any prime dividing G sees three of
order with two-part Q. Such a divisor is one modulo Q. Its complement
in a label is also one modulo Q, and \(N_m<Q^2\). Consequently the
divisor is the whole label and it divides no other label. Hence
G is exactly the product of the selected prime labels, even with
shared divisors among composites.

## Decoding two addresses

Let \(R=2^{32}, W=2^{126}\) and
\(\delta=[c^K-1]_W\). Lifting the exponent gives \(v_2(\delta)=32\).
It also gives \(u_j^K=c^{K2^j}\bmod W\) from only 112 prescribed
bits of \(u_j\). Therefore
\[
 Z=\frac{G-1}{Q}\bmod W
   =\sum_{\text{hits }m}(1+\delta)^m\bmod W .
\]
Cross terms vanish since \(Q\) is a multiple of W. The low 32 bits
give the hit count h, since the entire grid has fewer than \(2^{29}\)
addresses. When \(h\le2\), the sum S of the addresses is below R
and satisfies
\[
 S=\frac{Z-h}{R}(\delta/R)^{-1}\bmod R .
\]
This recovers a singleton and proves different addresses give different
labels. When \(h=2\), write the addresses as x,y and \(J=xy\).
Modulo W, terms of degree four or higher in \(\delta\) vanish. Thus
\[
 2+\delta S+\delta^2\binom S2+\delta^3\binom S3-Z
 \equiv \delta^2\left(1+\frac{\delta}{2}(S-2)\right)J\bmod W .
\]
Divide both sides by \(R^2\) and invert the remaining odd coefficient
modulo \(2^{62}\). This determines J exactly, since \(J<2^{62}\).
The two integer roots of \(X^2-SX+J\) give the addresses.

## Cost and checks

Since \(31K<2^{36}\), the factor bounds give
\(2^{4650K}<U^K<2^{4650K+1}\), so E has 371,523,584 bits.
A direct binary evaluation on the whole product needs at least
\[
  \frac{371523583\cdot300540195\cdot295337984}
       {8\cdot320\cdot10^9\cdot365\cdot86400}
\]
years if one full residue is written per squaring. The grid has no
established prime-density estimate.

On 48 reduced ten-label batches the common gcd agreed with both
FLINT primality and individual base-three tests at all 480 positions,
including 37 primes. Forty-four batches had shared divisors.
Separately, 600 planted address lists at the actual parameters
checked the count for sizes 0, 1, 2, 3, 5 and 31, and the decoded
addresses through size two. These controls formed the sum directly
from each selected multiplier's K-th power modulo W.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseordergrid.py
~~~
