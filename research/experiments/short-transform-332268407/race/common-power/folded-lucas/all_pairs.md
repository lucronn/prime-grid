# A one-sided test using all the square roots of unity

For \(N=2^{337223773}-1\), take a uniform random residue \(t\). An exact
comparison of **128 signs** at \(t,2t,\ldots,2^{127}t\) would always
accept a prime. If \(N\) is composite, the chance of passing is at most
\(2^{-128}+2^{-600}\). This bound uses no assumption about trial factoring
or prime density.

The [classical evaluator](all_pairs.py) needs only the modulus and the
starting residue. Its direct scan would take **\(2^{337223771}\) modular
inversion attempts** at this size. A fast evaluation of the sign parity
remains open. The [small controls](all_pairs.json) exercise both the
scan and the mathematics behind it.

## The sign stream

For odd \(N>1\) put \(H=\{h\bmod N:h^2=1\bmod N\}\). Write
\(N=\prod_{i=1}^w Q_i\) with one maximal prime power per distinct
prime. Modulo each \(Q_i\), the two roots are \(1,-1\) since an odd
prime cannot divide both \(h-1\) and \(h+1\). The Chinese remainder
theorem gives \(2^w\) roots and \(L=2^{w-1}\) opposite pairs.

Define
\[
 s(t)=\operatorname{sgn}\cos(2\pi t/N),\qquad
 S(t)=\prod_{h\in H/\{\pm1\}}s(ht),\qquad
 D_j(t)=S(2^jt)s(2^jt),\qquad 0\le j<m.
\]
Take one root from each pair. The sign is even and there are no
quarter-turn ties on an odd grid. For two prime factors, \(S\) is the
[optimal sign for the retained-square experiment](keep_square.md).
For more factors the definition multiplies **every** pair's sign.
The [short transcript decoder](prefix_factor.md) instead requires
readings for one specified split.

Accept if the discrepancy word \((D_j)\) is all positive. A negative
entry proves compositeness. For a prime or prime power, \(H=\{\pm1\}\)
and the word is always positive. A Mersenne number \(2^p-1\) with
\(p\ge3\) cannot be a proper power. An even power conflicts with
\(7\bmod8\). If \(2^p-1=u^a\) for odd \(a>1\), the odd integer
\((u^a+1)/(u+1)>1\) divides \(2^p\). Thus all composite Mersenne
inputs here have \(w\ge2\).

For any such composite and any prescribed discrepancy word of length
\(m\), its probability differs from \(2^{-m}\) by at most the smaller
of the following two bounds.
\[
 E_1=\frac{2(L-1)(2^m-1)}{\max_i Q_i},
 \qquad E_2=\frac2N+2(1+\ln N)
 \prod_{i=1}^w\frac{1+(\sqrt2-1)/Q_i}{\sqrt2}.
 \tag{1}
\]
Probability refers solely to a uniform start over **all** residues,
including nonunits. The near independence of the signs follows from
the joint-word bound.

## A grid bound from a large prime power

Choose \(Q_1=\max Q_i\). Each opposite pair has exactly one representative
whose first CRT coordinate is \(+1\). The identity is one of these, and
its sign cancels the reference sign. This leaves an odd number \(L-1\)
of signs per discrepancy.

Writing \(t/N=\sum_i t_i/Q_i\bmod1\) gives independent uniform
\(t_i\bmod Q_i\). Explicitly, \(t_i=t(N/Q_i)^{-1}\bmod Q_i\).
Fix every coordinate except the first. Each remaining factor in \(D_j\)
now has the form
\(\operatorname{sgn}\cos(2\pi\,2^j(x+\theta_h))\)
with \(x=t_1/Q_1\) and fixed \(\theta_h\).

First let \(x\) be continuous uniform modulo 1. Translation by \(1/2\)
flips the first discrepancy and preserves all later ones. The later
bits are themselves a stream of length \(m-1\) with continuous uniform
input \(2x\bmod1\) and offsets \(2\theta_h\). Induction gives exactly
\(2^{-m}\) for each word.

Returning to the grid, the factors at level \(j\) have at most
\(2^{j+1}(L-1)\) jump points together on the circle. Between the
combined jump points the entire word is constant. No grid point is a
jump. Each arc's grid mass differs from its length by at most \(1/Q_1\).
Summing over all levels gives \(E_1\).

## A discrepancy bound from many prime powers

The function \(S\) is constant under multiplication of its argument by
any member of \(H\), since that multiplication permutes opposite pairs.
For a fixed \(t\), sample \(h\) uniformly in \(H\). Prescribing the word
\(D_j(ht)\) is equivalent to prescribing all \(m\) ordinary signs
\(s(2^jht)\). Which signs are required can depend on \(t\).

The ordinary signs specify whether adjacent bits of \(ht/N\bmod1\)
agree. With the first bit free, exactly two complementary prefixes of
length \(m+1\) work. They give a union of two half-open arcs, each of
length \(2^{-m-1}\). Use the terminating expansion at zero. The uniform
mass on the \(N\)-point grid differs from \(2^{-m}\) by at most \(2/N\).
For each centered nonzero integer \(k\) with \(|k|\le(N-1)/2\), the
normalized Fourier coefficient of the two-arc indicator has magnitude
at most \(1/|k|\). This follows by summing each geometric series and
using \(\sin(\pi |k|/N)\ge2|k|/N\). The bound is uniform in the arcs.

The orbit measure \(\mu_t\) puts equal weight on the \(2^w\) choices
of \(h\), retaining multiplicities even at nonunit starts. Its Fourier
transform factors by independent choices of signs.
\[
 \widehat\mu_t(k)=
 \mathbb E_h\exp(2\pi i kht/N)=\prod_i\cos(2\pi k t_i/Q_i).
\]
When \(Q_i\nmid k\), the mean square of that cosine is \(1/2\)
because \(Q_i\) is odd. Otherwise the cosine is 1. By Cauchy–Schwarz
and independence,
\[
 \mathbb E_t|\widehat\mu_t(k)|\le
 2^{-w/2}\prod_i\left(1+(\sqrt2-1)\mathbf1_{Q_i\mid k}\right).
\]
Averaging over the orbit preserves the probability for uniform \(t\).
Fourier inversion therefore bounds its absolute deviation from
\(2^{-m}\) by \(2/N\) plus twice the sum of these bounds divided by
\(k\) for positive centered frequencies. Expand the product. For a
subset \(J\), the frequencies are multiples of \(\prod_{i\in J}Q_i\)
by coprimality. Their reciprocal sum is at most
\((1+\ln N)/\prod_{i\in J}Q_i\). Multiplying out gives \(E_2\).

## Numerical guarantee

At \(p=337223773,\ m=128\), the two ranges overlap comfortably.

* If \(w<2048\), the largest \(Q_i\) exceeds
  \(2^{\lfloor(p-1)/2048\rfloor}=2^{164660}\).
  Equation (1) gives \(E_1<2^{-162485}\).
* If \(w\ge2048\), using just \(Q_i\ge3\) bounds each product factor
  by \((1+\sqrt2)/3<161/200\). The term with the product is below
  \(2^{30}(161/200)^{2048}<2^{-610}\), and \(2/N<2^{-610}\).

The code certifies these comparisons with integer arithmetic. The
resulting per-word error is below \(2^{-600}\), so the total variation
distance from 128 independent fair bits is below \(2^{-473}\).

## Exact classical calculation without the roots

For a unit start let \(I=\{\lfloor N/4\rfloor+1,\ldots,\lfloor N/2\rfloor\}\).
Then
\[
 S(t)=(-1)^{\#\{(x,y)\in I^2:xy\equiv t^2\bmod N\}} .
\]
Swapping \(x,y\) cancels the off-diagonal terms in pairs. On the
diagonal \(x^2=t^2\) is equivalent to \(x=ht\) for some \(h\in H\).
Exactly one representative of each negative opposite pair is in \(I\).

The evaluator scans \(x\in I\). For a unit \(x\), the only possible
\(y\) is \(t^2 x^{-1}\bmod N\). Nonunits cannot occur. The same
inverse serves every doubling of \(t\). A nonunit start goes through
a gcd check, rejecting a proper factor and accepting zero. That
change can only reduce the false-pass probability.

### Replay

The scan ran before factor-aware verification on 18 small odd moduli
with \(t=1\) and four signs per input. The code records 1 for a
negative discrepancy.

* All four primes passed, as did the prime power 49. Twelve of 13
  composites with at least two distinct prime factors were rejected,
  including eight with three or more. At \(N=273\) the first word was
  0000 and a second start \(t=2\) gave 0001.
* The independent CRT enumerator checked 289,568 starting residues
  across all moduli and recorded every four-bit histogram. For
  \(N=32767=7\cdot31\cdot151\), 2,029 starts passed. Each of the 16
  word probabilities differed from \(1/16\) by less than 0.000735.
* The smaller controls also counted 112,819 ordered pairs literally
  and compared the parities for every unit start. Direct orbit
  transforms checked 2,622 frequencies against the CRT cosine product
  and its mean bound with a \(10^{-12}\) floating-point tolerance.

The 18 first scans used 72,394 attempted inversions and 149,984
modular products in the inner loop. The second start at 273 added
68 attempts and 144 products. In the recorded low-priority CPU run,
the screens took 0.0266 seconds and the entire replay took 0.2866
seconds, excluding interpreter startup and recording. For the
prize-sized modulus, \(|I|=2^{p-2}\). This scan is exponential even
for one sign. The probability bound gives no practical discovery-time
reduction at that cost.

~~~sh
rtk proxy nice -n 19 python3 -B all_pairs.py
~~~
