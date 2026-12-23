# Distinct powers and a single root count

## Protocol · 2026-12-16

Use the [cycle study](cycle_bit.md) plus interval \(N=1+Dk\)
and block of \(10^8\) uniform consecutive raw positions,
\(m=166096404,\ D=2^m\), with the same TF26 sieve, baseline,
timing model, reserves, proof and independent replay. Let
\(A=2^s,\ \lambda=A/2\) and \(Y=\{x^\lambda\bmod N\}\)
over **all** residues including zero, without multiplicities.
For a negative Jacobi witness \(g\), test the sign of multiplication
by \(g^\lambda\) on \(Y\). A negative sign should require every
prime divisor to be one modulo \(A\), at least on squarefree
inputs. Derive the exact rule for prime powers. Check folding
by known global roots of unity as an alternative to constructing
the image.

* For the all-prime restriction bound the probability of even
  one false pass by selecting one prime and applying an
  upper-bound sieve to its cofactor. Test \(s=14\) against a
  0.06 risk budget and \(s=30\) against \(10^{-6}\).
* Try extracting just the coefficient at \(-1\) of the
  distribution of powers in the cyclic ring over a small
  odd prime field. Compare that root count with \(\lambda\)
  modulo the characteristic. If passing forces many prime
  divisors, bound the probability using products of subsets
  with room for a sieve. For squares target a block risk
  below 0.06 in characteristic 37 and below \(10^{-6}\)
  in characteristic 53. For \(s=6\) try 13 and 19, and
  for \(s=8\) try 11 and 13. Include the effect of
  small prime powers and hidden multiplicity. Estimate the
  largest allowable per-input cost. A prime prior enters only
  the conditional probability of a prime in the screened pool.
* Use all odd moduli 3 through 255, \(s=2,3,4,5\), units
  \(g=2,\ldots,9\). Compare signs by enumerating distinct
  powers and by prime-power strata. Test the signs on the
  quotient by simultaneous negation as well. Where 3 is a
  unit, test whether the squared preimage counts modulo three
  recover the image indicator. Compare the coefficient formula
  directly at every modulus. Include a repeated-prime exception
  outside this interval if necessary.
* Exhaust the small plus intervals \(m=5,6,7,9\) after TF23.
  Compare uniform testing and TF97 with the raw coefficient at
  \(s=2\) in characteristics 3 and 37, and \(s=6\) in
  characteristic 13 where \(m\ge6\). Charge the literal sum
  without factoring and use a separate trial-division check
  for its selected set. Measure the work through Proth proof
  and independent arithmetic replay. These are arithmetic
  controls. Preserve the earlier confirmation sets.

Reject any failed equivalence or risk threshold. A time saving
needs an actual way to obtain the coefficient at the stated cost.
Test full table compression separately in [the rank study](image_rank.md).

### Refinement before enumeration

An independent review suggested weighting each product \(d\)
of selected primes by the remaining logarithmic interval
length above a small cutoff. This should cancel the denominator
in the sieve. Compare this estimate with the direct subset
count, charging both on the same candidates. Also check
\(s=12\) with characteristic three and \(s=8\) with
characteristic five against the 50% criterion. Use a sieve
level exponent 0.499 and cutoff \(0.0001\log D\) for this
refinement. Check the positive-part inequality over all subsets
of the distinct prime factors of the small composite controls.

## One coefficient suffices

Let \(r_N(y)\) count solutions of \(x^\lambda=y\bmod N\).
For every odd prime field of characteristic \(\ell\), take
the coefficient of \(X^{N-1}\) in the degree-below-\(N\)
representative of
\[
 \sum_{x=0}^{N-1} X^{x^\lambda}\pmod{X^N-1}.
\]
This gives \(\rho=r_N(-1)\bmod\ell\). In integers,
\[
 r_N(-1)=
 \begin{cases}
 \lambda^{\omega(N)} &\text{if every }p\mid N\text{ is one modulo }A,\\
 0 &\text{otherwise}.
 \end{cases}
\]
Indeed the cyclic group at \(p\) has an element of order
\(2\lambda\) exactly in the first case. Each of its
\(\lambda\) primitive roots of that order lifts uniquely to
each prime power, by the unit derivative. Use CRT to combine
the counts.

**Selection.** Require \(\rho=\lambda\bmod\ell\). Every
target prime passes. The [size and exponent argument](quadratic.md)
excludes proper powers from the plus interval. In particular
the only possible square root of \(N\) in \((D/\sqrt2,D)\)
with square one modulo \(D\) would be \(D-1\), giving even
\(k\). Hence every composite that passes has at least
\(R=1+\operatorname{ord}_{\ell}(\lambda)\) distinct prime
divisors. For squares in characteristic 53 this forces at
least **53** distinct prime divisors, all one modulo four.
The risk of any such false pass in the block after TF26 is
below \(1.677\cdot10^{-11}\) by the weighted count below.

The scalar also gives a deterministic criterion at low
precision. For squares, reduction modulo four gives two
exactly on the primes of this interval. Over odd coefficients
one may instead use \(3^{22}\) for all \(2\le s\le32\).
Lifting \(2^2=1+3\) shows that the order of two is
\(2\cdot3^{21}\), and the order of \(\lambda\) is at least
\(3^{18}>2m\) since \(v_3(s-1)\le3\). This exceeds every
possible \(\omega(N)\). A small output modulus by itself
gives no cost bound for obtaining the coefficient.

## Why the distinct image works

For \(p^e\parallel N\) put \(c_p=\lceil e/\lambda\rceil\).
In addition to zero, the local image has \(c_p\) strata
of valuation \(i\lambda<e\). The \(i\)-th consists of
\(p^{i\lambda}\) times the \(\lambda\)-th powers of units
modulo \(p^{e-i\lambda}\). Its size is
\[
 p^{e-i\lambda-1}(p-1)/\gcd(p-1,\lambda).
\]
The cyclic group in this stratum has even order for
\(p\equiv1\bmod A\), hence multiplication by \(g^\lambda\)
has sign \((g/p)\) there. Indeed, in powers of a generator
the action is translation by the discrete log of \(g\) when
\(\lambda\mid p-1\). Otherwise, including the case where
\(\lambda\) is exactly the two-part of \(p-1\), all cycles
on that odd-sized group have odd length.

Call a prime low if \(p\not\equiv1\bmod A\). A low prime
gives an even local set exactly when \(c_p\) is odd. Its
own permutation has positive sign. On Cartesian products
each sign is raised to the product of the other sizes.
Consequently the sign is positive if any low prime has odd
\(c_p\), and otherwise equals
\(\prod_{p\equiv1\bmod A,\ p\mid N}(g/p)^{c_p}\).
This extends the prime and semiprime calculation in
[Hittmeir, Theorems 3.1 and 3.6](https://arxiv.org/abs/1604.07791).

On squarefree inputs with \((g/N)=-1\) the sign is
\((-1)^{|Y|}\) and is negative exactly when \(r_N(-1)>0\).
On \(405=3^4\cdot5,\ s=2,\ g=2\) the sign is negative
while the root count is zero. For \(s\ge14\), the probability
of any prime exponent above \(\lambda\) on a raw input is
below \(2^{-8192}\). Sum \(a^{-\lambda-1}+4/D\) over
\(3\le a\le D^{2/(\lambda+1)}\), using the integral tail
for the first term. This controls the extra false positives.
Testing \(r_N(-1)\) directly avoids any such exception.

For \(3\nmid N\), \(r_N(y)^2\bmod3\) is precisely the image
indicator at every \(y\). At a nonzero local stratum the
fiber size is \(\gcd(\lambda,p-1)\) times a power of \(p\),
and the same prime support restriction holds at zero by
counting multiples of \(p^{\lceil e/\lambda\rceil}\).
This gives an algebraic way to remove multiplicities.

**Folding fails.** For a known subgroup \(K\) of units,
consider multiplication by \(g\) on the \(K\)-orbits of
all residues. Its sign is \((g/N)\) if \(K\) lies in the
Jacobi kernel and positive otherwise. Take the real
characters in the [permutation decomposition](overlap.md).
Only the Jacobi character has odd multiplicity. Passing to
\(K\)-invariants keeps exactly those characters trivial there.
The remaining complex pairs contribute positive sign. With
\(K=\{1,-1\}\) this always gives \((g/N)\) on the plus
interval. With the full group of \(\lambda\)-th roots of
one this quotient gives the power image for squarefree \(N\).
Finding a negative Jacobi element \(h\) in that group already
exposes a factor. If all its local orders equaled \(2^j>1\),
then \(j<s\), and \((h/p)=-1\) would occur precisely at
\(v_2(p-1)=j\). The total exponent of these primes is even
by \(N\equiv1\bmod2^{j+1}\). Order one also has positive
symbol. Different local orders give a proper gcd from
\(h^{2^i}-1\) for some \(i<s\).

## A sieve on the complementary divisor

Write \(L=\log D\) and use natural logs throughout. If an
odd \(d<D\) divides a raw input, \(N/d\) ranges over one
progression of step \(2D\). For any odd \(a\), the count
with \(a\mid N/d\) is \(D/(4da)+O^*(1)\), where the star
means absolute constant one. Let \(\mathcal P\) be the
allowed odd primes. Exclude all other odd primes through
\(z\) from the cofactor. By the [Selberg square](cf_sieve.md)
with coefficients of magnitude at most one, the fraction
of raw positions passing this requirement with \(d\mid N\)
is at most
\[
 \frac1{dG(z)}+\frac{4z^2}D,\qquad
 G(z)=\sum_{\substack{a\le z,\ a\ {\rm odd}\\
                      p\mid a\Rightarrow p\notin\mathcal P}}
          \frac{\mu(a)^2}{\varphi(a)} .
\]
The main term follows by averaging the square over a full
residue period. Its at most \(z^2\) terms each incur at
most one in the count before division by \(D/4\).
Group integers by radical to see that \(G(z)\) dominates
the harmonic sum over the same allowed indices. The odd
harmonic sum is at least \(\tfrac12\log z\). Removing a
prime costs at most \(1/p\) of the current sum, by dividing
its multiples by \(p\). Thus
\[
 G(z)\ge \tfrac12\log z \prod_{p\le z,\ p\in\mathcal P}(1-1/p).
\]

### The all-factor condition alone

For this bound allow every prime one modulo \(A\), even
before trial division. Write \(B=\log(D/A)\). The
[progression bound](cycle_bit.md) and partial summation give
\[
 \sum_{p\le D,\ p\in\mathcal P}1/p
 \le(1.5+4/B+4\log B)/A <0.01
\]
for \(s=14,30\). The first two possible primes through
\(eA\) cost at most \(1.5/A\). Every composite has a prime
factor \(p\le D\). Write \(U=\log(D/p)\). At \(U\ge20\)
take \(d=p,\ z=\exp(0.4U)\). The resulting fraction per
prime is at most
\[
 \frac1{pU}(5/0.99+4U e^{-0.2U})<6.6/(pU).
\]
Summing the decreasing weight \(1/(pU)\) by parts, putting
\(v=\log(p/A)\), gives
\[
 \sum_{U\ge20,\ p\in\mathcal P}\frac1{pU}
 \le\frac{1.5}{A(B-1)}+\frac4A
 \left(\frac1{20(B-20)}+\int_1^{B-20}\frac{dv}{v(B-v)}\right)
 <\frac{140}{AB}.
\]
The integral is bounded by \((2\log B-\log20)/B\).
For \(U<20\), sum \(1/p+4/D\) up to \(D\) over that
last interval, obtaining at most
\((20+80B/(B-20))/(AB)<101/(AB)\).
Total raw risk is below \(1025/(AB)\). Including the
exceptional powers for the permutation variant gives
block risks below **0.05435** and **\(8.292\cdot10^{-7}\)**.

### Forcing many distinct factors

Now allow only primes above \(2^{26}\) and one modulo \(A\).
Bound \(\sum_{p\le D,\ p\in\mathcal P}1/p\) by \(T\).
For \(s=6,8,12\), partial summation from the sieve limit
gives
\[
 T\le\frac4A\left(\frac1{\log(D/A)}
             +\log\frac{m-s}{26-s}\right),
\]
so we use \(1,0.251,0.016\), respectively.

For squares a sharper estimate gives \(T=8.9\) as an
upper bound. Take \(\theta=1/(2L)\). In the log of
\((1-2^{-1-\theta})\zeta(1+\theta)L(1+\theta,\chi_4)\)
the odd prime contributions are nonnegative and include
twice the sum of \(p^{-1-\theta}\) for primes one modulo
four. The alternating series bounds the Dirichlet factor
by one. The zeta factor is at most \(1+2L\), so the log
is below \(\log(L+2)<18.57\). Replacing \(p^{-1-\theta}\)
by \(1/p\) through \(D\) costs at most
\(\theta\sum_{p\le D}\log p/p\le\theta(L+2\log2)\).
Indeed \(\log(D!)\ge D\sum_{p\le D}\log p/p-\sum_{p\le D}\log p\)
and central binomial coefficients on dyadic intervals give
\(\sum_{p\le D}\log p\le2D\log2\). Subtract the directly
counted reciprocal sum above 0.91658 for the 3,257 primes
one modulo four through 65,536. In all four cases the Euler
product loss in \(G\) is at most \(\exp(T+2^{-25})\) in
reciprocal, by summing the log tail beyond \(2^{26}\).

**Ordinary subset bound.** Take any \(R\) distinct factors
of a passing composite. Among their \(j\)-subsets, the mean
log product is at most \(2Lj/R\). A fraction at least
\(f=1-2j/(R(1-\delta))\) has product \(d\le D^{1-\delta}\).
Use \(z=(D/d)^{0.49}\) in the sieve, where
\(\delta L\ge10^6\). Summing over all possible products
of \(j\) distinct allowed primes through \(D\) gives a raw
bound
\[
 \frac{4.1\exp(T+2^{-25})}{\delta L}
 \frac{T^j}{j!\binom Rj f}.
\]
Here \(4Ue^{-0.02U}\) for \(U=\log(D/d)\) fits in the
rounding from \(2/0.49\) to 4.1.

**Weighted refinement.** Give a subset the weight
\((1-10^{-4}-\log d/L)_+\). Its average is at least
\(1-10^{-4}-2j/R\). On positive weights take
\(z=(D/d)^{0.499}\). Now \(U\ge11500\) and
\(2/0.499+4Ue^{-0.002U}<4.01\). The weight is at
most \(U/L\), cancelling the \(1/U\) from the sieve.
The resulting bound on a single raw input is
\[
 \frac{4.01\exp(T+2^{-25})}{L}
 \frac{T^j}{j!\binom Rj (1-10^{-4}-2j/R)} .
\]
The two estimates use the same population. Take a union
bound across \(10^8\) positions. All calculations include
repeated prime powers since selection uses distinct divisors.

| \(s\) | Field | \(R\) | Ordinary \(j,\delta\) | Ordinary block bound | Weighted \(j\) | Weighted block bound | Conditional success above |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 37 | 37 | 16, 0.07 | 0.03068 | 17 | 0.000770 | 57.11% |
| 2 | 53 | 53 | 25, 0.03 | \(1.231\cdot10^{-9}\) | 26 | \(1.677\cdot10^{-11}\) | 57.18% |
| 6 | 13 | 13 | 5, 0.10 | 0.00432 | 6 | 0.000100 | 57.17% |
| 6 | 19 | 19 | 8, 0.10 | \(4.944\cdot10^{-7}\) | 9 | \(5.383\cdot10^{-9}\) | 57.18% |
| 8 | 11 | 11 | 5, 0.04 | 0.00003882 | 5 | \(8.869\cdot10^{-7}\) | 57.18% |
| 8 | 13 | 13 | 6, 0.04 | \(6.029\cdot10^{-7}\) | 6 | \(1.181\cdot10^{-8}\) | 57.18% |
| 12 | 3 | 3 | 1, 0.20 | 0.580 | 1 | 0.05671 | 51.51% |
| 8 | 5 | 5 | 2, 0.10 | 1 | 2 | 0.07063 | 50.12% |

The last column uses the [conditional block model](cycle_bit.md)
with 6.10–6.35 million TF26 survivors and the weighted bound.
The direct coefficient needs no witness selection. It must
fit **3.23870 seconds per survivor** including all evaluation
costs. The 75 days of overhead, interruptions and retries,
26.11 days for a successful Proth proof and the same for an
independent replay are design assumptions. The probability
of a prime uses ordinary independent odds. The last row is
especially sensitive to these assumptions.

## Measurements

Run [python3 -B power_image.py](power_image.py) and
[python3 -B power_check.py](power_check.py). There were 3,388
signs, 847 quotients by negation, 512 coefficients, 43,344
image projector checks and 831 weighted subsets. Six negative
signs despite no root arose with exponents above \(\lambda\).
All 1,112 squarefree negative-Jacobi comparisons agreed.
Independent review supplied the local sign rule, folding
argument, weighted improvement and checks of the estimates.

Of 184 raw inputs, 58 survived TF23, 45 survived TF97 and
35 were prime. Uniform testing cost 0.00270 s, TF97 cost
0.00255 s and each literal square coefficient cost about
0.4735 s through proof and replay. Both square comparisons
retained precisely the 35 primes, giving 1.657× precision
lift versus 1.289× for TF97 with no misses. The \(s=6\)
version sent the two \(m=5\) survivors directly to testing
and made 3,883,392 power evaluations on the rest. It also
retained the 35 primes and took 1.07765 s. The square
evaluations numbered 3,884,192, shared between characteristics
but charged fully to each. Exact trial division agreed with
every Proth proof and negative label. Apple M4, 2.20 s summed
wall time, 1.35 CPU seconds, peak RSS below 22 MiB. These
tiny censuses test the formulas. The literal sum at target
length is exponential. No reduction to the baseline of
355,449 T4-years with replay follows.
