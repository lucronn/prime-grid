# Checking every candidate through 150 million

Two scans of the [75-million grid](grid_eisenstein_wheel.md) agreed on
all **795,469** triples of coordinates and prime divisors. They prove
**780,641 distinct candidates composite** out of 21,235,644. That leaves
**20,455,003 unresolved at this cutoff** with 100,000,001 to 100,000,011
digits each. Two later individual checks found divisors 150,000,001 and
150,000,943, bringing the total to **780,643 proven composites** and
**20,455,001 unresolved**. The tables and model below use the fixed
150-million snapshot. [Additional witnesses](grid_eisenstein_ninth.md)

[Producer](grid_eisenstein_150m.py) · [Line enumeration](grid_eisenstein_slopes.cpp) · [Saved records](grid_eisenstein_150m.bin) · [Verifier](grid_eisenstein_validate.py) · [Independent enumeration](grid_eisenstein_validate.cpp)

| Divisors through | Divisibility records | Distinct prime divisors | Distinct composites | Unresolved |
|---:|---:|---:|---:|---:|
| 76,000,000 | 15,441 | 12,144 | 15,436 | 21,220,208 |
| 100,000,000 | 333,662 | 269,507 | 331,076 | 20,904,568 |
| 125,000,000 | 588,439 | 486,264 | 580,284 | 20,655,360 |
| 150,000,000 | 795,469 | 668,507 | 780,641 | 20,455,003 |

The first row reproduces the original holdout. Extending that scan
ruled out 765,205 more positions. In total 765,994 positions had one
record, 14,466 had two and 181 had three.

## How the scans check one another

For \(B=65536\), the allowed positions have positive odd \(a,b\) and
\(d=(a^2+3b^2)/4=rs\), where \(r<s\le B\) are primes congruent to 1
modulo 3. The candidate is \(N=1+Z(Z+1)a^2/d\), with
\(Z=3^{70490349}K\) as in the construction. For a trial prime \(q>75\,000\,000\),
\[
q\mid N\quad\Longleftrightarrow\quad (1+2Z)^2a^2+3b^2=0\bmod q .
\]
Thus \(q\equiv1\bmod3\). A choice of \(h^2=-3\bmod q\) gives
\(b=sa\bmod q\) for signed b, where \(s=(1+2Z)h/3\bmod q\).
The zero slope has no admissible b. The interval contains 2,024,929
trial primes in this residue class.

1. The producer computes K modulo all trial primes using a product tree
   with 32 primes per leaf. A nontrivial cube root w gives \(h=2w+1\).
   The [ellipse scan](grid_eisenstein_wheel.md#independent-sieve-experiment)
   enumerates odd lattice points of norm at most \(4B^2\).
   The first run used 7.86 CPU seconds including compilation.
2. The verifier sieves \(6i+1\) from scratch and rebuilds the entire
   166,096,421-bit Z before reduction, using 64 primes per leaf.
   It checks every reported q for primality, checks d against all
   5,308,911 allowed products, and checks \(d+(Za)(Za+a)=0\bmod q\).
   This took 3.44 CPU seconds.
3. With the coverage option the verifier obtains h by modular square
   root and searches a rectangle for every trial prime, including
   those with zero records. The complete verification used 9.84 CPU
   seconds including compilation. The sorted triples matched exactly.

For the rectangle take \(a=2x+1\), \(b=2y-75673\), \(0\le x<B\) and
\(0\le y\le75673\). The endpoints include every signed odd b allowed
by the norm. Write \(y=(sx+e)\bmod m\), initially \(m=q\) and
\(e=(s+75673)/2\bmod q\). Reflect the x interval when necessary so
\(0<s\le m/2\). For \(s>75673\) and \(0\le x\le l\), substitute
\[
k=\lfloor(sx+e)/m\rfloor,\quad
0\le k\le\lfloor(sl+e)/m\rfloor,\quad
y=(e-mk)\bmod s.
\]
This contains every solution because \(y<s\). The modulus at least
halves at each substitution. Once s is small, enumerate every such
residue and its translates by s inside the y interval. The possible
residues repeat every s values of k. The boundary relaxations may
admit extra points, so recover a with the original inverse slope and
check its range, parity and norm. Each admissible positive pair has
one signed b on the chosen line.

The 9,545,628-byte file contains little-endian unsigned 32-bit triples
\((a,b,q)\) sorted by q, then a, then b. Its SHA-256 is
`10959fe52dd8736ac87b2df1ff4516dfa2495c74b6e47c6d311da390205403c5`.
The sorted distinct words \(2^{32}a+b\) in little-endian 64-bit form
give `4b11f30ff916f35affd8ea6a03895692fc7303ee927839c2367f4d1e1ea86434`.

## How far can shared divisors help?

Of the excluded positions, 239,020 shared at least one recorded
divisor with another position. Exactly one divisor, **97,836,637**,
occurred six times. The unsigned coordinates give \(b/a\equiv
\pm46\,977\,231\) modulo that divisor.

| a | b |
|---:|---:|
| 3,503 | 16,759 |
| 16,507 | 32,745 |
| 23,513 | 773 |
| 36,517 | 48,731 |
| 37,021 | 9,539 |
| 44,027 | 43,057 |

For any shared prime q choose signs so the two slopes coincide
modulo q. The distinct coordinates have distinct absolute rational
slopes. The determinant is even and divisible by q. With
\(\theta_i=\arctan(\sqrt3 b_i/a_i)\), this gives
\[
q\le |a_1 b_2-a_2 b_1|/2
=\frac{2\sqrt{d_1d_2}}{\sqrt3}|\sin(\theta_1-\theta_2)|
<\frac{2B^2}{\sqrt3}=4\,959\,401\,049.01248\ldots .
\]
Consequently a larger prime can strike at most one coordinate of
this grid. The [prediction test](grid_eisenstein_transfer.md) also
checked whether earlier failures identified later failures among
related coordinates. Every comparison in both subsequent intervals
fell within one reference standard deviation of its conditional mean.

## Search cost and the limit of the sieve model

The generic independent sieve model predicted 781,816.36 exclusions.
Using the measured surviving fraction \(f=20455003/21235644\), keep
the original expected prime count fixed and assign each survivor the
same modeled probability \(p'=p/f\), where \(p\) was the
[initial rate](grid_eisenstein_wheel.md#costs-and-uncertainty).
This assumes independent outcomes and remains uncalibrated at prize size.

* The modeled 50% threshold \(\lceil-\log 2/\log(1-p')\rceil\) drops
  from 4,941,823 to **4,760,157** individual tests, a 3.68% reduction.
  A 365-day budget allows **6.625 seconds per test**, including overhead.
* For that many candidates the [dense shared power](grid_eisenstein_monomial.md#how-much-sharing-can-the-modulus-gain)
  needs over **197.53 TB** per residue. Writing one dense result per
  product at 320 GB/s for at least 332,192,804 products costs over
  **6,502 years**. This prices one implementation with arithmetic
  and reads free. The elapsed time to a discovery is unknown.
* The [earlier checkpoint test](grid_eisenstein_early.md) always yields
  a selecting gcd of 1 at the 626,899 stages before the endpoint,
  even for a subset containing a prime.

For \(y=150\,000\,000\), let \(S(x)=\prod_{p\le x}(1-1/p)\) over
primes p. Grant every further divisor check through x for free.
The gain in the generic survival model is bounded for \(x\ge y\) by
\[
\frac{S(y)}{S(x)}
<\frac{\log x}{\log y}
 \frac{1+0.2/\log^2 y}{1-0.2/\log^2 x}.
\]
This follows by taking the upper product bound at y and lower at x.
Both apply above 2,973. [Dusart, Theorem 6.12, p. 11](https://arxiv.org/pdf/1002.0442#page=11)

| Free sieve through | Upper bound on further modeled enrichment |
|---|---:|
| \(2B^2/\sqrt3\), covering every possible shared prime | 1.187× |
| \(2^{64}\) | 2.358× |
| \(2^{128}\) | 4.716× |

A 110,000-fold gain from this model alone requires \(x>2^{128}\).
Freezing the denominator correction at \(2^{128}\) and rearranging
gives \(\log_2 x>2\,985\,881\). The inequalities bound the model
product. Actual prize-size prime rates and dependencies among
survivors remain unknown.

## Reproduction

Run these commands in the lab directory with cached Python packages
and a C++17 compiler. The producer checks the record count and digest
before publishing the file. The second command repeats the coverage
check. Omitting the final flag checks the saved witnesses alone.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_150m.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_validate.py --coverage
~~~
