# One exact Euler power for 277,813,504 screened labels

One common exponent and a gcd pick out the product of **all prime
labels** in this family. The construction combines 32 choices of a
Legendre coefficient with 8,681,672 smooth multipliers. The exponent
fits in 464,910,132 bits. The limiting cost is the modulus. Writing
dense residues of the combined modulus at 320 GB/s would take
**over 7.51 years**, before reads or arithmetic. Using only one
coefficient and the optimistic number of trials for a 50% chance
still costs over 2.94 years of writes.

The [replay](grid_heritage_variants.py) checks the prime product
exactly on eight reduced grids, with 17 primes among 288 labels.
It constructs the large coefficients and verifies the bounds in
2.11 low-priority CPU seconds. The large power remains unevaluated.

## Selecting many coefficients

Put \(P=2^{19}-1,\ D=4096,\ h=57409,\ Y=2^{28}\).
For a coefficient K and multiplier t, define
\[
   W_K=2^h P K,\qquad B=W_Kt^2,\qquad N_{K,t}=1+B^D.
\]
Any prime divisor must be \(q=1+2Dj\), since B has order \(2D\).
For every such prime through Y choose the sign
\[
                  (PK/q)=-(-1)^j .
\]
This Legendre symbol excludes the divisor for every t. Indeed
\((B/q)=(PK/q)\) for units since 2 is a square. But \(B^D=-1\bmod q\)
would give \((B/q)=(-1)^j\).
[Sign derivation for the previous grid](grid_heritage_density.md)

There are 3,522 eligible trial primes starting at 40,961. The first
3,534 primes from five give binary sign columns of rank 3,522.
To obtain a column for p the replay tabulates squares modulo p
and applies reciprocity to the trial primes. Each solution gives
a squarefree K. Among the 4,096 solutions use ranks 2,049 through
2,080 in ascending order of
\(\sum_{p\mid K}\lfloor2^{28}\log_2 p\rfloor\), breaking ties by
the kernel enumeration order in the replay. All 112,704 signs
are checked directly on the selected coefficients.

Let M be the part of \(\operatorname{lcm}(1,\ldots,3072)\) coprime
to six. Take exactly its divisors \(2^{25}<t<2^{28}\). M has 4,412
bits. Classifying divisors by their largest prime and its exponent
gives 1,550,232 multipliers below \(2^{26}\), another 2,644,068 below
\(2^{27}\) and a final 4,487,372. Different K have distinct squarefree
parts, so all labels are distinct.

The replay checks \(2^{81102}\le B<2^{2h}\) by exact integers.
All labels have 100,001,233 to 100,021,162 decimal digits by interval
logarithms at the two bounds on t. All B are even and coprime to
three, giving \(N_{K,t}=5\bmod12\).

## Detecting every prime at once

For any subset form
\[
 C=2^h P\operatorname{lcm}_K(K) M^2,\qquad E=C^D/2,\qquad
 H=\operatorname{lcm}_{K,t} N_{K,t}.
\]
The shared exponent E fits in 368,132,534 bits for the smallest K.
The choice using all 32 coefficients works on every subset. Every
\(C/B\) is odd, so E is an odd multiple of \((N_{K,t}-1)/2\).
At a prime label, three is a nonsquare and \(3^E=-1\bmod N_{K,t}\).

Conversely if \(r\mid N_{K,t}\) is prime and \(3^E=-1\bmod r\),
the order of three forces \(2^{hD}\mid r-1\). The complement
\(N_{K,t}/r\) is also one modulo \(2^{hD}\). Two nontrivial factors
of this form would exceed \(1+B^D\) since \(B<2^{2h}\). Thus
r is the label itself. This proves
\[
       \gcd(H,3^E+1)=\prod_{N_{K,t}\ {\rm prime}}N_{K,t}.
\]
The proof includes shared divisors and prime powers. A prime label
cannot divide any other label because the same complement argument
would force equality. An isolated prime in the output gives its
multiplier by taking the exact D-th root after subtracting one and
testing the 32 possible K.

## Bounding the dense state

Fix one K and any subset of k multipliers. Count the multiplicity
\(m_z\) of each prime power \(z=p^a\) among the labels. Write
\[
 A=\sum_z m_z\log_2 p=\sum_t\log_2 N_{K,t}\ge A_0=81102Dk,
 \qquad \log_2 H=\sum_{z:m_z>0}\log_2 p.
\]

**Multiplicity.** Any two hits t,u have \((t/u)^{2D}=1\bmod z\).
Since \(p=1\bmod2D\), the \(2D\)-th roots of unity form a cyclic
group of order \(2D\). Up to sign there are D classes. The odd
positive t below \(Y<p\) cannot coincide up to sign unless equal.
This gives \(m_z\le D\) and \(\log_2 H\ge A_0/D\).

**Pair sums.** After removing \(g=\gcd(t,u)\), the pair gcd divides
\(\left|(t/g)^{2D}-(u/g)^{2D}\right|\) by eliminating the common
coefficient. Bound its binary logarithm by \(2D\log_2\max(t,u)\).
Let J sum these bounds over unordered pairs, rounded up to the
endpoint of each binary interval and using the largest available
multipliers first. The sum of \(m_z^2\log_2 p\) is at most \(A+2J\),
by counting each pair twice. Cauchy–Schwarz therefore gives
\(\log_2 H\ge A_0^2/(A_0+2J)\).

**Pairing by a quarter turn.** The D available sign classes pair
off under multiplication by a square root of minus one. If more
than \(D/2\) are occupied, at least \(m_z-D/2\) pairs have
\(t^2+u^2=0\bmod z\). This requires \(z\mid(t^2+u^2)/2<Y^2\), so
only first powers p can contribute excess multiplicity. Represent
each multiplier by the unique sign congruent to one modulo six.
For either fixed square root i of minus one, each pair has one
orientation \(u=it\bmod p\) in signed coordinates. These points
lie on a translate of a rotated square lattice of spacing
\(6\sqrt p\), by the [Gaussian lattice argument](grid_heritage_lattice.md#constants-and-the-tail).
The count is at most \((Y/(3\sqrt p)+\sqrt2)^2\).

Up through \(2^{42}\) charge excess at most \(D/2\) per prime.
In the 14 intervals \((2^i,2^{i+1}]\) up to \(Y^2\), use the lattice
bound at the lower end. The sum of binary logarithms of primes
one modulo 8,192 up to x is between
\[
          \frac{x}{\log 2}\left(\frac1{4096}\pm\frac1{840\log x}\right)
 \qquad(x\ge2^{42}).
\]
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

The total excess \(\sum_z (m_z-D/2)_+\log_2 p\) is at most
\(R=2.106613\cdot10^{14}\) bits. Consequently
\(\log_2 H\ge2(A_0-R)/D\). The replay uses the unrounded interval
bound. This calculation applies within any one K. The joint modulus
for all weights is a multiple of each individual modulus.

| Labels from one K | Multiplicity bound, GB | Pair bound, GB | Quarter-turn bound, GB | Years of writes |
|---:|---:|---:|---:|---:|
| 8,681,672 | 88.01 | 60.70 | 163.16 | 5.948 |
| 4,617,229 | 46.80 | 60.12 | 80.75 | 2.944 |

State and time bounds in the table round down. The [rough-integer
model](grid_heritage_transform.md#what-a-one-year-search-would-require)
uses \(p=e^\gamma\log Y/(D\log B)\) as the prime chance per label
and independent outcomes. Taking the two extremes for B gives
4,617,229 to 4,618,149 tests for 50%. These odds are heuristic.
The second row covers any subset of the stated size within a single
weight. A direct addition chain from three requires at least
\(\lfloor\log_2 E\rfloor\) multiplications since each product can
at most double the largest exponent. The timing charges one full
dense state write per product, assuming a 365.25-day year. An
algorithm computing a smaller projection directly would need its
own cost analysis.

## Reduced checks

Use \(D=8,\ P=31,\ K=5,7,\ 22\le h\le29\). Take the 18 divisors
below 128 of the product of primes from 5 through 29. Both weights
avoid 17 by the sign test. For every h the replay compares the
shared Euler equality to FLINT primality at all 36 labels, then
checks the single gcd modulo their LCM against the exact prime
product. The eight grids contained 2, 3, 1, 2, 1, 3, 3 and 2 primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_variants.py
~~~
