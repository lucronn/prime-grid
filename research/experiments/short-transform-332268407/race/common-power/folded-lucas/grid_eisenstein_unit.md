# Testing a grid with one shared exponent and no group corrections

Forcing the numerator to equal one removes every group correction in
the [shorter power](grid_eisenstein_prune.md). The new selector passed
**4,864 reduced batches**. In two runs on 40 candidates, one shared test
took **11.47 and 11.74 times** as long as testing individually. Even the
simpler formula still requires a very wide modulus in direct arithmetic.

[Replay](grid_eisenstein_unit.py) · [Enumeration](grid_eisenstein_unit.cpp) · [Independent count](grid_eisenstein_unit_check.cpp)

## Construction and size

Let D be the lcm of the powers \(p^j\le9,000,000\) of primes
\(p\equiv1\bmod3\). Define
\[
 K_0=D\prod_{5\le q\le33,000,000,\ q\ {\rm prime}}q,\quad
 m=\left\lceil\frac{50,000,000\log 10+28\log 2-\log K_0}{\log3}\right\rceil,
 \quad K=7K_0,\quad U=3^m,\quad Z=UK,\quad T=Z(Z+1).
\]
The multiplier 7 is the smallest positive integer coprime to 6
giving \(Z\equiv3\bmod8\) at the chosen m. For each positive odd
\(b<2^{28}\) take
\[
 d=(1+3b^2)/4,\quad d\mid D,\quad N_b=1+T/d.
\]
Different b give different N. Each d is odd and 1 modulo 3. Every
prime from 5 to 33 million divides \(K/d\), including the primes
used to construct D. Thus each N is 1 modulo these primes and 3.
Also \(T\equiv4\bmod8\) and every N is 5 modulo 8.

The replay uses interval logarithms at 160-bit precision. It gives
\(m=70,666,108\), with 6,490,551 bits in D and 54,093,305 bits in K.
Since \(d<2^{56}\) and \(Z^2/2^{56}<N<2Z^2\),
\(100000001.81899706<\log_{10}N<100000018.97770682\).
The labels have between **100,000,002 and 100,000,019 digits**.
The margin \(\log_2(U/(4K^2))\) exceeds 3,816,520 bits.
Since \(\log_2(Z^2/6)=332192868.946351\ldots\)
and \(\log_2(1+1/Z)<0.01\), the common exponent \(T/6\)
has 332,192,869 bits.

## Why the shared gcd selects exactly the primes

For any subset with product L compute
\[
 X=2^{T/6}\bmod L,\qquad G=\gcd(L,X^2-X+1).
\]
Choose the sign of b to give \(b\equiv-1\bmod4\), and put
\(\omega^2+\omega+1=0\),
\(\gamma=(1+b(1+2\omega))/2\), \(\pi=1+(Z/d)\bar\gamma\).
The norms of \(\gamma,\pi\) are d and N. We have
\(\pi\equiv\omega\bmod2\) and \(\pi\equiv1\bmod3\). For a prime N,
[cubic reciprocity](grid_eisenstein_monomial.md#why-one-power-works)
gives \(2^{(N-1)/3}=\omega\bmod\pi\).
Since \(T=d(N-1)\), it follows that \(X^2=\omega^d=\omega\).
Euler's criterion gives \(X^3=(2/N)^d=-1\).
Thus \(X=1+\omega\) and the quadratic vanishes modulo N.

Conversely, suppose a prime q dividing N divides the quadratic. It
exceeds 3, so \(X^2\) has order 3 modulo q. As \(X^2=2^{T/3}\)
and \(v_3(T/3)=m-1\), the order of 2 modulo q is divisible by U.
Hence \(q\equiv1\bmod U\). If q is proper, the complementary divisor
is also 1 modulo U. Writing the two factors as \(1+Uu,1+Uv\) gives
\[
 u+v+Uuv=K/d+U K^2/d.
\]
The integers u,v are positive. Since \(K/d<U\), \(uv\le K^2/d\)
and \(u+v\le uv+1<U\). Thus \(u+v=K/d\) and \(uv=K^2/d\),
which give negative discriminant. Therefore \(q=N\).
The argument applies to every occurrence in L, including shared
divisors of composite labels. For a single label a passing quadratic
is sufficient for primality with these verified parameters.

**A failed simplification.** The linear relation
\(b(2X-1)+2Z+1=0\bmod N\) holds at a prime with the sign choice
above. If a divisor also divides b and \(2Z+1\), taking the gcd with
this linear expression can retain it regardless of X. At
\(Z=3^{87}\cdot5\cdot2452755550274034005\), \(b=67\), \(d=3367\),
the linear gcd is 67 and \(67^2\mid N\). The quadratic gcd gives 1.
The replay includes this control.

## Enumeration and location

The first scan lifts the two roots of \(3b^2+1=0\) at each split
prime through every allowed power. Multiplying the contributions at
each position and comparing to d detects \(d\mid D\). The second scan
uses modular square roots at the primes and divides d repeatedly,
stopping at the exponent allowed in D. The counts and sums agreed.

| Bound on b | Count | Sum of b | Signed classes | Sum of class minima |
|---|---:|---:|---:|---:|
| \(2^{27}\) | 11,806,538 | 697,472,196,784,460 | 6,628,979 | 274,917,436,337,323 |
| \(2^{28}\) | 20,274,137 | 2,387,422,303,533,341 | 7,799,202 | 494,601,600,479,800 |

For \(M=2^{26}\) we have \(Z\bmod M=32445451\) and
\(T\bmod M=34262148\). Two tags \(N\bmod M\) agree exactly when
their denominators agree modulo \(2^{24}\), since \(v_2(T)=2\).
This is equivalent to equal squares of b modulo M. For two distinct
odd b values one of their sum and difference has exactly one factor
of 2. Hence the classes are \(b\equiv\pm b'\bmod 2^{25}\).
Pick the smallest b in each class. Removing the two tags congruent
to 5 modulo \(M/2\) removes 32,078,655 and 18,252,993 and leaves
**7,799,200** positions.

The [two-reading method](grid_eisenstein_address.md#why-two-readings-suffice)
applies with stride 8. The first integer \(u=\lfloor(G\bmod M)/8\rfloor\)
allows a singleton \(8u+5\), a pair with product \(8u+1\bmod M\),
or the empty set if \(u=0\). Each tag x has only one possible partner
\((8u+1)/x\bmod M\). Choose one representative per distinct feasible
pair with distinct residues modulo \(M/2\), avoiding the singleton.
Use the same X on the representative subset and read the gcd modulo
\(M/2\) divided by 8, rounded down. Zero means at most one hit.
A positive reading identifies the representative and its partner.
This guarantee requires at most two hits. Larger hit sets can
imitate smaller ones.

There are 30,413,764,219,601 possible hit sets of size at most two,
so the 23 + 22 bits suffice and are optimal for arbitrary such sets
on the full selected population. With supplied first readings
0, 30,030, 1,414,213 and 8,388,607, the replay checked every eligible
pair, respectively 3,625,586, 3,625,388, 3,625,440 and 3,625,414.
These are counts of possible pairs. The prize-size gcd is unknown.

## Measured checks

On smaller populations use the lcm of the chosen denominators as
\(K_0\) and the least multiplier coprime to 6 that gives \(Z=3\bmod8\).
For the first eight odd b values use \(m=49,50,80\), and for the first
twelve use \(m=112\). All subsets agreed with independent FLINT tests,
including 1,472 with zero primes, 2,304 with one and 1,088 with two.

The timing population uses the first 40 qualifying b for split powers
through 127 and \(m=109\). All four nested samples include the only
prime at \(b=511\). The largest candidate is 514 bits. Median CPU times
over 9 to 31 interleaved runs include the modular powers and computing
the product of hits. The shared timings also include forming the
modulus. Individual tests use \(2^{(N-1)/6}\) and the same quadratic.
The location decoder is unnecessary for this comparison.

| Labels | Shared ms | Individual ms | Shared / individual |
|---:|---:|---:|---:|
| 4 | 0.266 | 0.117 | 2.27 |
| 12 | 1.741 | 0.330 | 5.28 |
| 20 | 4.103 | 0.536 | 7.65 |
| 40 | 12.248 | 1.068 | 11.47 |

## Cost at prize size

For an illustration, take independent trials with equal
\(p=1/(100000019\log(10)S)\), where
\(S=\prod_{q\le33000000}(1-1/q)=0.0324313649474848\)
over primes q. This gives \(p\simeq1.33912\cdot10^{-7}\).
The common Z and the selection on b make both the probability and
independence assumptions unverified. All labels are 1 modulo
\((Z/D)(Z+1)\).

A shared prime q must divide
\(d_i-d_j=3((b_i-b_j)/2)((b_i+b_j)/2)\), so \(33,000,000<q<2^{28}\).
Fix an index i with maximum q-adic valuation of N. For each other
index j, the valuation lost in replacing the product by the lcm is
at most \(v_q(d_i-d_j)\), since \(q\nmid d_i d_j\).
Each half-sum or nonzero half-difference has magnitude below \(q^2\).
The two congruences \(b_j=\pm b_i\bmod 2q\) each contain at most five
positions in the interval. One slot is occupied by i. Counting both
progressions with multiplicity bounds the loss by nine copies of q,
even when \(q\mid b_i\). Counting every integer below \(2^{28}\) as
a potential shared prime gives an lcm of more than
\(332192806n-9\cdot28\cdot2^{28}\) bits for n labels.

For the direct implementation, budget one fixed-width dense write
per squaring, 332,192,868 squarings, and 320 GB/s. Reads, arithmetic,
products beyond the squarings and setup are free in this estimate.

| Modeled event at 50% | Labels | Seconds allowed per label in a year | Dense TB per residue, lower bound | Years for writes alone, lower bound |
|---|---:|---:|---:|---:|
| At least one prime | 5,176,145 | 6.093 | 214.92 | 7,074 |
| Exactly one or two | 5,895,586 | 5.349 | 244.80 | 8,058 |

The second row uses \((1-p)^n(no+\binom n2 o^2)\), \(o=p/(1-p)\).
The [earlier grid screened through 150 million](grid_eisenstein_150m.md)
has a smaller modeled threshold of 4,760,157 for at least one and
5,421,779 for one or two. The simpler arithmetic here loses ground
because this construction screens only through 33 million. The dense
cost applies to this implementation. A faster way to obtain the
gcd information at prize size remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_unit.py
~~~
