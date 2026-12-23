# Reflected prime pairs in the viewer and at prize size

The same center, **8,211**, ranked first among 31 centers on two
disjoint curves in the [grid viewer](<../../../../../../Explore Prime Grid.html>).
Its advantage shrank after screening for 7, 17 and 23. Applying the
reflection identity to the [prize family](grid_translate_family.md)
proved **189 additional candidates composite**. Twelve pairs of
survivors share a verified prime above \(2^{34}\).

[Full-resolution overlay](<../../../../../figures/Mirror pairs in Prime Grid.png>) ·
[Calculation](grid_sphere_mirror.py) · [Figure](grid_sphere_picture.py) ·
[Verified factors and signed labels](grid_sphere_mirror.tsv)

## Reproduce the overlap

For each center \(c=8211+6i,\ -15\le i\le15\), overlay the sequences
\[
        2^e-(c-u)^2,\qquad 2^e-(c+u)^2 .
\]
Use positive even offsets \(u\) not divisible by three. The upper
limit is 7,800 at \(e=29\) and 3,240 at \(e=27\). Each side samples
distinct pixels. All numbers on the first curve exceed those on
the second. Nearby centers on the same curve reuse some pixels.
The comparison treats the two reflected copies in the viewer as
one observation, checking both copies with the viewer's numberAt
and checking its smallFactor result against FLINT.

The first match at \(e=29\) and \(c=8211\) uses \(u=46\).
Search for **470203687** and **468692863**. The zero-based coordinates
in the top half are respectively \((19147,2033)\) and \((22689,2079)\).
The numbers differ by \(4cu=(32767+77)u\), a move of 46 rows
and 3,542 columns in this example. The plot uses square offsets, so
the axis label 8,211 is a center in the square coordinate.

| Exponent | Comparisons per center | Pairs at 8,211 | Next highest | Mean at other centers |
|---:|---:|---:|---:|---:|
| 29 | 2,600 | 158 | 118 | 85.10 |
| 27 | 1,080 | 87 | 71 | 50.67 |

We chose \(8211=3\cdot7\cdot17\cdot23\) because both numbers have
identical residues at these divisors. For 7, 17 and 23, the two
forbidden offsets for one side are then also forbidden on the other.
At a generic center up to four offsets can be forbidden. After removing
pairs with either number divisible by 7, 17 or 23, the comparison is

| Exponent | Center 8,211 | Other centers pooled |
|---:|---:|---:|
| 29 | 158 / 1,496 = 10.56% | 2,553 / 25,170 = 10.14% |
| 27 | 87 / 621 = 14.01% | 1,520 / 10,674 = 14.24% |

The remaining difference changes sign. These results support using
the reflection to locate shared divisors. They give no reproducible
additional prime preference after screening.

## Exact reflection at prize size

Take \(A=2^{166096393},\ Q=2^{55},\ J=189812531\).
The candidate at signed label \(j\) is
\(n_j=A^2Q-(1+Aj)^2\) for \(|j|\le J\) and \(j=3,5,9,11\bmod12\).
For two labels \(v-u,v+u\) with \(u>0\),
\[
 \gcd(n_{v-u},n_{v+u})=
 \gcd(n_{v-u},u)\ \gcd(Q-u^2,1+Av).
\]
The difference is \(4Au(1+Av)\). Both numbers are odd, and a prime
dividing \(u,1+Av,n_{v-u}\) would divide \(A^2Q\), which is impossible.
Therefore the gcd separates across the two factors. Modulo \(1+Av\),
the first number equals \(A^2(Q-u^2)\) and \(A\) is a unit. This
allows both gcds to use moduli of at most 55 bits by reducing \(A\)
before multiplication.

For a prime \(q>2^{34}>2J\), sharing requires
\(q\mid Q-u^2\) and \(v=-A^{-1}\bmod q\). Conversely, these
congruences give the two roots \(v-u,v+u\) modulo \(q\). At most
one representative of each root lies in the signed interval.

The scan covers **every** shared prime above \(2^{34}\) on pairs
whose half-gap \(u\) is a multiple of 128. Write \(u=2^k t\) with
\(t\) odd and \(k\ge7\). Such a prime must satisfy
\[
                   q=(2^{55-2k}-t^2)/c
\]
for a positive odd integer \(c\). Hence \(7\le k\le10,\ c\le127\).
For each \(c\), enumerate the odd roots of
\(t^2=2^{55-2k}\bmod c\), advancing by \(2c\) and stopping when the
quotient falls below the cutoff. For each prime quotient recover
the two signed labels. Retain individual eligible hits even when
their partner falls outside the family or already failed the sieve.

| \(k\) | Quotients | Prime quotients | Both in range | Both eligible | Both passed 65,535 |
|---:|---:|---:|---:|---:|---:|
| 7 | 1,278,569 | 186,811 | 306 | 73 | 7 |
| 8 | 509,697 | 76,135 | 183 | 31 | 3 |
| 9 | 192,117 | 29,098 | 104 | 18 | 1 |
| 10 | 65,536 | 10,149 | 90 | 19 | 1 |

For example, both \(j=-153346743\) and \(j=182147145\) passed
trial division through 65,535. Here \(u=167746944,\ v=14400201\)
and the shared prime is **481,552,722,023**. It divides both
numbers exactly once. The 12 such pairs account for 24 of the
189 newly excluded candidates. The reduction in trial survivors is
about **0.00080%**. A factor larger than the label interval has at
most two roots in it, which limits the savings from these pairs.

## Validation and final masks

The [factor table](grid_sphere_mirror.tsv) has 204 rows with three
tab-separated fields. They are the prime \(q\), signed label \(j\),
and the prior sieve flag. Flag 0 means the label passed the sieve.
Flag 1 means it was already known composite with nontrivial square
small-prime part. There are 191 distinct factors. The replay proves
each by trial division to its square root, checks \(q\parallel n_j\)
using \(2^e-(1+2^rj)^2\bmod q^2\), and verifies the prior flag by
direct modular valuations. It also compared the gcd identity on
154,923 smaller pairs and found all nine qualifying shared primes
by both exhaustive gcds and the quotient scan.

The [full mask replay](grid_sphere_order.py) uses Horner evaluation
of \(A^2(Q-j^2)-2Aj-1\) for a second check of every recorded divisor.
Odd valuation forces even representation parity by the
[class-order bound](grid_sphere_order.md). There is also a local
check. Odd parity would require \(q n_j\) to be a square, hence
\(q=7\bmod24\). For all 68 records in this class, a prime at most
23 witnesses a quadratic nonresidue. The other 136 fail modulo 24.

| \(j\) modulo 4 | Trial survivors after reflection | Unresolved known composites | Proven even parity |
|---|---:|---:|---:|
| 1 | 11,842,815 | 827,851 | 50,600,178 |
| 3 | 11,841,701 | 828,798 | 50,600,345 |
| Total | 23,684,516 | 1,656,649 | 101,200,523 |

Thus **25,341,165** parity terms remain unresolved at this cutoff.
The [extended sieve](grid_strip_lift.md) reduces this to 16,902,373.
The two sums
needed for a [parity-guided search](grid_translate_family.md#reading-the-labels)
remain unknown. The factor table and updated unresolved mask have
these respective SHA-256 digests, with mask packing as in the class-order replay.

~~~text
581c0bae3562baa3bcd1a2c1f231bc088ee9d3404c660507edb256e1f8c1eec2
4b52714278057a2c3c62b3827a64121915dcbba4f4c1337e75c22fd538a063de
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_mirror.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_order.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_sphere_picture.py
~~~
