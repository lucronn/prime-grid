# A four-state modular walk recovers sixteen factors

A shared search over the smooth orders of a biased walk found
**16 new composites** among the [4,798,662 eligible Proth labels](proth_eta_shift_extract.md).
The new totals are **4,798,646 eligible**, **440 unresolved special**
and **62,309,778 proven composite**. A second enumeration matched all
126 raw hits. The walk gave proper factors on 43 of 250 small
presieved controls. Even granting every prime factor of this
walk's full asymmetry for free, the modeled prime-density gain is
below 1.209×. [Replay and verified mask](proth_diffusion_walk.py)

## The walk

On a cycle of four positions, stay with probability \(3/4\) and
advance clockwise with probability \(1/4\). Multiply the distribution
after \(e\) steps by \(4^e\) to obtain integer endpoint counts
\[
  A_e(X)=(3+X)^e\bmod (X^4-1).
\]
For any odd modulus, the asymmetry between positions 1 and 3 is
\(S_e=[X]A_e-[X^3]A_e=\Im(3+i)^e\).
Binary powering uses \(O(\log e)\) modular multiplications.
Equivalently \(S_0=0,\ S_1=1,\ S_{e+2}=6S_{e+1}-10S_e\).
This is a Lucas sequence of the type used in Williams' \(p+1\)
method.

For a prime \(q=3\bmod4\), the \(q\)-power map takes \(i\) to
\(-i\). Thus \((3+i)^{q+1}=10\bmod q\). Whenever \(q+1\mid e\),
the walk is reflection symmetric modulo \(q\), so \(q\mid S_e\).
The same argument works for the entire distribution on an
\(r\)-cycle whenever \(r\mid q+1\), since \(X^q=X^{-1}\).
A proper \(\gcd(n,S_e)\) proves compositeness without knowing
the responsible prime.

## A shared projection at the actual exponent

Take \(m=332192807\), \(n_t=1+(2+3t)2^m\), \(0\le t<2^{26}\).
Use the same smooth range as the [earlier binary orbit](proth_eta_artin.md),
now looking at the plus side. The common number of steps is
\[
 E=2^{26}\operatorname{oddpart}(m\operatorname{lcm}(1,\ldots,61))
  =411818320045812173417169933352054240051200.
\]
The search enumerated the divisors \(d\mid E\) with
\(17180787200<q=d-1<2^{40}\). Of 1,221,841 possibilities, 170,190
were prime and 147,964 were 3 modulo 4. Every such prime has at most
one label. Compute \(h=-2^{-m}\bmod q\) as the least nonnegative
residue. A hit requires \(h<3\cdot2^{26}\) and \(h=2\bmod3\), giving
\(t=\lfloor h/3\rfloor\). There were 126 raw pairs, 110 with
\(S_E=0\bmod q\), 16 eligible, zero special. All 16 eligible hits
have \(q=3\bmod4\).

This uses the divisibility theorem to project the 139-bit walk length
onto small primes. The all-primes cutoff is 17,180,787,200.
The new fraction removed is \(16/4798662\), about 0.0003334%.

| Label | Prime divisor \(q\) | \(\nu_2(q+1)\) | \((n_t/q)\bmod q\) | \((S_E/q)\bmod q\) |
|---:|---:|---:|---:|---:|
| 40,748,031 | 17,824,967,159 | 3 | 5138977363 | 12161435548 |
| 23,817,581 | 22,320,266,723 | 2 | 4051528115 | 7810245808 |
| 6,998,130 | 22,501,231,199 | 5 | 12769046235 | 9798971547 |
| 62,344,120 | 24,213,747,199 | 9 | 4890051617 | 578241411 |
| 25,012,921 | 24,297,534,143 | 6 | 3082800283 | 13682531022 |
| 29,265,469 | 28,210,861,799 | 3 | 7988426050 | 11852339967 |
| 30,006,548 | 29,752,613,603 | 2 | 29044480096 | 10230555523 |
| 9,070,414 | 32,174,858,239 | 13 | 21362743722 | 29055475443 |
| 39,043,830 | 33,030,819,799 | 3 | 8156330331 | 30875416076 |
| 17,543,353 | 42,614,576,639 | 9 | 14139380295 | 28794400468 |
| 3,422,013 | 42,901,973,599 | 5 | 36599421759 | 6317871014 |
| 32,166,715 | 45,585,060,863 | 10 | 3715739904 | 26685903843 |
| 23,661,490 | 63,566,432,159 | 5 | 17430827405 | 21478305062 |
| 4,953,998 | 72,734,414,591 | 8 | 22696374171 | 29385784477 |
| 36,100,503 | 126,556,185,599 | 10 | 6901275482 | 58694681957 |
| 8,500,834 | 158,381,336,959 | 7 | 155115622284 | 9386410729 |

The first scan used recursive odd divisors and FLINT primality.
The independent scan split the prime powers into two lists,
selected product intervals by binary search, used deterministic
Miller–Rabin at bases 2, 3, 5, 7, 11 and 13 in this range and solved
the congruence from positive powers. Trial division independently
certified the 16 primes. The last two columns verify exact
multiplicity one. For the walk check the code forms the 8,938-bit
product of \(q^2\) over the 126 raw pairs after discovery. Circular
convolution of four counts gives the same asymmetry modulo that
product as Gaussian integer powering. The joint gcd of the product,
the asymmetry and each of the 16 candidates returned exactly the
listed factor.

The first and second scans used 1.422 and 1.374 CPU seconds
respectively. A one-thread low-priority replay including rebuilding
the prior selection, both scans and the checks used 4.731 CPU seconds.
The function walk_mask() reconstructs the updated mask.

| SHA-256 input | Digest |
|---|---|
| Increasing-\(q\) records, little-endian 32-bit label and 64-bit prime | 76851c79f8fa54c65b3334538cd3da56cb9a66b04dd3b7c899b5d094004f9652 |
| Updated low-bit-first mask | e09838d76fe2d306acda983cef97311140c7125691e25ec4a3bcd45dcb85c842 |

## Direct factor recovery and scaling

On \(n=1+2^a(2+3t)\), \(a=31,61,127,251\), \(0\le t<256\),
remove inputs with factors through 1,024. Among 250 remaining
inputs the direct GCD with \(S_E\) returned 43 proper factors.
The GCD with \(2^E-1\) returned 36, with 26 overlapping labels.
Hence the walk added 17 detections on this sample. The projection
was unnecessary on these small inputs. A separate check used
320 explicit step counts on five moduli.

For a bound on even the full walk, suppose \(q>17180787200\)
divides \(S_E\). In a field containing \(i\) the ratio of the two
conjugates has \(E\)-th power 1. The identity
\[
 \frac{3+i}{3-i}=i\,\frac{2-i}{2+i},\qquad 4\mid E
\]
shows the order \(d\) of \((2+i)/(2-i)\) divides \(E\). It also
divides \(q-1\) or \(q+1\) according as \(i\) lies in the base field
or is conjugated by Frobenius. Such a prime divides
\(\Im(2+i)^d\). This integer is nonzero because the corresponding
ratio \((3+4i)/5\) is not a Gaussian unit and hence cannot be a
root of unity. Its absolute value is at most \(5^{d/2}\).
Since \(5^{29}<2^{68}\), fewer than \(d/29\) primes above \(2^{34}\)
can occur at a fixed order \(d\).

Use the [independent trial-prime selection model](proth_divisor_recurrence.md).
The log of the gain is at most \(\sum_q1/(q-2)\).
With \(R=d/29\) and \(B=17180787200-1\), the two possible
residue classes give at most
\[
 \min\left(\frac{R}{B},
           \frac2B+\frac{2\log(1+Rd/B)}d,
           \frac{2(1+\log R)}{d-3}\right)
\]
at each \(d\ge29\). The second term sums a decreasing integral
after the first possible prime in each class. The third uses
\(q_j-2\ge j(d-3)\) in each class. The replay groups all 47,775,744
divisors of \(E\) by summing floors of 64 times the binary logarithms
of their prime-power parts. Each bin gives lower and upper endpoints
for \(d\) by allowing an error of one unit per prime. Outward
interval evaluation gives total log gain below 0.18928 and gain
below **1.209×**. This limits the modeled benefit of screening
with the full asymmetry at this fixed step count.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_walk.py
~~~
