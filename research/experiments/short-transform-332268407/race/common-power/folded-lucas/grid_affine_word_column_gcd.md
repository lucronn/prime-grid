# Column gcds and repeated divisors of the shift grid

The exact gcd across the 81 rows of each [shift grid](grid_affine_word_shifts.md)
column is **1 for even k** and **65,537 for odd k**. A single shared
divisor can therefore eliminate only the odd columns on this full grid.

The [period search](grid_affine_word_column_gcd.py) found four primes
above the original \(2^{23}\) cutoff that divide some even-column
label and repeat within 608 columns. They eliminate **9,239 distinct
additional candidates** from the original 8,924,558 survivors, leaving
8,915,319. These counts use the original mask independently. The
[extended sieve](grid_affine_word_bands.md) includes all four primes.

## The exact common divisor

Use \(D=2^{24}\), \(n_{b,k}=1+b^D2^{16k}\) and write \(b_u=2^h u\)
for the unique row with odd part u. Let H divide all labels in one
column. All the \(b_u^D\) are the same unit modulo H. Eight rows satisfy
the integer identity
\[
 b_{493} b_{31}^3 b_{1001} b_{1015}^2
 =2 b_7^2 b_{899}^3 b_{455} b_{935}.
\]
Each side has seven row factors. Raising to D and cancelling those factors
gives \(2^D=1\bmod H\). Now all \(u^D\) are equal modulo H. Comparing
899 with 31 gives \(29^D=1\). Comparing 1015 with 7 gives \(5^D=1\),
since \(1015=7\cdot5\cdot29\).

The first gcd in the table uses the exact powers. Each subsequent line
takes the gcd of the previous bound with a new expression evaluated
modulo that bound.

| Expression | Upper bound divisible by H |
|---|---:|
| \(\gcd(2^D-1,5^D-1)\) | 92,377,836,085,730,030,259 |
| \(29^D-1\) | 550,614,807,219 |
| \(31^D-7^D\) | 858,993,459 |
| \(935^D-7^D\) | 50,529,027 |

The last number is \(3\cdot257\cdot65537\). All 81 rows have
\(b^D=1\) modulo each of the three primes. The multiplier \(2^{16}\)
is 1 modulo 3 and 257, and \(-1\) modulo 65,537. This proves the
claim, including the absence of higher powers of 65,537.

## Exhausting the short periods

Number the even columns \(k=2j\), and set \(x=2^{32}\). If a prime
\(p>2^{23}\) divides a label in row b, the positions it strikes in
that row repeat with j-period \(t=\operatorname{ord}_p(x)\). Hence
\(p\mid\Phi_t(x)\). Raising \(b^D x^j=-1\bmod p\) to t gives
\(u^{Dt}=(-1)^t\bmod p\), since \(32\mid D\) and \(x^t=1\bmod p\).
Every such p divides
\[
 M_{t,u}=\gcd\bigl(\Phi_t(x),u^{Dt}-(-1)^t\bigr).
\]

For each \(1\le t\le304\), construct \(\Phi_t(x)\) by removing the
cyclotomic terms of proper divisors of t from \(x^t-1\). These integers
are at most 9,728 bits. For every row with \(M_{t,u}>2^{23}\), compute
\(\gcd(M_{t,u},1+b^Dx^j)\) for \(1\le j\le t\) by modular arithmetic.
The replay checks that every composite gcd above the cutoff is smaller
than \(385\cdot2^{23}\). Every prime divisor of an even-column label
is 1 modulo 128 by the [order condition](grid_affine_word_shifts.md#an-exact-spacing-rule).
The only prime of this form below 385 is 257, already excluded.
Consequently each composite gcd has all prime factors below the cutoff.
For each resulting prime, the replay verifies the shortest period and
independently checks every even position in one period across all rows.

| Prime | k-period | Rows | Raw positions | Newly excluded | First previously active \((b,k)\) |
|---:|---:|---:|---:|---:|---|
| 12,451,841 | 608 | 16 | 13,802 | 8,039 | (917504, 1392) |
| 41,799,169 | 564 | 1 | 929 | 304 | (1014784, 1462) |
| 62,472,961 | 408 | 1 | 1,285 | 0 | Already excluded |
| 63,766,529 | 512 | 1 | 1,024 | 896 | (996352, 768) |

On row 917504, \(p=12451841\) covers exactly \(k=176\bmod608\).
There are 863 positions and 496 were active. At row 1009664, all
\(k=84\bmod408\) also have divisor 769. Thus the shortest recurring
k-period for any new hit is 512. The period search took 1.85 CPU
seconds in one run, excluding the original sieve, common gcd and
independent verification.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_column_gcd.py
~~~
