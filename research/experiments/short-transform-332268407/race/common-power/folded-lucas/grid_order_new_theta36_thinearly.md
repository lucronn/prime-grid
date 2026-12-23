# Two strike classes for thin norm candidates

A progression of 45 million full-size multipliers had **7,494,789
certified composites** through \(2^{24}\). The remaining **37,505,211**
are unresolved. This uses the same \(Q\) and known positive pair as
the [thin family](grid_order_new_theta36_thinpair.md) with different
multipliers. It saves 16.6551% of the candidate tests on this progression.
The long modular power still dominates the proposed prime test.
[Single-thread replay](grid_order_new_theta36_thinearly.py)

For a separate check on the original 56-bit multipliers, the first
4,096 split primes above \(2^{20}\), ending at 1,162,807, excluded six
of the first 1,024 positions. The zero-based indices were 206, 214,
662, 667, 686 and 969. A direct gcd with the combined screen product
gave the same six. The table below applies to the new progression.

## One arithmetic progression

Let \(R\) be the product of all primes congruent to one modulo three
through \(2^{20}\). Use
\[
 e=104318760,\quad Q=3^eR,\quad H=12Q^2,\quad B=90000000,\qquad
 b_i=1+2Bi,\quad n_i=1+H b_i^2,\qquad 0\le i<45000000 .
\]
All multipliers are coprime to 30. Interval logarithms place the labels
between \(2^{332192810}\) and \(3^{4e}\), with 100,000,001 through
100,000,033 decimal digits. The pair \((1,Qb_i)\) ensures every
prime divisor p is one modulo three, since \(6Qb_i\) squares to
\(-3\) modulo p and two and three never divide \(n_i\).
All possible divisors through \(2^{20}\) already divide Q.

At a larger prime p congruent to one modulo three, take a nontrivial
cube root of unity \(\omega\bmod p\). It is obtained by raising
successive small bases to \((p-1)/3\) until the result differs from
one. Since \((2\omega+1)^2=-3\bmod p\), the entire screen at p is
\[
 p\mid n_i\quad\Longleftrightarrow\quad
 i\equiv \big(\pm(2\omega+1)-6Q\big)(12BQ)^{-1}\pmod p .
\]
The two roots are distinct and the denominator is a unit because
the prime divisors of B are two, three and five. A remainder tree
computes \(R\bmod p\) and \(3^e\bmod p\) uses a 27-bit exponent.
Each root gives a strided write into the position mask.

| Cutoff | Additional split primes since \(2^{20}\) | Strikes with repeats | Unique exclusions | Unresolved |
|---:|---:|---:|---:|---:|
| \(2^{21}\) | 36,747 | 2,192,043 | 2,139,433 | 42,860,567 |
| \(2^{22}\) | 106,882 | 4,284,204 | 4,087,088 | 40,912,912 |
| \(2^{23}\) | 240,947 | 6,283,633 | 5,865,221 | 39,134,779 |
| \(2^{24}\) | 497,771 | 8,198,268 | 7,494,789 | 37,505,211 |

The checked replay took 5.989 CPU seconds. Two prime sieves agreed
on the list. An independent FLINT remainder tree reduced \(R^2\) at
every prime and matched the squared GMP residues. Substitution in
the original norm verified both roots at every prime. Two runs gave
the same SHA-256 for the mask, one byte per position with one for
unresolved, 0adc31d834bfdd4283b4473c2dc0d67b03a3019cb7a561d26a0e02194befe303.

## Does the progression remove unusually many candidates?

The screen left **263 more** candidates than the 37,504,948.25 expected
if each prime independently strikes two uniform distinct residue classes.
The difference is 0.3225 reference standard deviations. The progression
does useful exact screening at a rate consistent with the two classes
available at each prime. This comparison measures the number surviving,
and provides no estimate of how many survivors are prime.

For \(m=45000000\), put
\[
 a=\prod_p (p-2)/p,\qquad d=\prod_p\frac{(p-2)(p-3)}{p(p-1)}
\]
over the 497,771 additional split primes. A position survives with
probability a. Two positions with different residues at every prime
survive together with probability d. If they agree modulo p, multiply
d by \((p-1)/(p-3)\). Two distinct positions can agree at most once
because the product of any two of these primes exceeds m.
With \(k_p=\lfloor(m-1)/p\rfloor\), the variance of the number left is
\[
 ma+d\left[m(m-1)+2\sum_p\frac{k_p(2m-p(k_p+1))}{p-3}\right]-(ma)^2.
\]
The square root is 814.7766. The replay encloses the products with
outward rounding and checks the formula against all 210 ways of
striking two classes each modulo 5 and 7 on 23 positions. The actual
strikes come from a fixed polynomial. Randomizing them here supplies
a reference for comparison.

## Prime test and address

For any subset form \(M=\prod n_i\) over its positions and compute
\[
 Z=5^{4Q^2}\bmod M,\qquad z_i=Z^{b_i^2}\bmod n_i.
\]
The corrections have at most 106 bits. At a prime label, the
[cubic reciprocity test](grid_eisenstein_slice.md#why-the-same-two-residues-detect-every-prime)
makes \(z_i\) a primitive cube root since \(5\nmid2Qb_i\). Conversely,
if \(z_i^2+z_i+1\equiv0\bmod n_i\), every prime divisor p has
\(3^{2e+1}\mid p-1\) by the order of five. Two such divisors would
exceed the size bound. Hence this is an exact test. The first common
power remains hundreds of millions of bits long.

Let G be the product of the selected prime labels. The integer
\[
 s=((G-1)/H)\bmod3^{84}=\sum_{i:\,n_i\text{ selected prime}} b_i^2
\]
is exact, as \(3^{84}\mid H\) and \(45000000\max_i b_i^2<3^{84}\).
Its remainder modulo \(4B\) gives the exact prime count k. For
\(k\le2\), dividing \(\lfloor s/(4B)\rfloor\) by B gives quotient
\(\sum i^2\) and remainder \(\sum i\). For two positions the square
of their difference is \(2\sum i^2-(\sum i)^2\). Larger counts are
detected explicitly. The modulus has 134 bits. This word offers
no benefit over retaining the individual outcomes when they are
already available.

The reduced controls compared the local strikes against direct
divisibility and the common power with corrections against FLINT on
384 labels, of which three were prime. The decoder also passed
1,005 planted sets of zero through four positions. The full-size
work comprised only the screen and size bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_thinearly.py
~~~
