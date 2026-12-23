# Two prime positions from a 92-bit residue

For the [ternary grid](grid_parallel_pellternary.md), take
\(s=332192932,\ t=2^{26}-1,\ A=2^s3^t\) and
\(n_j=1+2^s3^j\) for \(1\le j\le t\). Write \(k=t-j\).
Given a count of zero, one or two primes, the [decoder](grid_parallel_pellcode.py)
recovers their k values from
\[
 y=\sum_{j:\ n_j\ {\rm prime}}3^{t-j}\pmod M,\qquad
 M=2705851605922922914507143041 .
\]
It tries at most 32 ways to match the two positions across five small
tables. The result is deterministic throughout the grid. Obtaining y
by ordinary rounding at the target size remains open.

## How the residue enters the rounded expression

Put \(\Delta=B_{A/2}-B_A\) for ordinary Bernoulli numbers.
By von Staudt–Clausen, \(\Delta=J+\sum 1/n_j\) for an integer J,
where the sum runs over prime labels. Indeed, the predecessors dividing
A and missing from the divisors of \(A/2\) are exactly \(2^s3^j\)
with \(0\le j\le t\). At zero the label is divisible by 17 since
\(s/4\) is odd.

For \(W=\lambda A+w\) divisible by M, take \(|\lambda|\le2^{24}\)
and \(|w|\le2^{116}\). With \(a=3^{t-j}\) we have \(A=a(n_j-1)\),
so
\[
 W/n_j=\lambda a+(w-\lambda a)/n_j .
\]
Since \(3^5<2^8\), we have \(a<2^{107374183}\). The absolute
corrections sum to less than
\(2^{26+107374208-s}=2^{-224818698}\). Hence
\[
 \left\lfloor W\Delta+\tfrac12\right\rfloor
     \equiv \lambda y\pmod M .
\]
The address alone uses \(\lambda=1,\ w=-(A\bmod M)\). The
[116-bit expression](grid_parallel_pellternary.md) combines this
with the count. For a multiplier coprime to M, multiply the address
residue by its inverse before calling the decoder.

## Five local tables

Each row gives a prime p and the period r of powers of three modulo p.
For \(0\le i<r\) put \(v_i=3^i\bmod p\). The replay checks
\(3^r=1\bmod p\) and verifies that the union of zero, all \(v_i\),
and all \(v_i+v_j\bmod p\) with \(i\le j\) has exactly
\(1+r+r(r+1)/2\) elements. Thus each residue in the table gives
its unique local addresses, even when their residues coincide.

| p | r | Pairs checked |
|---:|---:|---:|
| 13 | 3 | 6 |
| 739,861 | 295 | 43,660 |
| 24,169 | 53 | 1,431 |
| 762,239 | 173 | 15,051 |
| 1,871 | 17 | 153 |

The five periods are pairwise coprime. Their product
\(L=137947605\) exceeds \(2t\). For a single hit, Chinese remaindering
gives its exact address. For two hits x and z it gives the **integer**
sum \(h=x+z\), since the sum is known modulo each r and
\(0\le h<2t\). Choose one address per table, recover x by the same
remainder calculation, and set \(z=h-x\). Keep only
\(0\le x\le z<t\) and check the original residue modulo M.
The true pair occurs in these \(2^5\) choices.

## Why the sixth prime removes every ambiguous pairing

The modulus M is the product of the five table primes and
\(q=8161817\). The period of three modulo q is
\(d=q-1=2^3\cdot13\cdot78479\). The replay verifies primality of
q and 78,479 and checks \(3^{d/p}\bmod q\) for \(p=2,13,78479\),
giving respectively 8,161,816, 3,095,375 and 5,033,679. This proves
the full period.

Every surviving pair gives the same sum \(3^x+3^z\bmod q\)
and the same product \(3^h\bmod q\). The two powers are the roots
of the same monic quadratic over the field, counted with multiplicity.
Therefore the unordered pair of exponents modulo d is fixed.
In particular xz is fixed modulo d and also modulo L by the five
tables. The two moduli are coprime and
\[
 Ld=1125902969650680 >
 \left\lfloor t^2/4\right\rfloor=1125899873288192 .
\]
For \(h\le t\), the product lies in \([0,h^2/4]\).
For \(h>t\), it lies in \([t(h-t),h^2/4]\), an interval of
length \((2t-h)^2/4\). Both intervals are shorter than Ld, so the
integer product is unique. The integer sum and product determine the
unordered pair. The program checks the residue directly, with no
root extraction or factorization during decoding.

## Checks

The replay checks all 60,301 local pairs and 1,206 synthetic cases at
the target width, including the two endpoints and equal addresses.
For each r the pairs \((0,r+L/r)\) and \((r,L/r)\) agree in all
five small tables. The sixth prime distinguishes them in all five
examples. These tests use supplied positions.

For small grids the replay computes \(\Delta\) exactly with FLINT
and compares the locations with direct primality checks. Since
\(A<M\) here, it tests the single-round expression with the first
table modulus 13. It also feeds
\(\operatorname{round}(A\Delta)-A\operatorname{round}(\Delta)\)
through the full decoder. This latter difference equals the sum of
powers exactly on these examples, as checked by direct comparison.

| s | t | Prime addresses k | Single-round result modulo 13 |
|---:|---:|---|---:|
| 5 | 3 | 2 | 9 |
| 6 | 2 | 0, 1 | 4 |
| 7 | 3 | 0, 1 | 4 |
| 9 | 2 | None | 0 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_parallel_pellcode.py
~~~
