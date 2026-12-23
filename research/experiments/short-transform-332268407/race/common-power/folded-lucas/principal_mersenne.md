# A shared Lucas–Lehmer calculation and its 114-bit output

Across 8,287,943 prime exponents from 335,544,235 through 500,000,000,
a simultaneous screen found factors of **551,259** Mersenne numbers
(6.65%). All decisions for the tested prime pairs agreed with modular
powering. After also setting aside exponents from the December reports,
**7,736,217** positions remain in this particular calculation.

A single 114-bit residue of the **product of the prime hits** identifies
their exponents if there are at most two. I recovered both exponents
107 and 127 in a small batch, and all 991 injected cases at prize-size
indices. Computing this residue for the actual winners remains open.
The full-width calculation would use about **404 TB per residue**.

[Batch and decoder](principal_mersenne.py) · [Factor screen](principal_mersenne_sieve.py) · [Constructive collision check](principal_mersenne_span.py) · [Companion result for the multiplier three](principal_quarterthree.md)

## Which exponents were checked

The interval starts immediately after the [earlier narrow PrimeNet
sample](proth_recent_research.md). This calculation starts from raw
prime exponents. The 551,259 exclusions include easily found factors
that established search projects can already screen out. They do
not measure additional progress on a deeply sieved GIMPS list.

Let \(M_p=2^p-1\). Every prime divisor q of \(M_p\) has order of
two equal to p, so \(q=2bp+1\) for a positive integer b and
\(q=\pm1\bmod8\). The screen covers every prime divisor below
\(10p+1\). The case \(b=2\) would give 5 modulo eight.
The segmented sieve strikes nonprime p and q using progressions
from primes through \(\lfloor\sqrt{8T+1}\rfloor\), where T is the
upper endpoint. An independent quotient-table count gave
\(\pi(500000000)-\pi(335544234)=26355867-18067924=8287943\).

| b | Prime pairs tested | Factor matches | Example exponent | Example factor |
|---:|---:|---:|---:|---:|
| 1 | 533,039 | 266,893 | 335,545,319 | 671,090,639 |
| 3 | 1,011,393 | 168,469 | 335,544,337 | 2,013,266,023 |
| 4 | 498,980 | 124,688 | 335,544,611 | 2,684,356,889 |

For b equal to one the first test requires p equal to three modulo
four. For three, mark \(q=x^2+27y^2\) with y odd and \(x=\pm2\bmod12\).
For four, mark \(q=x^2+64y^2\) with y odd and \(x=\pm3\bmod8\).
These last two are representation tests for cubic and octic
residuosity in these progressions. All three were checked independently
by evaluating \(2^p\bmod q\) on **every** prime pair, including all
misses. Thus the counts do not require an assumption about the
representation rules. All q fit in 32 bits, so their modular products
fit in unsigned 64 bits. In total 8,791 exponents have multiple matches.

The [December 17 reconstruction](../../cofactor/reuse/refresh-20261217/proof.md)
and the accompanying factor report supplied 476 distinct in-range
exponents, nine also removed here. All 476 were set aside regardless
of the available result type. The SHA-256 of the remaining exponents
as increasing little-endian unsigned 32-bit integers is
7b276ebba42bf3f31abeeee211189445fd9ee4d02b773c8545b02264536d00c2.

## One shared power chain

For any nonempty subset I of the interval take
\(a=\min I,\ t=\max I,\ P=\prod_{p\in I} M_p\). In this interval
\(t\le2a-2\). Define \(L_0=4,\ L_{j+1}=L_j^2-2\). Then
\[
 G=\frac{\gcd(P,L_t-2)}{\gcd(P,L_{a-1}-2)}
   =\prod_{\substack{p\in I\\M_p\ {\rm prime}}} M_p.
\]
Indeed \(L_{j+1}-2=(L_j-2)L_{j-1}^2\) for \(j\ge1\).
Any odd prime dividing \(L_{a-1}-2\) remains at trace two and never
divides a later added factor. Its multiplicity therefore cancels.
The additional factors have indices \(i=a-2,\ldots,t-2\).

At an odd prime q dividing \(L_i\), take a root z of
\(z^2-4z+1\) over a field of degree at most two. The trace
\(z^{2^i}+z^{-2^i}=0\) forces order \(2^{i+2}\), and Frobenius
either fixes or inverts z. Thus \(q=\pm1\bmod 2^a\).
If q divides \(M_p\), the complementary factor has the opposite
residue modulo \(2^a\). A proper split would force
\(M_p\ge(2^a-1)^2>2^{2a-2}-1\), impossible. At prime \(M_p\)
the Lucas–Lehmer congruence gives \(L_{p-2}=0\bmod M_p\).
This proves the equality. It also handles auxiliary composite
exponents used to test cancellation.

The replay checked 288 batches with 3,267 exponent occurrences,
including 363 prime hits, against individual Lucas–Lehmer tests
and FLINT primality. An extra test on exponents 15, 17, 19, 21,
23, 25 and 27 canceled an early GCD of 5,980,303, including a factor
of 49, leaving \(M_{17}M_{19}\).

| Lower endpoint | Labels | Shared CPU ms | Individual CPU ms |
|---:|---:|---:|---:|
| 32 | 7 | 0.014 | 0.037 |
| 64 | 12 | 0.059 | 0.132 |
| 128 | 23 | 0.820 | 0.629 |
| 256 | 43 | 12.574 | 3.045 |

These are medians of three runs. The arithmetic becomes more
expensive with the width of P. The sum of the remaining exponents
is 3,230,021,673,247,929. Using \(p-1<\log_2 M_p<p\) gives
403.75 decimal TB for a residue. With one full write per iteration
at 320 GB/s over 500 million steps, writes alone would take about
20,005 years. This particular implementation is impractical.

## Decode one short residue

Let Q be 10881549608581772083833628856201380. This is the product
of 4, the prime 754,974,721 and the eight second entries below.
Use \(G\bmod4\) for the parity of the number of hits.

| Period r used | Divisor of \(2^r-1\) | Unordered pairs checked |
|---:|---:|---:|
| 4 | 5 | 3 |
| 5 | 31 | 10 |
| 7 | 127 | 21 |
| 9 | 73 | 21 |
| 11 | 2,047 | 55 |
| 13 | 8,191 | 78 |
| 58 | 65,077 | 406 |
| 73 | 2,298,041 | 2,628 |

Every candidate exponent is a unit modulo each r. Exhaustion
verifies that each listed modulus identifies the unordered pair
of unit residues from the product of their two Mersenne values,
including equal residues. Single residues are unique too.
The least common multiple of the periods is 381,441,060,
exceeding twice the interval width. Hence the Chinese remainder
theorem determines the exact sum S for two exponents. At most
256 orientations remain to check.

In the extra field, two is of order 188,743,680, larger than
the interval width. For a pair \(p,p'\) we now know
\(2^p2^{p'}=2^S\) and \(2^p+2^{p'}=2^S+1-G\).
The sum and product determine the unordered field elements,
then the exponents uniquely. The code checks the orientations
directly. The empty product is one. A pair producing one would
have a member whose power of two equals one in the extra field,
impossible for a prime exponent larger than the order.

For 101 through 200 the shared answer gave the 114-bit residue
3466188014249745471145952221582309 and the exponents 107 and 127.
The 991 injected subsets from 44 real prime exponents had zero,
one or two positions. They test the decoder alone. With more than
two hits, any decoded suggestion would still need an individual
Lucas–Lehmer proof and independent verification.

## Why reducing the input first loses the answer

I computed \(P\bmod Q\) for the 7,736,217 remaining exponents in
0.1751 CPU seconds using the periods and a split table of powers
for the extra field. Its value is 3934244921263205292323208006076911.
A disjoint set of **3,019 proven composite** Mersenne numbers in
the original interval gives this exact same input residue. Another
3,019 give its inverse.

More generally, a pool of 6,047 of the proven composites can
realize **every unit modulo Q** by selecting distinct inputs.
To check this, factor the unit group into successive quotients.
A block represents a ratio of the products of two disjoint sets,
with either set available as its contribution. Begin with
singletons divided by one. At each layer, reserve a small disjoint
collection whose subset products reach the entire quotient.
Pair unused blocks with identical images and divide each pair.
The doubled blocks lie in the kernel and can serve the next layer.
The replay verifies every entry of each subset table again with
ordinary modular powers of two and direct products.

| Exponents per block | Blocks reserved | Quotient size |
|---:|---:|---:|
| 1 | 25 | 15,488 |
| 2 | 21 | 63,916 |
| 4 | 17 | 8,190 |
| 8 | 17 | 9,072 |
| 16 | 15 | 2,920 |
| 32 | 19 | 23,610 |
| 64 | 15 | 4,096 |
| 128 | 15 | 4,096 |
| 256 | 8 | 45 |

The quotient sizes multiply to \(\varphi(Q)\). Taking all
denominator sets as the starting product, changing a block choice
multiplies that product by its ratio. Successive layers reach any
requested unit while preserving the previous projections.

If any exponent in the remaining list wins, its singleton input
projection can therefore be reproduced by a composite-only subset.
The latter gives \(G=1\), while the singleton gives \(G=3\bmod4\).
Thus a general rule taking only \(P\bmod Q\) cannot recover the
prime product for arbitrary subsets of the raw interval when a hit
exists. This argument allows varying the subset and using the
screened-out factors. It leaves open a computation exploiting the
specific remaining set or the Lucas recurrence directly.

## Discovery budget

As a sensitivity calculation use independent coarse Wagstaff
weights \(u_p=e^\gamma\log(p)/(p\log2)\) on the remaining prime
exponents. This applies the unscreened weight to the surviving
positions without recalibration. The family is deterministic and
the model has no guarantee on this interval. With
\(z=\prod(1-u_p)\), \(v_p=u_p/(1-u_p)\), the probabilities of
one and two hits are \(z\sum v_p\) and
\(z((\sum v_p)^2-\sum v_p^2)/2\). They came to 36.7523% and
17.5790%, respectively. The **54.3314%** total assumes the exact
output word is already available. It measures what a cheap
projection would be worth. The calculated input word conveys
no such discovery probability. [Heuristic background](https://t5k.org/mersenne/heuristic.html)

The last single-thread replay of the screen, input projection and
spanning check used 2.43 CPU seconds and peaked below 293 MB.
The batch verification and decoder replay used 1.51 CPU seconds.
Development runs were additional. No GPU or Colab sessions were used.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_span.py
~~~
