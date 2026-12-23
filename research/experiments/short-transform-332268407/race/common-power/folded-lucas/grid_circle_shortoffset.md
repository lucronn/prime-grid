# Reusing one sieve across randomly translated prime grids

A single **6,524,294-position mask** works for every translation below.
It keeps the spacing of the original [Proth diagonal](proth_eta.md).
The [Gaussian parity bit](grid_circle_offset.md) retains every prime.
For a uniformly drawn translation the probability that **any composite**
among all 6,524,294 positions passes the bit is below
**\(1.354\times10^{-8}\)**. This bound uses the Brun–Titchmarsh inequality
on the prime cofactor. The common sieve stops at \(2^{25}\) and can be
reused for every batch. Each finalist needs a base-three Proth test.

The [replay](grid_circle_shortoffset.py) verifies both earlier masks
are subsets of the common one. Computing the Gaussian parity bits at
prize size remains the main obstacle. The bound concerns false positives
and gives no lower bound on the number of primes.

## Preserve all small residues

Set
\[
 E=332192807,\quad T=2^{26},\quad Y=2^{25},\quad
 m=170000001,\quad b=112000000,\quad B=E+28,\quad
 M=\prod_{5\le q\le Y,\ q\text{ prime}}q,\quad A=3M\,2^m.
\]
Draw a single uniform integer \(0\le H<2^b\) for a batch. Use
\[
 n_t(H)=1+(2+3t)2^E+AH,\qquad 0\le t<T .
\]
For every prime through Y the residues equal the original ones at
\(H=0\). Every distance \(n_{t+j}-n_t=3j2^E\) is preserved.
The mask excludes exactly the union of the classes
\(3t\equiv-2-2^{-E}\pmod q\) for primes \(5\le q\le Y\).
Its packed little-endian SHA-256 is
**5a5bdf766692e0a3f0807f50ec4710854e20d5b1659ea634d53f6930af152942**.

For each of the 2,063,687 primes the replay checks the root by a
second, positive modular power. Summing their bit lengths bounds
\(M<2^{49323713}\), so \(AH<2^E\). The first surviving t is 9.
Every surviving entry is between \(2^{E+4}\) and \(2^B\), hence has
100,000,001 to 100,000,008 digits. All are 17 modulo 24 and
\(n_t<2^{2m}\). The full power of two in \(n_t-1\) exceeds
\(\sqrt{n_t}\), making \(3^{(n_t-1)/2}=-1\bmod n_t\) necessary and
sufficient for primality here.

Both the [stored mask through \(2^{28}\)](proth_eta.md) and the
[latest mask](grid_straight_runs.md) can directly select positions.
An original exclusion by a prime above Y can disappear under translation.
Using a tighter old mask therefore intentionally skips some potential
primes in the new batch.

## Bounding parity hits on composites

The bit is the parity of the positive representations \(x^2+y^2=n\)
with x odd. Equivalently take the coefficient at
\((2+3t)2^{E-3}+AH/8\) in
\[
 \left(\sum_{a\ge0}z^{a(a+1)/2}\right)
 \left(\sum_{j>0}z^{2j^2}\right)\pmod2 .
\]
By the [ideal count](grid_circle_score.md), a composite passing the bit
must be \(p h^2\) for a prime p with \(h>1\). Every prime dividing h
exceeds Y. Fix an eligible t and sum over three ranges of h.

**Small h.** For \(1<h\le2^{128}\), the divisibility
\(h^2\mid n_t(H)\) specifies one class of H modulo \(h^2\), since
\(\gcd(h,A)=1\). There are L representatives, where
\[
 2^{b-257}\le L,\qquad L/2^b\le h^{-2}+2^{-b}.
\]
The possible cofactors \(n_t(H)/h^2\) form L consecutive terms of one
reduced progression modulo A. All lie in an interval of length AL
beginning immediately before its first term. The Brun–Titchmarsh
inequality bounds the number of primes there by
\(2AL/(\varphi(A)\log L)\).
[Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708)

The replay bounds \(30.82099<A/\varphi(A)<30.95078\). For each prime
\(q\ge5\) use the midpoint and trapezoid bounds on
\(\int_{q-1}^q dx/x\), rounding the rational endpoints outward at
scale \(2^{40}\). The factors for 2 and 3 give 3 exactly. From the
[prime tail estimate](grid_circle_offset.md),
\(\sum_{q>Y,\ q\text{ prime}}q^{-2}\le u=1.51012/(Y\log Y)\).
Ordered products of these primes give a geometric upper bound for
the sum of \(h^{-2}\) over all relevant h. Thus the small range costs
at most
\[
 \frac{62}{(b-257)\log 2}
 \left(\frac{u}{1-u}+2^{128-b}\right).
\]

**Middle h.** Put \(d=110730946\). For \(2^{128}<h\le2^d\), simply
sum \(h^{-2}+2^{-b}\) over integers for an upper bound of
\(2^{-128}+2^{d-b}\).

**Large h.** If \(h>2^d\), then \(p<2^{B-2d}\). For each possible
odd p, the congruence \(h^2=p^{-1}\bmod 2^m\) has at most four
classes. Since \(h<2^{B/2}<2^m\), at most four h are possible.
Each pair gives at most one H. This costs at most \(2^{B+2-2d-b}\).

Adding the three bounds and multiplying by 6,524,294 gives
\(1.353253\times10^{-8}\) rounded up, below \(2^{-26}\). No independence
across positions is needed. The draw of H precedes any selection based
on the translated numbers.

The 14,000,000 random bytes remain significant. In this particular
counting argument the larger of \(2^{d-b}\) and \(2^{B+2-2d-b}\)
is always at least \(2^{(B+2)/3-b}\). Even to bring that expression
below one needs at least 110,730,946 bits. A guarantee with 30 to
200 bits would require a stronger argument.

## How many positions to keep

For planning only, assume independent prime events with probability
\((A/\varphi(A))/\log n_t(H)\). The two endpoints below use the proved
bounds on the product and input size within that model.

| Selection applied to translated numbers | Positions | Modeled chance of a prime |
|---|---:|---:|
| Entire common mask | 6,524,294 | 58.24–58.40% |
| Original stored mask through \(2^{28}\) | 5,827,164 | 54.15–54.31% |
| Original latest mask | 4,790,479 | 47.33–47.48% |

Using the lower density in this model gives 5,178,388 individual
primality tests for a median discovery. The gain sought here requires
a fast way to read the shared coefficient progression. The
[explicit circle sweep](grid_octic_circle.md) still has exponential
cost.

## Small controls and reuse

Each small control enumerated every offset and checked the complete
mask before counting Gaussian points by direct integer square roots.
FLINT and the Proth test agreed on every position.

| E | m | b | T | Y | Visits | Retained | Primes | Odd counts before sieve | Extra odd counts after sieve |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 9 | 3 | 4 | 5 | 32 | 24 | 9 | 9 | 0 |
| 17 | 13 | 5 | 32 | 7 | 1,024 | 672 | 177 | 201 | 11 |
| 21 | 15 | 4 | 16 | 11 | 256 | 128 | 31 | 39 | 0 |

~~~python
from grid_circle_shortoffset import common_mask

raw = common_mask()  # Low bit first, indexed by t.
assert int.from_bytes(raw, "little").bit_count() == 6_524_294
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_shortoffset.py
~~~
