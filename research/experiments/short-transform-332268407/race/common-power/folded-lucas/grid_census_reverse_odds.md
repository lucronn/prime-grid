# How many composites fail a reverse Lucas step?

Of **203 completely listed Cunningham composites**, exactly **162**
lack a solution to \(x^2=2+2^{(p+1)/2}\bmod M_p\). The other 41 have
explicit solutions verified modulo the full product. Two composites
still have witnesses of order 128. None reaches 256.

Among **3,212 prize-size GIMPS composites**, published divisors exclude
1,801 at this first test and all 3,212 by order \(2^{16}\).
These are retrospective counts. On a fresh input the standard prime
square-root formula, checked by squaring, already costs one more
squaring than a full Lucas–Lehmer test.
[Replay](grid_census_reverse_odds.py) · [Archived factor sources](orbit_product.md)

## What the order means

For an odd prime exponent \(p\), write \(M_p=2^p-1\) and
\(F(x)=x^2-2\). Set \(x_2=0\), \(x_3=2^{(p+1)/2}\bmod M_p\).
The latter comes for free because \(x_3^2=2\bmod M_p\).
For \(4\le h\le p\) ask for a chain \(F(x_j)=x_{j-1}\) through \(j=h\).
The exact criterion is
\[
 \text{a chain exists}\quad\Longleftrightarrow\quad
 q\equiv 1\ \text{or}\ -1\bmod 2^h
 \quad\text{for every prime }q\mid M_p .
\]

At a prime divisor write \(x_h=z+z^{-1}\). Each step squares \(z\),
so reaching zero after \(h-2\) steps forces its order to be \(2^h\).
Frobenius fixes or inverts \(z\). Conversely the prescribed \(x_3\)
is the trace of an order-eight element. It lies in the split group
of order \(q-1\) or the norm-one group of order \(q+1\), whichever is
divisible by eight. Under the congruence, this cyclic group contains
a \(2^{h-3}\)-th root of the prescribed element. Its trace supplies
the requested chain. At each step the new root is nonzero modulo \(q\),
so simple lifting works through every prime power. CRT combines them.
[Reverse witness model](../../cofactor/reuse/transfer/reverse.md)

For a negative certificate, **any divisor** outside both classes
suffices, since products of residues in the two classes remain there.
For \(h=4\), the local Legendre symbol of \(2+x_3\) is positive for
\(q=\pm1\bmod16\) and negative for \(q=\pm7\bmod16\).
The latter occur with even total multiplicity since \(M_p=-1\bmod16\)
for \(p\ge5\). Thus the whole-input Jacobi symbol is always positive.
[Earlier character analysis](../../cofactor/reuse/transfer/characters.md)

## Independent checks

Each entry is the count **still possible** at the indicated order.
The complete column uses a constructed full-modulus chain for each
positive result and a verified blocking divisor at the next level.
For partial records, only the known divisors are tested. The two
rightmost columns include just those GIMPS factors with bit length
above the stated cutoff and group them by exponent.

| \(h\) | Order | Complete | Partial | Prize size | Above 76 | Above 84 |
|---:|---:|---:|---:|---:|---:|---:|
| Inputs | | 203 | 21 | 3,212 | 169 | 53 |
| 4 | 16 | 41 | 7 | 1,411 | 86 | 29 |
| 5 | 32 | 12 | 2 | 702 | 53 | 19 |
| 6 | 64 | 5 | 2 | 327 | 27 | 9 |
| 7 | 128 | 2 | 1 | 168 | 13 | 5 |
| 8 | 256 | 0 | 1 | 88 | 9 | 4 |
| 9 | 512 | 0 | 1 | 52 | 4 | 2 |
| 10 | 1,024 | 0 | 0 | 22 | 1 | 1 |
| 11 | 2,048 | 0 | 0 | 13 | 1 | 1 |
| 12 | 4,096 | 0 | 0 | 7 | 1 | 1 |
| 13 | 8,192 | 0 | 0 | 3 | 1 | 1 |
| 14 | 16,384 | 0 | 0 | 1 | 0 | 0 |
| 15 | 32,768 | 0 | 0 | 1 | 0 | 0 |
| 16 | 65,536 | 0 | 0 | 0 | 0 | 0 |

The complete and partial records cover odd prime exponents through
1,499, excluding the 14 Mersenne primes verified by Lucas–Lehmer.
The replay checks 60 reverse steps by direct squaring modulo complete
composites. The two deepest are \(p=373,919\). The longest unresolved
partial record is \(p=1429\). The prize-size replay proves primality
and verifies divisibility for 3,895 published factors, then constructs
3,852 local reverse steps and checks each first failure by Euler's
criterion. The last blocking factor is \(q=670138367\) at
\(p=335069183\), with \(v_2(q+1)=15\).
[Cunningham Table 2−](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt) · [Pinned table reader](grid_census_conic.py)

### How additional factors change the answer

Among the 203 complete composites, 113 smallest factors permit order
16, while only 41 full products do. Among the 524 prize-size inputs
with multiple published factors, the same comparison falls from
273 to 113. At order 256 it falls from 11 to zero.

A separate historical GIMPS archive contains one listed divisor for
each of 56,291 exponents between 1,500 and one million. Six of those
divisors permit order 65,536. Fresh PrimeNet reports supplied the
following independent checks. Every displayed divisor was verified
directly by modular powering, and every listed depth through 16 was
checked using local roots.
[Historical archive](https://download.mersenne.ca/gimps_archive/archived_data) · [Local decoder provenance](../../cofactor/reuse/alternate/audit.py)

| \(p\) | Historical divisor | Its maximum \(h\) | Additional blocking divisor | Its maximum \(h\) |
|---:|---:|---:|---:|---:|
| [48,571](https://www.mersenne.org/report_factors/?exp_lo=48571&exp_hi=48571&txt=1) | 13697023 | 16 | 166636221097 | 3 |
| [54,767](https://www.mersenne.org/report_factors/?exp_lo=54767&exp_hi=54767&txt=1) | 194641919 | 17 | 3074071711 | 5 |
| [67,631](https://www.mersenne.org/report_factors/?exp_lo=67631&exp_hi=67631&txt=1) | 77628950380543 | 16 | Unresolved | |
| [218,453](https://www.mersenne.org/report_factors/?exp_lo=218453&exp_hi=218453&txt=1) | 1310719 | 18 | 3058343 | 3 |
| [232,591](https://www.mersenne.org/report_factors/?exp_lo=232591&exp_hi=232591&txt=1) | 15243083777 | 16 | 59116203102161 | 4 |
| [741,493](https://www.mersenne.org/report_factors/?exp_lo=741493&exp_hi=741493&txt=1) | 51904511 | 19 | 18963935118698627070263 | 3 |

Five apparent passes disappear. For \(p=67631\), the listed divisor
rules out \(h=17\). Its full-modulus status at \(h=16\) remains open.
A general deterministic certificate in this setting uses a depth
of roughly \(p/4\). [Quarter-length certificate](../../cofactor/reuse/transfer/quarter.md)

## What a fresh candidate costs

Put \(A=2+x_3\). If \(M_p\) is prime and \(p\ge5\), Euler's criterion
makes \(A^{(M_p+1)/4}=A^{2^{p-2}}\) a square root of \(A\).
A failed check proves compositeness even when other roots exist.
For example \(M_{23}=8388607\), \(A=4098\), and \(5334691^2=A\bmod
M_{23}\). The formula returns 2303473, whose square is 996268.

The replay evaluated this formula modulo the entire input on all 224
Cunningham composites. Every check failed. It also verified the recipe
on each prime control through \(h=\min(p,16)\). On the prize-size
archive, reducing the Euler check modulo each published prime factor
left 153 inputs without a contradiction. That reduction uses the known
factor to shorten the exponent.

With the full modulus, direct binary powering takes \(p-2\) squarings
plus one to check. At \(p=337223773\) the model gives 26.11 days for
one checked root or 339.44 days to generate and check 13 successive
roots through order 65,536 using this recipe. This applies the
archived 6.689922 ms per step to every squaring. These estimates
model a single T4 and exclude other work. A low-cost test for root
existence without supplied factors remains the missing step.
[Measured step and candidate model](grid_census.md)

## Replay

The script reads the local GIMPS archives and fetches the pinned
Cunningham table through the existing reader.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_reverse_odds.py
~~~
