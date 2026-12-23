# Transferring prime progressions from the small grid

The transfer proved **161,372 more labels composite**, leaving **10,163,554**
unresolved positions. The [one-thread replay](grid_parallel_pelltransfer.py)
rebuilds the [previous mask](grid_parallel_pellseed.md) and checks each new
exclusion by direct substitution. The first run took 12.32 CPU seconds
including the earlier screen.

## Mapping a progression

Use \(s=332192932,\ u=s/4=83048233,\ T=67108863\). The target labels
are \(N_j=1+16^u3^j\) for \(1\le j\le T\). For a prime \(q>262144\)
let \(d=\operatorname{ord}_q(3)\). The integer u is an odd prime. When
\(q\ne1\bmod u\), raising to u permutes the nonzero residues modulo q
and \(u\) is invertible modulo d. Hence
\[
 16\cdot3^i=-1\bmod q
 \quad\Longleftrightarrow\quad
 16^u3^j=-1\bmod q,\qquad j=ui\bmod d.
\]
The reverse implication uses uniqueness of the u-th root of minus one.

For instance \(q=893521\) has period 1,241. The source hit \(i=1182\)
gives \(j=758\bmod1241\). Of 54,076 occurrences on the full row, 8,442
survived the previous sieve and all earlier transfers in ascending q
order. The first new position was \(j=6963=758+5\cdot1241\).

## Finding the periods

For \(K=24576\), every \(d\le K\) has a multiple k in \((K/2,K]\).
Any source hit requires q to divide
\[
                   \gcd(3^k-1,\ 16^k-(-1)^k).
\]
For each k remove every power of every prime through 262,144 by repeated
gcd with the primorial. Of 12,288 indices, 363 leave a residual above
one, of at most 61 bits. FLINT verifies each prime and the replay
reconstructs every residual from its prime powers. All 292 distinct
primes satisfy \(q\ne1\bmod u\).

Starting at 16, repeatedly multiply by three modulo q until returning
to 16. This first return gives d, and a visit to minus one gives i.
Independently, the target has a hit exactly when
\((-2^s)^d=1\bmod q\), because the powers of three form the subgroup
of order d.

## Results

| Measurement | Count |
|---|---:|
| Positions after trial primes through 262,144 | 10,329,678 |
| Positions after the six earlier progressions | 10,324,926 |
| Active transfer primes | 178 |
| Prime-position incidences before removing overlaps | 1,060,378 |
| Transfer primes with at least one new exclusion | 142 |
| Newly excluded positions | 161,372 |
| Remaining positions | 10,163,554 |

In ascending prime order the 54 active periods at most 12,288 received
credit for 88,288 new exclusions. The largest active prime, 238,437,457,
has period 10,117 and removed 1,060 positions. The first and last open
indices are 9 and 67,108,856. With position one in the low bit of the
first byte, the packed survivor mask has SHA-256

~~~text
09588bdc7ba476b66747ce9fd2254ef7e94260003b884c5347aae1b01e46b6f7
~~~

## Cost on the same list

Fix the [old reference prefix](grid_parallel_pellseed.md) through position
52,258,292. Its 50% figure came from an independent density model at the
uniform cutoff. Reusing the exact same interval lets us measure the work
removed without assigning any new odds to the remaining labels.

| Screen or proof | Individual tests | Binary squarings |
|---|---:|---:|
| Uniform through 262,144 | 8,043,589 | 3,005,148,013,033,991 |
| Previous six progressions added | 8,039,890 | 3,003,765,881,065,021 |
| Short periods added | 7,913,992 | 2,956,731,329,334,559 |
| Sixth powers at odd positions | 7,913,992 | 2,956,731,322,135,471 |

The transfer alone removes 125,898 tests and 47,034,551,730,462
squarings from this prefix. The [sixth-power endpoint](grid_parallel_pellprimitive.md)
saves 7,199,088 more. A half-power test uses
\(s-1+\lfloor j\log_2 3\rfloor\) binary squarings. For a sixth power
replace j by \(j-1\). The replay checks the floors with the same rational
approximation as the original prefix. All changes together reduce the
squaring count by **1.6111%** or a factor of **1.0164**. The count
excludes multiplies, sieve time and proof verification.

Two runs of the transfer gave the same digest. A separate check started
directly at \(2^s\bmod q\), followed multiplication by three until first
return and applied the 292 primes in reverse order. It reproduced all
178 active primes, the entire survivor mask and the prefix counts.
Position 305 is still open.

## The exceptional primes

If \(q=1\bmod u\), test the target directly. For every
\(d\le12288\) there is a multiple k between 6,145 and 12,288. A hit
forces q to divide
\[
            \gcd(3^k-1,\ 2^{sk}\bmod(3^k-1)-(-1)^k).
\]
After the same primorial removal, 105 residuals exceed one. All are at
most 37 bits and divide \(16^k-(-1)^k\) at their own k. The 85 distinct
prime divisors occur in the source list. Each was checked individually
and none is one modulo u.

Thus any prime dividing an unresolved label has period at least 24,577
unless it is one modulo u, in which case its period is at least 12,289.
A single prime has at most one progression. On the full row its remaining
hits are bounded by \(\lceil T/24577\rceil=2731\) or
\(\lceil T/12289\rceil=5461\), respectively. These are bounds for one
prime. The open positions still require primality decisions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelltransfer.py
~~~
