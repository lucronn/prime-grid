# Inverting forty complete rows on the actual list

For \(s_i=3073+6i,\ 0\le i<2^{26}\), put
\(n_i=1+29s_i^2\,2^{332192807}\). From the first forty
[complete rational rows](proth_cm58wraprows.md) of any given
candidate the [decoder](proth_cm58wrapinvert.py) returns **every
index** in the original list with that word. It lifts squared
residues through increasing moduli and tests for an ordinary
integer square at the end.

Among 64 diagnostic inputs, 62 decoded to a unique label using
forty bits and the other two became unique at bit 41. The forty-bit
lookup tests took 0.245 CPU seconds in total after table construction.
The sample includes the endpoints and 62 indices derived from
SHA-256. This measures reconstruction on those inputs. A model
given the rows can learn much about the index. Primality at the
reconstructed index still needs a separate decision.

## Exact collisions at the prize exponent

Each row vector in this table has **exactly two** preimages on the
whole \(2^{26}\)-label list even using just its first forty entries.
The indicated next bit separates them. A direct trial sieve checked
all six candidates against every prime through \(2^{25}\).

| First index | Second index | Equal initial rows | First difference | Factors through \(2^{25}\) |
|---:|---:|---:|---:|---|
| 11,496,699 | 48,864,960 | 50 | 51 | Neither |
| 47,268,722 | 47,820,377 | 49 | 50 | Neither |
| 1,922,474 | 62,076,260 | 54 | 55 | 101 and 773 on the first only |

The two multipliers \(29s_i^2\) in the second pair both have 62 bits.
The last pair shows that a decoder of the first 54 rows alone cannot
always recover the result of the trial sieve. The primality of the
five labels passing this sieve is unknown here. The three common
words in increasing row order are

~~~text
01101100000000000101110001000101110100110100101000
0010110000110001111011111111001100011111100011101
011010001000101100101100010000010111101010010111001000
~~~

## Inverse algorithm

For odd root order \(d\) in row \(r\) let \(P=d2^h\) be the period
of its coefficient word. Its contribution depends on
\[
                H=(n_i-1)/4=29\cdot2^{332192805}s_i^2\bmod 2P .
\]
All powers of two in \(2P\) divide the common shift for these
rows. Thus this is a one-bit table on \(y=s_i^2\bmod q\) for
\(q=d/\gcd(d,29)\). Compute each table separately before taking the
XOR within a row. This retains the order of the observations.

Initialize \(K=3\) with the sole possibility \(y=1\bmod3\).
For each incoming row, handle every new modulus \(q\) occurring
in its tables. For a current state \(y\bmod K\), put
\(K'=\operatorname{lcm}(K,q)\). Take the representatives
\(y+jK<K'\) for \(j\ge0\), retaining each one that is a square
modulo \(q\), including zero. Replace \(K\) by \(K'\). After all
these extensions keep exactly the states whose row XOR agrees
with the input bit. At every step the true residue of any
matching label survives, and the new state determines every
observation so far. The extensions from distinct parents are
disjoint by reduction modulo the old \(K\).

By row 40 the resulting modulus is
\[
 K=\operatorname{lcm}(1,3,5,\ldots,43)/29
   =10\,150\,418\,274\,571\,575 .
\]
Every \(s_i^2=1\bmod8\), and the largest square is
\(162\,132\,056\,469\,375\,001<16K\).
Find the unique representative \(z\) in \([0,8K)\) of each
state that is one modulo eight. Test \(z,z+8K\) for being an
integer square with root \(3073+6i\) in the original range.
This proves completeness. Each returned index also satisfies
the requested rows by construction. For longer input words
evaluate only the remaining rows at the recovered indices.

The 64 sample lookups visited 1,384 to 9,332 states in total per
query, counting each state just before applying a row. The largest
simultaneous list on these inputs was 3,278. These measured costs
can depend on the word. At bit forty the two ambiguous sample
classes were \(\{43\,658\,256,60\,322\,761\}\) and
\(\{19\,991\,907,33\,743\,502\}\). Both resolved on the next bit.

## Counting all collisions of the underlying square residue

If \(i<j\) and \(s_i^2=s_j^2\bmod K\), then necessarily
\[
  s_j^2-s_i^2=8K,\qquad
  (j-i)\bigl(3073+3(i+j)\bigr)=2K/3.
\]
Conversely this factorization recovers a pair when the derived
indices are integral and in range. Enumerating positive divisors
of \(2K/3\) as \(j-i\) gives exactly 196 unordered pairs.
All agree through row 43 since the intervening odd moduli divide
\(K\) after removing the factor 29. Their agreement lengths are

| Equal rows | 43 | 45 | 46 | 47 | 48 | 49 | 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pairs | 84 | 50 | 35 | 9 | 13 | 1 | 4 |

The 49- and 54-row examples above have different residues modulo
\(K\). They were found by seeding searches with the analogous
moduli from earlier rows and checking the later bits. Thus the
196 pairs count a specific source of collisions. The decoder
checks all sources for a supplied word.

## Verification

The replay verifies the rational identity for each row through
55 by multiplying the short periodic expansions by the denominator.
For the six examples it also computes 330 row bits by literal sums
on small representatives of \(n_i\bmod 8P\), using the original
index formula. The sieve traverses 2,063,688 odd primes with
vectorized modular powering and verifies both discovered factors
again in the \(58\cdot4^u\) representation. The modular products
use signed 64-bit arithmetic and stay below \(2^{51}\).

The final nice-19, single-thread replay used 1.22 CPU seconds,
1.27 elapsed and 78,839,808 peak resident bytes. Discovery pilots
were additional. No GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapinvert.py
~~~
