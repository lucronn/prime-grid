# Independent census of the two-progression lattice

## Frozen test, December 21, 2026

Use the [lattice protocol](gfn_theta_lattice.md) with ascending
\(x_i=282601092121+30i,\ y_j=282601092127+30j\), 2,053 rows
by 2,970 columns and \(N=(5\cdot2^{80}x_i y_j)^{2^{21}}+1\).
Predict at least 3,850,000 survivors, no row above 2,048,
and no square strikes through 40 bits. Reject on any failed
condition or disagreement with the independent integer join.
For all 19,588 progression primes, test every matched product
modulo \(q^2\). Independently power a corner sample at every
prime, check nonunits and require known square hits in a toy
example. Compare cumulative counts, axis minima, maxima and
overflows, plus SHA-256 of x-major live bytes at 32, 36, 38,
39 and 40 bits. Target six M4 CPU seconds including compilation.
No GPU, cloud or primality labels.

## Additional certificate test

The integer census reports all 5,023 axis entries can be
removed by successive primes of valuation one. Independently
try synchronous deletion rounds choosing each entry's largest
available such prime. Use ordinary integer multiples through
the whole interval, with no inverse step. Verify the resulting
triangular matrix by checking the actual integers in reverse
order, including an independent check for unwanted multiples.
Require positive controls with several rounds and negative
controls from a cycle and a repeated prime. The test is a
certificate check after disclosure of the main result.

## Arithmetic and controls

A prime q dividing N has \(\operatorname{ord}_q(B)=2^{22}\).
For each possible q below \(2^{40}\) the [independent C++
census](gfn_theta_lattice_audit.cpp) rejects any small divisor
through 97, then uses a prime p through 97 with q a nonsquare
modulo p. If q is prime, reciprocity gives
\(p^{(q-1)/2}=-1\bmod q\) since q is one modulo four.
Conversely the equality forces every prime divisor of q to
be one modulo \(2^{22}\), hence greater than \(\sqrt q\).
If no such p is found, use trial division.

For each q generate the left residues by starting at
\(5\cdot2^{80}x_0\bmod q\) and adding the scaled stride.
Square both this list and the y residues 21 times, using
the [centered fused product](gfn_theta_row_audit.md#arithmetic-independent-of-the-integer-join).
Invert all nonzero y powers via a prefix product and a
single integer modular exponentiation. Counting-sort the
negated reciprocals by 12 low bits, retaining all indices,
and compare the full keys in each bucket. A y nonunit gets
the sentinel q and never contributes to the product or
matches. An x nonunit gets the ordinary key zero, which
cannot match a negative reciprocal. The physical census
found no nonunits. Both axes of the 17-by-17 control had
one nonunit at q equal to 17. Its eighth-power join found
the expected \(16\cdot8=128\) distinct strikes.

On every hit split \(5x_i y_j\) and \(2^{80}\) separately
into two base-q digits with unsigned integer divisions.
Neither factor requires a 159-bit integer. Multiply them
once and then square the result 21 times using
\[
 (a,b)(c,d)\ \longmapsto\
 (R(a,c),K(a,c)+R(a,d)+R(c,b)).
\]
Here \((a,b)\) represents \(a+qb\bmod q^2\), the centered
remainder \(R(a,c)=ac-qK(a,c)\) is exact, and K is the
integer carry. The low digit has magnitude below \(.502q\)
after each product. The bound \(|K(a,c)|\le q+1\) puts
the high digit below \(3q\) in magnitude, within the fused
product proof throughout. The final low digit must be −1.
A high digit divisible by q then detects a square strike.
All 288 positive residues below \(17^2\), with the external
scale \(5\cdot2^{80}\) and depth three, agreed with direct
integer powering including 136 strikes and eight square
strikes. The physical replay checked all **2,604,900**
matches, with **zero** square strikes. The four 4-by-4
corners matched direct integer powering separately for all
19,588 primes, including cells already struck.

## Exact census

First counts distinct removals. Overflow lists the number of
rows above 2,048 and their total excess. No y column overflowed
at any checkpoint.

| Bits | Primes | Hits | First | Live | x range | x overflow | y range |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 96 | 1,286,748 | 1,164,312 | 4,933,098 | 2,331–2,473 | 2,053 / 728,554 | 1,606–1,730 |
| 36 | 1,320 | 1,959,492 | 1,679,792 | 4,417,618 | 2,083–2,239 | 2,053 / 213,074 | 1,420–1,554 |
| 38 | 5,188 | 2,292,109 | 1,914,224 | 4,183,186 | 1,949–2,141 | 678 / 12,263 | 1,331–1,484 |
| 39 | 10,180 | 2,453,001 | 2,023,192 | 4,074,218 | 1,895–2,086 | 21 / 245 | 1,301–1,439 |
| 40 | 19,588 | 2,604,900 | 2,123,304 | 3,974,106 | 1,834–2,043 | 0 / 0 | 1,264–1,408 |

The first prime \(q=104857601\) sufficed for y, with
5,975,906 live. All x rows first fit at \(q=997778784257\),
prime 17,855, with 3,988,019 live. These transitions are
exact since the line lengths decrease monotonically.
The [driver](gfn_theta_lattice_audit.py) hashes all 6,097,410
bytes in ascending x then y order, one for live and zero
for excluded. The final count and digest agree with the
[integer implementation](gfn_theta_lattice.py).

~~~text
32  8aae8c8f3a5420a8aea22013b6c86033ef7b0b8920dcaa050ecbffbdbd132a3f
36  dbeca9b899ced6d6ca6fdd6ce44fced10ae1990260026c82f486f6da4a62e76b
38  c444fc2db79cbce4ef08824d4be1b2329410e1d9a21ce96bcd067e25e8247a51
39  7bffaaf80d156e0c2234766a656bbb2fcaa6214a13d735dac3a9a1543bc40399
40  f765514ec546dac7115bd50334b2eb6e8cffe35d96c0e5600610c27f134d48d9
~~~

## Triangular certificate

Sieve all primes through the square root of the largest
axis entry and visit their integer multiples over the entire
interval. After stripping these primes each residual above
one is prime by the sieve bound. Record all divisors of
valuation one. In each round, scan all remaining integers
in ascending order. Choose each one's largest recorded prime
that divides no other active entry, checking every multiple
over the interval. Remove the selected entries together.
The three rounds remove **4,935, 84 and 4** entries.

Read the certificate in reverse and check each prime p has
valuation one at the current entry and divides no entry in
the accumulated suffix. All 5,023 pivots are distinct and
greater than five. With entries as rows and their chosen
primes as columns in forward order, the valuation minor
is upper triangular with diagonal one. Consequently its
determinant is one and it remains invertible modulo every
integer greater than one. The factor five is independent
by its own valuation. A three-round toy path passed.
A cycle and a square correctly remained unresolved.

The reverse-order SHA-256 digest of the ASCII records
“axis-value space prime newline”, with decimal integers,
is \(\texttt{6647c7400077913a205b0e0e964addb7b86bd2d8cf2d2437c6f3fac2a0ce03fc}\).

## Cost and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_lattice_audit.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_lattice_audit.py --pivots
~~~

The census used 4.09 CPU / 4.30 elapsed seconds, peak RSS
109,035,520 bytes, including compilation, byte transfer,
all lifts and hashes. The pivot replay used .14 CPU / .16
elapsed seconds, peak RSS 24,723,456 bytes. Local M4 only.
Both are exhaustive, with no fitted model, sampling error or
primality labels. The lattice model still needs priced parity
queries, primality testing, retries and independent proof
verification. This audit supplies no campaign speedup.
