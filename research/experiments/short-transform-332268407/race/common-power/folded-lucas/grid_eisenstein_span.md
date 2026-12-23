# Identical raw projections on two batches of survivors

Assume **1 to 11 of the 20,455,003 surviving positions are prime**.
For every batch size from **101 through 20,454,892**, there are two
batches of survivors of that size with exactly the same sum of candidate
integers and identical raw product residues at all 2,190,730 probes.
One contains a prime and one has none. In particular the statement
covers 4,760,157, the illustrative half-chance batch size.

This is a conditional result about all possible placements of the hits.
The actual prime count is unknown. Any rule using just those data has
the same output on the two batches. A randomized rule has worst-case
success at most one half on the pair. A rule that sees individual
coordinates, additional product coefficients, or the modular power
reduced against each batch has other information. Average prediction
accuracy is a separate question.

[Coverage replay](grid_eisenstein_span.py) · [Reduced examples and full-size prefixes](grid_eisenstein_equal_small.py) · [Comparison with proven composites](grid_eisenstein_bridge.md) · [Screened population](grid_eisenstein_150m.md)

## What agrees before cancellation

On the [75-million wheel](grid_eisenstein_wheel.md), use only the
survivors of the scan through 150 million. For each split-prime pair
\(r<s\le65536\), \(d=rs\), the possible coordinates have
\(a^2+3b^2=4d\) with positive odd a and b. Let
\[
 c_i=a_i^2/d_i,\quad T=Z(Z+1),\quad
 J=\prod_{\text{split }p\le65536}p,\quad W=T/J,\quad
 N_i=1+W(Jc_i).
\]
The rational numbers \(c_i\) are in \((0,4)\) and are 1 modulo 6.
In particular \(Jc_i\) is integral. Equal cardinality and equal
\(\sum c_i\) imply equal sums of the \(N_i\) and
\[
 L=\prod_i N_i\equiv1+WJ\sum_i c_i\pmod{W^2}.
\]
Every probe prime in F divides W. The [probe numerator](grid_eisenstein_probe.md#the-readout)
\(1+(L-1)^2x(x+1)\) is always 1 modulo \(W^2\). The unreduced
power \(2^E\) is common to both batches. After cancellation the
selected prime product has the same expansion with only hits in the
sum. Its coefficient lies in \([0,4nJ)\) for n positions and \(4nJ<F\).
Thus empty and nonempty hit sets give different selected products
at some probe.

## Direct examples

The replay fixes one wheel for each row and examines all 4,096
subsets of its twelve coordinates. It checks prime labels using
Pocklington and FLINT, and every composite fails base-two Fermat.
The last column counts distinct unordered pairs of equal-size,
equal-sum subsets with opposite prime-presence answers.

| Split primes | Exponent m | Unique prime position \((a,b,d)\) | Prime bits | Equal pairs | Opposite answers |
|---|---:|---|---:|---:|---:|
| 7, 13, 19 | 147 | (23, 1, 133) | 698 | 240 | 220 |
| 31, 97, 223 | 349 | (65, 51, 3007) | 1,498 | 64 | 64 |

For the second row use \(J=670561\), A the lcm of J and all twelve
a values, and \(F=457\cdot463\cdot487\cdot499\). Compare the triples

| d | First \((a,b)\) | Second \((a,b)\) |
|---:|---:|---:|
| 3,007 | (65, 51) | (11, 63) |
| 6,913 | (143, 49) | (145, 47) |
| 21,631 | (29, 169) | (169, 139) |

Writing their products as polynomials in \(T/670561\), both have
linear coefficient 2,951,799 and cubic coefficient 48,722,893,879,542,025.
The first exceeds the second by exactly \(60\,521\,852\,160(T/670561)^2\).
Their 4,488-bit products share a prefix of 1,496 bits. At the prize
multiplier these same six positions all survived screening. Directed
interval arithmetic confirmed that the two 996,578,523-bit products
agree in at least their **first 1,048,576 bits**. The different
primality outcomes were proved on the reduced wheel.

## Covering the entire surviving population

Call a survivor a hit if it belongs to the designated set of 1 to
11 positions. Seek two disjoint sets with equal size and equal sum
of c, one hit-free and one containing at least one hit. Common
positions can always be removed from an equality.

### Starting with four split primes

There are 23 surviving positions with both endpoints in 7, 13,
19 and 31. Among these the replay enumerates 17 disjoint triple
identities and 173 disjoint quadruple identities. If the two sides
always had the same hit status, selecting any position as a hit
would require a hit on the opposite side of each applicable identity.
The replay starts at each singleton and branches on every possible
choice for a currently unmet requirement. All paths fail at or
before the 11-hit cap, with 415,507 partial assignments checked.
An independent scan of all \(2^{23}-1\) nonempty masks left 126,174
satisfying the identities. The smallest had twelve hits.

This already gives a witness if a hit lies in the initial set.
Otherwise those positions can be used freely to balance sums.

### Balancing counts and sums

Write \(P\) for the product of the current endpoint primes. A signed
selection gives
\[
 h=\sum_i \sigma_i,\qquad z=\sum_i\sigma_i(c_i-2),
 \qquad \sigma_i\in\{-1,0,1\}.
\]
Capacity H means every pair with \(|h|\le H,\ |z|\le2H\),
\(Pz\) integral and \(Pz\equiv-h\bmod6\) is achievable. For
\(P=53599\) the replay verifies \(H=8\) by storing all possible
integer sums of \(P(c_i-1)/6\) in a bitset for each h. Each step
keeps, adds, or subtracts the new term.

Adjoin one prime p at a time. Its new positions join p to an earlier
prime s. A position contributes \(a^2/s\bmod p\) to p times its
centered value. For **every** new position the replay checks that
it can be combined with other new positions, using only positive
signs and at most H entries in total, to give residue zero. The sum
then has denominator dividing P and absolute centered value at most
\(2H\). If the new group contains a hit, realize its count and
centered value using signed earlier positions. Moving negative terms
to the group gives the desired equality because all earlier positions
are hit-free.

Otherwise we can enlarge the capacity. For each signed count
\(\pm t\) and residue of \(Ppz\bmod p\), the new positions realize a
value of z between \(2t\) and \(2H\). The replay stores the maximum
integer \(Ppz\) at each count and residue using a list whose sum of
absolute centered values is at most \(2H\). Negating signs also
gives the negative interval. To cover a target of capacity \(H+t\),
choose the count change with the sign of the target count and the
centered change with the sign of its centered value. Choose the
residue of the target. Subtraction leaves absolute count at most H
and absolute centered value at most \(2H\). Its denominator divides
P and the congruence modulo 6 persists since \(p\equiv1\bmod6\).
Apply the previous capacity.

| Added prime | Maximum number of terms used to allow cancellation | t | New H |
|---:|---:|---:|---:|
| 37 | 8 | 2 | 10 |
| 43 | 8 | 5 | 15 |
| 61 | 9 | 5 | 20 |
| 67 | 8 | 5 | 25 |
| 73 | 10 | 5 | 30 |
| 79 | 9 | 5 | 35 |
| 97 | 10 | 5 | 40 |
| 103 | 11 | 5 | 45 |

The cancellation column bounds the number of positions made
available, including the target. A subset of them suffices.

### Every other endpoint

The first twelve primes support 254 survivors. If they have no hits,
take any remaining hit. For each of its one or two larger endpoints p,
the replay finds **two disjoint lists** of at most 21 surviving
positions joining p to one of the twelve primes. On each list, subset
sums of \(a^2/s\bmod p\) cover every residue. The check starts with bit
zero set and unions each bitset with its rotation by the next residue.
All 3,247 outside primes passed, using 150,203 available connections.

For each large endpoint choose a list avoiding the hit and cancel
its residue. The two endpoints use disjoint lists. The resulting
positive group has at most \(1+2\cdot21=43\) positions and its mass
has denominator dividing the product of the first twelve primes.
Capacity 45 balances that group. The replay reconstructed sixteen
examples and checked both sides independently with rational arithmetic.

The initial 23 plus the sum of the maximum numbers of terms in the
eight stored correction tables is 160. Thus the two disjoint sides
together use at most \(160+43=203\) coordinates, giving at most 101
per side. At most ten hits lie outside this union. Adding the same
hit-free survivors to both sides realizes any size from 101 to
\(20\,455\,003-101-10=20\,454\,892\).

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_span.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_equal_small.py
~~~
