# A fixed set of 217 composites can match any prescribed survivor

On the [75-million grid](grid_eisenstein_wheel.md), fix one set C of
**217 proven composites**. For **each** of the 20,455,003 positions
that passed [screening through 150 million](grid_eisenstein_150m.md),
there exists a set S of **217 surviving positions** containing it, with
\[
 \sum_{i\in C}N_i=\sum_{i\in S}N_i,\qquad
 \prod_{i\in C}N_i\equiv\prod_{i\in S}N_i\pmod{(T/J)^2}.
\]
In particular the raw products agree modulo \(q^2\) for **all 2,190,730
probe primes at once**. The construction uses a verified finite covering
calculation. The [replay](grid_eisenstein_bridge.py) checks the coverings
and constructs eight examples in 0.86 CPU seconds on one thread.

If any prize-size prime occurs on this grid, prescribe its position.
Then one of these batches contains a prime and the other consists entirely
of known composites. This rules out a universal deciding rule using only
the common exponent, cardinality, exact sum and raw product projections
above, conditional on at least one hit. An algorithm that knows the batch
members, uses finer residues, or computes the power reduced modulo each
batch product has additional information. The number of actual prize-size
primes remains unknown.

## From equal sums to equal raw products

The positions have \(c_i=a_i^2/d_i\), \(d_i=r_i s_i\) for two distinct
primes congruent to 1 modulo 3 from the 3,259 up to 65,536. Write J for
their product, \(T=Z(Z+1)\), and \(V=T/J\). Then \(m_i=Jc_i\) is an
integer and \(N_i=1+V m_i\). For a set A,
\[
 L_A=\prod_{i\in A}N_i\equiv1+V\sum_{i\in A}m_i\pmod{V^2}.
\]
The construction matches the cardinality and the rational sum of the
\(c_i\) exactly. Every probe prime divides V. For the
[27-bit readout](grid_eisenstein_probe.md), the auxiliary numerator
\(1+(L_A-1)^2r(r+1)\) is also 1 modulo \(V^2\), for any r.
The common unreduced \(2^E\) is identical. The selecting gcd distinguishes
an empty batch from a batch containing a prime. Padding both sets with
the same other proven composites extends the raw equality to all sizes
from 217 through 780,641.

## Control with an actual prime

Two pairs of positions on the full grid have
\[
 (43^2-29^2)/679=(85^2-67^2)/1843=144/97 .
\]
All four survived the full-scale screen. For the control use one smaller
common multiplier with \(A=\operatorname{lcm}(679,1843,29,43,67,85)\),
\(J=7\cdot19\cdot97,\ F=199,\ K=A^2 F,\ U=3^{103},\ Z=UK\).
Then \(U>4K^2+1\). Take \(E=A^2T/3\) and compute
\(X=2^E\bmod L,\ G=\gcd(L,X^2+X+1)\) separately for each pair.

| Coordinates \((a,b,d)\) | \(L\bmod199^2\) | \(G\bmod199^2\) | Prime count |
|---|---:|---:|---:|
| (43,17,679), (67,31,1843) | 26,269 | 12,140 | 1 |
| (29,25,679), (85,7,1843) | 26,269 | 1 | 0 |

The difference of the products equals \(295783488(T/J)^2\). For the
first label P, the known part \(W=Z\cdot43^2/679\) of \(P-1\) exceeds
\(\sqrt P\). Its prime factors are 3, 5, 7, 17, 19, 29, 43, 67, 97
and 199. The replay verifies complete division of W by these primes,
\(2^{P-1}=1\bmod P\) and \(\gcd(P,2^{(P-1)/p}-1)=1\) for each.
Pocklington's criterion proves P prime, with 489 bits. All three
other labels fail the base-two Fermat test.

## Constructing the matching set on the full grid

Take the first 56 split primes as the core. Of the positions with both
endpoints in the core, 236 occur in the verified divisor file. Sort
these by \((d,a)\) and use the first 217 as C. Its sum of c values
differs from 434 by less than 4.422. The replay checks the file digest
before classifying positions.

Start S with the prescribed survivor. Let R be the sum of c values
still needed and k the number of slots left. The denominator of R is
squarefree and supported on the endpoint primes. At a prime p, selecting
terms whose sum of \(p c_i\bmod p\) equals \(pR\bmod p\) removes p from
the denominator. Here rational reduction uses the inverse of the
remaining denominator after multiplying by p. Every new term has both
endpoints among primes still to be processed. Coordinate pools are
disjoint by their larger endpoint. The prescribed survivor is excluded
from its pool.

### Two primes outside the core

Use whichever endpoints of the prescribed position lie outside the
core, then fill to two distinct outside primes in increasing order.
For either p, the available coordinates connect p to a core prime.
Sort them by \(\lfloor10^6 c_i\rfloor\), discard the final element if
the length is odd, and split by parity of the sorted index. From each
list keep the 24 smallest and 24 largest, grouped into consecutive
pairs. The two lists are disjoint, so one avoids any forbidden point.

Choose one member per pair. Starting with the first member of every
pair, swapping one choice changes the residue by a fixed amount.
A bitset of reachable changes starts at zero and for each difference
is unioned with its cyclic shift modulo p. Each list covers the full
residue set for **all 3,203 outside primes**. The sum of the 24 c
values lies between 46 and 50 for every choice. The bounds use the
lower and upper endpoint of each rounded interval, allowing one unit
of \(10^{-6}\) per term.

After these two corrections, 168 slots remain. Since \(0<c_i<4\),
the initial point and two corrections together change the error
\(R-2k\) by at most 6 in absolute value.

### The 51 core primes above 37

Process these primes in descending order. At each p choose three
surviving coordinates connecting p to smaller primes. For every
residue, the replay finds triples whose sums minus 6 are in \([1,4]\)
and triples with deviations in \([-4,-1]\). For each of the **33,822**
signed residue classes, the intersection of the retained triples is
empty. Thus any one forbidden point can be avoided. The checks use
outward integer bounds at scale \(10^6\).

Choose the sign of the current error \(R-2k\), taking the positive
choice at zero. If the absolute error exceeds 4, it falls by at least
one. Otherwise it stays at most 4. The starting bound of \(4.422+6\)
and 51 such corrections leave 15 slots and \(26\le R\le34\).

### The final 15 positions

Let \(H=7\cdot13\cdot19\cdot31,\ D=37H\). The remaining denominator
divides D. Every c equals 1 modulo 6 because d and \(a^2\) are 1
modulo 6. Therefore \(DR\equiv15\bmod6\). There are **2,644,218**
integer values of \((DR-15)/6\) in the allowed interval.

Use 11 of the 23 surviving positions supported on the first four
primes and four of the 16 positions joining 37 to a smaller prime.
For the first set compute the reachable sums u of \((Hc_i-1)/6\)
at count 11, intersecting the bitsets over every possible single
deletion. For a quadruple Q from the second set put
\[
 w_Q=66+\sum_{i\in Q}(D c_i-1)/6,\qquad
 (DR-15)/6=37u+w_Q .
\]
The constant is \(11(37-1)/6\). Group quadruples by \(w_Q\bmod37\).
In each group shift the common bitset by \(\lfloor w_Q/37\rfloor\).
For every possible deletion from the 16 positions, the union over
allowed quadruples covers every required quotient in that residue
class. Backtracking produces the selected positions, completing S.

The proof checks the finite sets of possible corrections. Eight
explicit reconstructions also verify equality by exact rational
addition, survival, disjointness and inclusion of the requested point.
They include all four positions on the two largest endpoint primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_bridge.py
~~~
