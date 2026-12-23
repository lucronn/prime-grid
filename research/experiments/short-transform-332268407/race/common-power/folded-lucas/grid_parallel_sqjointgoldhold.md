# Does a group with an odd number of matches predict a prime?

The [128-way refinement](grid_parallel_sqjointgoldstep.md) locates groups that contain at least one mark. The following tests ask whether a position in such a group is more promising before we compute its individual mark. [Replay](grid_parallel_sqjointgoldhold.py)

## Prime Grid holdout

I fixed all selectors using depths 8 to 15. At each test depth j from 16 to 22, split by the lowest three bits of the address t using the table at depth \(8+(j\bmod8)\). Retain t when its group has odd parity. The target is primality of the larger of \(8t+3\) and \(2^{j+3}-8t-3\). Its value lies in the open interval \((2^{j+2},2^{j+3})\). Thus the test intervals are disjoint and above every training value.

The installed viewer supplied the primality decisions. Selection retained **484,159 primes among 3,956,736 entries** (12.2363%). Choosing the same number uniformly at each depth gives an expectation of **484,599.25 primes** (12.2474%). The earlier [70.49% figure](grid_parallel_sqjointgold.md) required knowing which individual positions were marked.

| Depth | Selected | Primes selected | All larger entries | Primes in all |
|---:|---:|---:|---:|---:|
| 16 | 24,576 | 3,809 | 65,536 | 10,198 |
| 17 | 65,536 | 9,625 | 131,072 | 19,303 |
| 18 | 196,608 | 27,611 | 262,144 | 36,847 |
| 19 | 262,144 | 35,232 | 524,288 | 70,173 |
| 20 | 262,144 | 33,490 | 1,048,576 | 134,233 |
| 21 | 1,048,576 | 128,148 | 2,097,152 | 256,831 |
| 22 | 2,097,152 | 246,244 | 4,194,304 | 492,856 |

## A certifiable progression at the prize size

Let
\[
 j=335544192,\quad E=j+3,\quad N=2^E,\quad
 P=3^{105852409},\qquad 0\le i<2^{167772089}.
\]
Use
\[
 u_i=3\cdot2^{167772092}+1+2i,\quad
 m_i=1+4Pu_i,\quad n_i=N-m_i,\quad t_i=(n_i-3)/8 .
\]
These are distinct and \(n_i=3\bmod8,\ m_i=5\bmod8\). Interval arithmetic gives \(P>\sqrt N,\ N/2<m_i<3N/4\). Each larger entry \(m_i\) has **101,008,868 digits**. The full grid's odd-group guarantee applies before restriction to this progression.

A deterministic certificate for a surviving m consists of a base b with
\[
 x=b^{(m-1)/3}\bmod m,\qquad x^3=1\bmod m,\qquad \gcd(x-1,m)=1 .
\]
At every prime divisor p the order of b divides \(m-1\) and fails to divide \((m-1)/3\), so \(P\mid p-1\). Since \(P>\sqrt m\), m must be prime. At a prime a generator gives such a witness. Failure to find a witness in a short list leaves the number unresolved unless a compositeness test succeeds. The replay compared 1,227 small decisions with FLINT, including 240 primes.

For the **first 4,194,304 indices**, I removed multiples of all primes through 1,000,000. Both entries are odd and one modulo three. For \(p\ge5\) the slope \(8P\) is invertible and each entry has one root modulo p. The roots are disjoint since their sum in value is N. A second calculation in FLINT evaluated the original formulas at both roots for every p. This uses small residues of the actual prize-size labels.

| Screen | All indices | Indices in odd groups | Expected at uniform 63/128 selection |
|---|---:|---:|---:|
| Before screening | 4,194,304 | 2,064,384 | 2,064,384 |
| Larger entry survives | 511,751 | 251,525 | 251,877.45 |
| Both survive | 54,886 | 26,971 | 27,014.20 |

This proves compositeness for **3,682,553** distinct larger entries. Individual primality remains unresolved for the 511,751 survivors. The function named screen in the replay returns both masks. The second mask applies to a pair search and would discard possible larger primes in a single-prime search.

As a separate check in the unrestricted grid, group \(t\mathbin{\&}(j+127)=5\) has odd parity. At its first address \(t=5\), the entries are 43 and \(2^E-43\). The latter has 7, 11 and 631 each to exponent one, so this address is unmarked.

## Limit on any predictor using the pattern of small prime divisors

Here sample i uniformly over the **whole** progression, separately within each residue modulo \(2^{29}\). These residues determine every group above because t has odd slope \(-P\) in i. For every prime \(5\le p\le W\) record which entry p divides, or neither. Allow any Boolean function of this entire vector, including joint or adaptive choices of prime divisibility tests. For any two index residues its mean differs by less than the following bounds.

| W | Bound on difference |
|---:|---:|
| \(2^{1024}\) | \(2^{-1155300}\) |
| \(2^{65536}\) | \(2^{-4309}\) |
| \(2^{131072}\) | \(2^{-1035}\) |

These are analytic bounds on the difference in factor-pattern distributions. They also hold between mixtures of the residue classes. They do not bound the difference in true prime probability, or the distribution on the short tested prefix.

For the proof write \(L=2^{167772060}\) for the length in each class. A hit is a pair (p, side). The active set A contains k hits. For a prescribed set S of hits using distinct primes, the Chinese remainder theorem gives one class modulo the product of its primes, since the progression step has only factors 2 and 3. The frequency differs from the reciprocal product by at most \(1/L\). Conflicting specifications have frequency zero in every class.

For any integer \(d\ge1\), count d-element hit subsets. With \(B=2e\log(1+\log W)\),
\[
 \mathbb E\binom{k}{d}\le B^d/d!+(2W)^d/L.
\]
In fact \(2\sum_{p\le W}1/p\le B\) by taking \(\sigma=1+1/\log W\), using \(1/p\le e/p^\sigma\), then the Euler product and \(\zeta(\sigma)\le1+1/(\sigma-1)\).

Expand a Boolean function as \(f(A)=\sum_{S\subseteq A}c_S\) by subset inversion. The coefficients satisfy \(|c_S|\le 2^{|S|}\). Truncate at degree \(d-1\). For \(k<d\) this is exact. Otherwise the absolute error is at most
\[
 1+\sum_{r<d}2^r\binom kr\le(1+3^d)\binom kd
\]
using \(\binom kr\le\binom kd\binom dr\). The truncated means differ by at most \(2\sum_{r<d}(4W)^r/L\). Adding both errors and using \(d!\ge(d/e)^d\) bounds the difference by
\[
 16\cdot3^d\left((eB/d)^d+(2W)^d/L\right).
\]
The replay verifies the three numerical inequalities by interval arithmetic at \(d=131072,2048,1024\), respectively.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldhold.py
~~~
