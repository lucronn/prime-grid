# Inverse rectangles for an exact prime bit

On the [balanced grid](grid_parallel_sqgenerate.md), put
\(I=6U^2,\ M=I^2=2^a3^b,\ N=M+1\).
A small list of rectangle counts on the modular inverse permutation
gives an exact test. The open step is evaluating those counts cheaply.
Even a very tight approximation has an exponential rank for an
explicit table separated by the two coordinates.

[One-thread replay](grid_parallel_sqdivsum.py)

## The exact test

If \(2^a>3^b\), use endpoints \(1,2,4,8,\ldots\). Otherwise use
\(1,2,3,6,9,18,\ldots\), interleaving \(3^j,2\cdot3^j\).
Stop at I, shortening the last interval. Consecutive endpoints
\(X,Y\) satisfy \(Y\le2X\) and \(X\mid M\). There are at most
166,096,413 intervals on the binary side and 209,590,338 on the
ternary side by \(I<6\cdot 2^{2\cdot83048205}\).

In each rectangle count the pairs
\[
  X<d<Y,\qquad 0<e<M/X,\qquad de=1\bmod M .
\]
Each such product is strictly between one and \(2M\), hence equals
N. Conversely a nontrivial divisor \(d<I\) occurs in exactly one
rectangle, since all prime factors of N are one modulo twelve.
Its cofactor lies below \(M/X\) by \(d\ge X+1\). Thus if
\(e_d=d^{-1}\bmod M\) is the least positive inverse,
\[
  N\text{ prime}\quad\Longleftrightarrow\quad
  \sum_{X,Y}\ \sum_{\substack{X<d<Y\\d=1\bmod12}}[e_d<M/X]=0 .
\]
Equivalently take the inverse modulo \(M/X\) and test whether
the resulting product minus one has quotient X upon dividing by
\(M/X\). This version uses a shorter inversion at larger d.

For a single bit weight each term by \([\,\gcd(d,e_d)=1\,]\),
add one, and take parity. The result is \(2^{\omega(N)-1}\bmod2\)
because every maximal prime power must go wholly into one of the
two factors. The one restores the trivial pair. As
[proved on this family](grid_parallel_sqselect.md), N has no proper
prime powers. This handles repeated factors.

Direct inspection of 205,663 denominator positions in 186 rectangles
at ten smaller labels returned 28 nontrivial pairs, 26 coprime.
Both versions agreed with FLINT throughout. At \(U=243\), outside
the target row, \(N=13^2\cdot4813\cdot154321\) gave five pairs and
three coprime pairs. Explicitly scanning the denominators on a full
label still takes more than \(2^{166096404}\) positions.

## A near-product filter at the target size

Use any survivor of the [70 million screen](grid_parallel_sqholdout.md).
Its range [from r = 9 through r = 52,397,571](grid_parallel_sqprune.md)
ensures \(a,b\ge8\). Let E be the least power of the dominant base
at least \(2^g\), and \(C=M/E\). Consider the binary matrix of
pairs in one of the same rectangles, now testing
\[
     de=1\bmod C,\qquad |de-N|<2^{-w}M .
\]
Also require \(\gcd(d,e)=1\), every prime divisor of de one modulo
twelve, and no prime divisor through 70 million or in **any** extra
list of 50,000 larger primes. Require d and e each different from
one modulo both [order cutoffs](grid_parallel_sqcross.md), and impose
the additional product congruences in the table.

| g | w | Additional congruences | Rank in some rectangle, over any field |
|---:|---:|---|---:|
| 8,192 | 64 | \(de=N\bmod30\) | \(>2^{588}\) |
| 131,072 | 256 | \(de=N\bmod j\) for every \(1\le j\le256\) | \(>2^{428}\) |

This limits a representation of the whole indicated filter as a
sum of products of row and column functions. A direct algorithm for
the exact count can bypass the table.

## Constructing the diagonal entries

Use k = 3 and 31 respectively and \(L=4k\). Choose the smallest
\(J=36T^4\), \(T=2^u3^v\) with \(u,v\ge0\), for which \(C\mid J^k\).
Rounding each exponent up independently gives \(J^k<6^L C\).
For \(V=(M/J^k)^{1/L}>2^{g/L}/6\), let
\[
  (1-2^{-w}/(2L))V < j < (1-2^{-w}/(4L))V,\qquad
  x=Jj^4,\quad d=1+x,\quad e=(1+x^k)/(1+x).
\]
Take j coprime to six. Then \(de=1+J^k j^L<N\), and the relative
error is below \(2^{-w}\) by Bernoulli's inequality. We have
\(1<d<I\) and \(e<M/X\) in d's rectangle since \(de<M\).
The d interval lies close to \(M^{1/k}\) and has endpoint ratio
below \(3/2\), so it meets at most two rectangles. In particular
it is far from the shortened final interval.

All prime factors of \(de=1+36(6^{(k-1)/2}(Tj)^k)^4\) are one
modulo twelve by the fourth- and third-root identities. Since
\(\gcd(d,e)\mid k\) and neither k is one modulo twelve, this gcd
is one. For both bases two and three the valuations of
\(d-1,e-1\) equal those of J, by the alternating geometric quotient.
As \(J<6^4 M^{1/3}\), neither threshold divides those differences.

At k = 3 use \(j=1\bmod30\), giving the desired product modulo 30.
At k = 31 let W be the lcm of the integers through 256 coprime to six.
Then \(6W<2^{350}\) and \(31\nmid\varphi(W)\). Indeed \(31^2>256\)
and no prime through 256 is one modulo 31. Solve
\[
             6^{15}(Tj)^{31}=U\bmod W,\qquad j=1\bmod6 .
\]
This is one residue class modulo \(6W\), and the C condition already
covers the powers of two and three through 256.

Distinct j give distinct \(d<C\). For any two retained pairs,
\(d_i e_j=1\bmod C\) forces \(d_i=d_j\) by cancellation. All retained
pairs within one rectangle therefore form an identity submatrix.

## How many survive the trial masks?

There are 1,029,063 primes \(p=1\bmod12\) through 70 million,
by the direct progression sieve. For k = 31 the primes through
256 are handled by W and the trial-clean N. At every remaining p,
the excluded residue count \(\rho_p\) of j is at most
\(\gcd(L,p-1)\), since \(J^k j^L=-1\bmod p\). Other prime classes
cannot divide de. Write \(\mu=\sum_p\rho_p/p\). Rounding each bound
up to 32 fractional bits and including the extra primes gives
\(\mu<6\) and \(\mu<3\), respectively.

The product density exceeds \(2^{-15}\) and \(2^{-9}\),
respectively. In the first case use \(1-12/13=1/13\) at 13.
At all later primes \(u=\rho_p/p\le12/37\), so
\(\log(1-u)\ge-37u/25\). Subtract \(12/13\) from the upper sum
of six, which used this full allowance at 13. In the second case
\(u\le124/257<1/2\), giving \(\log(1-u)\ge-2u\).

Truncate inclusion-exclusion after odd order h = 25 and 15,
respectively. The lower density loses at most
\(\mu^{h+1}/(h+1)!\), below \(2^{-21}\) and \(2^{-18}\).
The absolute rounding error from CRT counts is bounded by
\[
          \sum_{i=0}^h\binom{1079063}{i} L^i
\]
since each allowed progression has counting error at most one.
This is below \(2^{507}\) or \(2^{365}\). Multiply the interval length
\(V/(4L2^w)\) by \(2^{-16}/30\) or \(2^{-10}/(6W)\), respectively,
subtract the error and halve for the rectangle choice. This gives
the ranks in the table.

At \(r=9\) and \(r=52397571\) the replay constructed individual
entries in the second case, using 1,057- and 1,056-bit j. It verified
the gap with cancelled powers and checked each product against
all 1,029,063 trial primes. These entries pass the coarse test
and fail exact equality. At \(v=449,r=12\) with \(E=2^{300}\),
\(w=3\) and trial limit 97, a direct binary matrix had rank 39.
The full replay took 3.32 CPU seconds on a low-priority thread.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqdivsum.py
~~~
