# Primality from 23 signed prefix parities

The [ternary grid](grid_sphere_hurwitzproof.md) has 49,706,071
positions. Screening through 2,097,152 eliminated **41,750,527** and
left **7,955,544**. Given a way to read one primitive prefix parity,
a search needs at most **23** such answers. It identifies a lone
prime anywhere and has a modeled **53.78%** chance of selecting a
prime with the assumptions below. The first requested cutoff is
\(j=-1358647\).

Computing the first parity remains open. Each query now requires a
coprimality test and an interval in addition to the folded address.
The earlier 33-query decoder used ordinary residue classes. The
[coarse field calculation](grid_sphere_hurwitz.md) supplies neither
new restriction. The [cut calculation](grid_sphere_hurwitzcut.md)
excludes one way of computing the requested parity by splitting
the word before applying reflection.

[Replay](grid_sphere_hurwitzprefix.py) · [Quaternion operations](grid_sphere_hurwitzcut.py)

## An exact bit for this family

Put \(k=104795184,\ D=2k+1,\ S=k-15,\ Q=3^S,\ J=24853035\).
Use the signed address \(t_j=1+2Qj,\ -J\le j\le J\) and
\(N_j=4\cdot3^D-t_j^2\). Each has 100,000,014 to 100,000,021
digits. Let \(P(u)\) be the following coefficient over the binary
field.
\[
 P(u)=[z^{4\cdot3^D}]
 \left(\sum_{\substack{A,b>0\\\gcd(A,b)=1}}z^{3A^2+8b^2}\right)
 \left(\sum_{j=-J}^u z^{(1+2Qj)^2}\right).
\]
Then \(P(u)\) is precisely the parity of the number of primes through u.

First, no grid member is a proper prime power. Indeed, \(N_j=p^a\)
forces a odd and \(p=-1\bmod3\). Since \(N_j<2^{332192880}\),
we have \(a<3^{18}\). Lifting the exponent gives
\[
 S\le\nu_3(p^a+1)=\nu_3(p+1)+\nu_3(a),
 \qquad p\ge3^{S-17}-1>3^{S-18}.
\]
For \(a\ge3\) this contradicts \(3(S-18)>2k+3\) and
\(N_j<12\cdot9^k\).

Next apply the [ideal correspondence](grid_sphere_hurwitz.md#from-the-prime-mark-to-a-palindrome)
in the ring of integers of \(\mathbf Q(\sqrt{-6})\).
Every ideal of norm \(N_j\) is nonprincipal since \(N_j=2\bmod3\).
Multiplication by the prime above two gives a principal ideal with
generator \(4b+A\sqrt{-6}\) up to sign. For any rational prime
\(\ell\mid N_j\), necessarily \(\ell>3\), both A and b are divisible
by \(\ell\) exactly when the original ideal is divisible by
\((\ell)\). The norm also forces A odd, and three cannot divide b.

Thus an inert prime prevents primitive representations. If every
prime splits, each full prime power has to go to one of its two
conjugate prime ideals. Conjugating all choices identifies pairs.
There are \(2^{\omega(N_j)-1}\) positive primitive representations,
where \(\omega\) counts distinct prime divisors. A prime congruent
to 11 modulo 24 splits by quadratic reciprocity. With the power
exclusion this proves the bit claim.

Equivalently, for a reflection-fixed word \(G=a+cU+bV\) in the
[trace construction](grid_sphere_hurwitz.md), write \(A=a+c\).
The imaginary entries of \(2G\Omega\) are
\((A+2b,A-2b,A)\). Their gcd is exactly \(\gcd(A,b)\) because
A is odd. This gives the direct small-grid evaluation used below.

## The full-size screen

The labels are coprime to six. For a prime \(p>3\) the only
possible roots have \(p=\pm1\bmod12\), and both roots then occur.
For \(r^2=3\bmod p\) strike
\[
                 j=\pm3^{15}r-(2Q)^{-1}\bmod p.
\]
The calculation checked both roots in the original expression at
each of **77,784** primes. A second calculation took square roots
of \(4\cdot3^D\bmod p\) directly, enumerated indices in reverse
order and obtained the identical mask. From \(j=-J\) upwards, one
surviving bit per position packed low bit first, the SHA-256 is

~~~text
70f2e7924e7a2cc632c7b3bb34a561260d325bed6117cd4cbc78e649f4489db7
~~~

The primary screen, packing and index extraction took 0.673704 M4
CPU seconds. The separate check took 0.714870 seconds. A surviving
position still requires classification.

## Reading a single signed prefix at a time

Keep the survivors in increasing j. In an interval with \(m>1\)
survivors, reserve the largest power of two strictly below m for the
right child. Ask \(P(u)\) at the last survivor of the left child.
Go left on one and right on zero. All omitted positions before the
current interval have even total parity by induction, so a global
prefix suffices at every step. At a singleton select that survivor
for the [Lucas decision and independent confirmation](grid_sphere_hurwitzproof.md#a-prescribed-lucas-decision).

The first left child contains 3,761,240 survivors and ends at
\(-1358647\). The right child contains \(2^{22}\). Both children
of any later interval with \(m\le2^h\) have size at most \(2^{h-1}\).
At most 23 answers are needed. Any binary decision tree that must
identify each possible singleton prime using only these supplied
bits needs at least 23 in the worst case, since there are more than
\(2^{22}\) possible positions.

Follow the all-zero branch. The left siblings and last singleton
partition the list into groups of lengths
\[
        m_i=3761240,\ 2097152,\ 1048576,\ \ldots,\ 2,\ 1,\ 1 .
\]
The first odd group forces success, because further splitting
preserves odd parity inside it. If all groups are even, the last
singleton is composite. In this case a proof attempt can fail
without resolving whether any earlier group contained primes.

Use the [local-density mean](grid_sphere_hurwitzproof.md#conditional-selection-model)
\(\mu\ge0.8958675\) in the model, allocating intensity uniformly
among the survivors with independent Poisson counts in the groups.
The modeled selection probability is
\[
  1-\prod_i \frac{1+\exp(-2\mu m_i/7955544)}2
   \ \ge\ 0.5378299.
\]
No square-multiple adjustment is needed for the primitive count.
This estimate depends on the unverified intensity and independence
assumptions for this one deterministic family. At three or four
times the reference proof cost per attempt, reserving two attempts
and 1,000 seconds of setup would leave 782,564 or 586,390 seconds
per answer within a year. There is no measured full-size prefix time.

## What the replays evaluated

* Exhausting 16,382 assignments on lists of lengths one through
  thirteen checked both the success condition and the query limit.
  Another 4,122 simulated singleton placements tested navigation on
  the full-size survivor list.
* Directly enumerating reflection-fixed words at \(3\le k\le10\)
  gave the exact primitive bits at 2,673 positions across 29 grids.
  FLINT agreed on every bit, including 647 prime occurrences. The
  ordinary parity marked 36 additional composite occurrences. The
  search located a prime on all 29 small grids. At \(k=9\) with
  \(S=7\), cutoffs \(-11,-15\) both returned one, locating
  **344,504,987**. The split and short Lucas checks used norm 37.
* For a sparser control, the program supplied the prefixes from
  individual tests on 82 other grids. It screened through 65,536,
  rejected composites with GMP and applied the deterministic Lucas
  decision to every probable prime. There were 77 primes among
  11,084 positions. The search found a prime on **44 of the 48**
  nonempty grids. The displayed expected counts use the same
  model with the logarithm at the top of each reduced grid.

| \(k-S\) | k range, inclusive | Step | Grids | Primes | Nonempty | Located | Model expected |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 48–96 | 3 | 17 | 12 | 9 | 9 | 8.711 |
| 3 | 144–264 | 3 | 41 | 45 | 26 | 24 | 21.970 |
| 4 | 456–732 | 12 | 24 | 20 | 13 | 11 | 13.013 |

Each miss consisted of two primes in one even group.

| k | \(k-S\) | Prime positions j | Group length |
|---:|---:|---:|---:|
| 159 | 3 | −36, −17 | 11 |
| 189 | 3 | 33, 35 | 4 |
| 456 | 4 | −64, −30 | 27 |
| 528 | 4 | −131, −92 | 32 |

The prefix replay used 2.576751 CPU seconds on one low-priority
M4 thread including its primary screen and controls. The combined
cut and prefix run peaked at 266,682,368 resident bytes. The
[direct estimate](grid_inspector.md) remains 165,480 T4 GPU-years
before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_hurwitzprefix.py
~~~
