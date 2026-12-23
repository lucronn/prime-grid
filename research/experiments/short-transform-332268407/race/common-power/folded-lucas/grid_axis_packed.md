# One shared Euler test with an exact 24-bit count

There are **8,388,608** distinct candidates with 100,000,001 to
102,525,223 decimal digits. Their construction rules out all prime
divisors through 151,000,000. Two [independent scans](grid_axis_strips.py)
through 151,151,000 eliminated **471** of them. The
[extension through 151,171,000](grid_axis_window.md#new-screening-records)
eliminated 43 more, leaving **8,388,094** unresolved. Their actual
prime count is unknown.

For any subset, a power of three and a gcd define a product D of
precisely the prime labels. Reading from bit 114,371,854 in D gives
three options.

| Bits read | What they determine |
|---:|---|
| 24 | Exact number of primes, for any count |
| 144 | Count and both positions if there are at most two |
| 8,396,659 | Every prime position, for any count |

The largest window is 1,049,583 bytes, just 1,007 bytes above a raw
bitmap. The [earlier elliptic construction](grid_gaussian_bitmap.md)
used 4,325,376 bytes for the same number of positions with a narrower
range of digit lengths. These are output sizes. Computing D still
takes too much work. [Construction and replay](grid_axis_packed.py)

The [shorter common exponent](grid_axis_mark.md#a-shorter-shared-jump)
divides E below by \(127^2\), saving 14 binary squarings while giving
the same D. Other approaches use [five root-count sums](grid_axis_periods.md)
to recover the total or [weighted sums](grid_axis_locator.md) to propose
individual positions. The latter require independent verification.

## Grid on a single axis

Let \(d=23,\ M=2^d,\ B=2^{175}-1,\ R=2^{48}\). For bit i, use either
B or the least positive integer \(A_i\) coprime to six satisfying
\[
 A_i^2 B^{2i}> 2B^2 \prod_{k<i} A_k^2,\qquad
 A_i\equiv B(1+R)^{2^i}\pmod {R^3}.
\]
The progression is odd and its step is a unit modulo three. For
\(0\le j<M\) let \(t_j\) be the product of the d choices, using
\(A_i\) exactly when bit i of j is set. A carry at i changes
\(t_j^2\) by the ratio on the left to the product on the right
without the factor two, so \(t_{j+1}^2>2t_j^2\). Complementary
indices satisfy \(t_j t_{M-1-j}=t_0 t_{M-1}\).

Let F be the product of all primes congruent to one modulo four up to
151,000,000. Put \(k=114371854,\ Q=2^k\) and use
\[
            n_j=1+Q(F t_j)^2.
\]
The fixed coordinate is one, the moving coordinate is \(2^{k/2}Ft_j\).
Every odd prime divisor is one modulo four since \(-1\) is a square
there. Each such prime through the cutoff divides F and leaves the
label one modulo itself. All labels are odd and are five modulo twelve.

The [replay](grid_axis_packed.py) multiplied 4,248,401 split primes.
It multiplied the complementary odd primes separately and checked
the full primorial against FLINT. F has 108,906,454 bits and its minimal
big-endian SHA-256 is
1a27312fd0e7e294f78bf97aabe8243bfa18ec3f1b703898f51cb8d4934446c2.
The endpoint bit lengths are 332,192,811 and 340,581,418. Interval
logarithms of their leading 120 bits give the decimal lengths above.

## A shared check that excludes proper divisors of one residue

The largest label is below \(Q^3/2^{70}\). For every j the least residue
\(s_j=(F t_j)^2\bmod Q\) exceeds \(Q/2^{64}\). Suppose a proper divisor
greater than one equals one modulo Q. Its complement does too, giving
\[
 n_j=(1+Qu)(1+Qv),\quad u,v\ge1,\quad
 uv<Q/2^{70},\quad u+v\le uv+1<Q/2^{64}.
\]
But \(s_j=u+v\bmod Q\), a contradiction.

To check the residues together, set \(p_0=64\) and
\(p_{i+1}=p_i+\operatorname{bitlength}(A_i^2)\).
Start with the top \(p_d\) fractional bits of \(F^2/Q\). Descend from
the highest index i to zero. Multiply the current integer by the
chosen square \(B^2\) or \(A_i^2\), shift right by \(p_{i+1}-p_i\)
and keep \(p_i\) bits. Modulo \(2^{p_i}\), the true scaled value is
the stored prefix plus a nonnegative error less than one plus the
previous error. Indeed the square is smaller than the power of two
shifted out, and each floor loses less than one.

The smallest and largest stored leaf values were **458,620,035,686**
and **18,446,743,367,678,268,299**. Adding 24 to the maximum still
leaves it below \(2^{64}\), excluding wrap at the final level. The
minimum is positive. The full tree took 2.35 single-thread CPU seconds.
Direct long products at 23 positions also fell in the enclosure.
This check rules out the indicated proper divisors. It does not
exclude divisors in other residue classes.

## Common power and readout

For any subset J form
\[
 E=(Q/2)(F t_0 t_{M-1})^2,\quad
 P_J=\prod_{j\in J} n_j,\quad D=\gcd(P_J,3^E+1).
\]
If \(n_j\) is prime, 3 is a quadratic nonresidue by reciprocity and
\(E/((n_j-1)/2)=t_{M-1-j}^2\) is odd. Hence \(3^E=-1\bmod n_j\).
In the opposite direction, if a prime p divides both a label and
\(3^E+1\), the order of 3 modulo p divides \(2E\) and fails to
divide E. Its two-part is exactly Q, so \(p=1\bmod Q\). The previous
check forces p to equal the entire label. A prime label divides no
other label by the same argument. This proves D is exactly the
product of the prime labels in J. An individual winner can be
certified independently by checking the residue at exponent
\((n_j-1)/2\) and its order exclusion.

Let I denote the prime indices in J. Since the cross terms have
two factors Q, for any \(w\le k\)
\[
 \frac{D-1}{Q}\,F^{-2}\equiv\sum_{j\in I}t_j^2 \pmod {2^w}.
\]
The odd inverses are taken in the indicated residue ring. The low
k bits of D are fixed at one as an integer. Thus the read starts at
zero-based bit k.

* Dividing the right side by \(t_0^2\) in the residue ring yields
  \(\sum_{j\in I}(1+R)^{2j}\bmod R^3\).
  The first 24 bits give \(|I|\) exactly since \(|I|\le2^{23}\).
* For at most two hits the three radix-R digits give \(|I|\),
  \(2\sum j\) and \(\sum (2j^2-j)\) without carries. The last sum
  is below \(4M^2=R\). For two hits let s be half the middle
  digit and c the last digit. Their absolute difference is
  \(\sqrt{c+s-s^2}\), so the indices are determined.
* For arbitrary hits the full sum is at most
  \(\prod_{i<d}(A_i^2+B^2)\), whose measured bit length is
  8,396,659. Each square exceeds the sum of all previous squares
  by the strict doubling property. Binary search for the largest
  square no greater than the current sum returns an actual prime
  position. Subtract and repeat to obtain all the positions.

## Divisibility beyond the construction

There are 3,994 primes \(p=1\bmod4\) in \((151000000,151151000]\).
All multipliers and F are units at each, checked collectively. Write
\(r_i=(A_i/B)^2\bmod p\). Test each such prime by matching
\[
 Q(F B^d)^2\prod_{i<11,\ j_i=1}r_i
      \quad=\quad -\prod_{i\ge11,\ j_i=1}r_i^{-1}\pmod p.
\]
The two lists have 2,048 and 4,096 entries. Sorting the first and
retaining every tie on lookup handles multiple hits. Across the
interval this gives **24,539,136 entries** covering **33,504,100,352**
candidate and prime pairs. The sorted pass used 0.530 CPU seconds
after setup. The ratio of pair count to entries excludes the work of
sorting and lookup.

A second pass grouped even and odd bit positions, used the unsquared
multipliers, solved the two signs of the square root of \(-1\)
and joined with a dictionary. It used 2.406 seconds and reproduced
every (p,j) pair. The total including F, residues, both scans and
checks was 9.50 CPU seconds. The 471 records involved 441 different
primes and 471 different labels. For example, 151,000,117 divides
the label at 5,590,426. The SHA-256 of the sorted little-endian
unsigned 32-bit pairs was
a784295242db071623490175a2d5e7bcb11963dd1f368f34b031bc6b2f03bef9.

## What was computed

* On 128 small batches the gcd and individual FLINT decisions agreed
  at all 3,840 labels, with 197 prime occurrences and 53 batches
  containing more than one prime. The shared calculation took
  188.54 ms versus 17.80 ms for individual base-three Euler tests.
* Another 49 batches put every label strictly above \(Q^2\), requiring
  the proper-divisor check. All 784 labels agreed, including 27 primes.
* Seven small batches with the position congruences enabled gave
  1, 0, 1, 0, 2, 2 and 2 primes. The short and full reads agreed
  with FLINT, including two-hit examples selected to exercise that
  branch. The count and short decoder also passed all 65,536 possible
  bitmaps of a 16-position grid.
* At prize size the decoder recovered the supplied positions
  0, 2,310, 4,194,303 and 8,388,607 from a synthetic product.
  The first two prefixes exercised the one- and two-hit short read.

The common exponent has 340,589,467 bits. The complete input product
requires at least **348,329,407,938,560 bytes**. Writing a full residue
once per binary squaring at 320 GB/s would alone take more than
**11,756 T4-years**. This is a cost for that implementation. The
small readout has yet to yield a way to compute just those bits.
The structured positions also lack a proved prime-density estimate.
The [angular bound](grid_affine_sectors.md) concerns uniform points
in sectors, whereas this grid fixes one coordinate.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_packed.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_strips.py
~~~
