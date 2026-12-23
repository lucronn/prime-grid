# Supplying the entire height and address at the first lift

## Exact identity and traversal · 2026-12-19

Use the [registered controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Test whether imposing the whole target on both
squares immediately permits a small joint traversal.
Also test whether projection to a single conic,
followed by exact line recovery, avoids that traversal.

For the [two input squares](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md),
replace positivity of \(b,g\) by \(b=g=1\bmod4\)
using independent whole signs. Put
\[
 \alpha=[h=7\bmod8],\quad\beta=1-\alpha,\quad
 (a,b,f,g)=(2A+\alpha,4B+1,2F+\beta,4G+1).
\]
Define
\[
 P_\alpha=B+2B^2+A^2+\alpha A,\qquad
 X_\alpha=A+2\alpha B+4AB .
\]
These equal \((b^2+2a^2-1-2\alpha)/8\) and
\((ab-\alpha)/2\). The equations for a signed
target are
\[
 \begin{aligned}
 P_\alpha(A,B)+3P_\beta(F,G)&=(2h-4-2\alpha-6\beta)/8,\\
 X_\alpha(A,B)+3X_\beta(F,G)&=(t-\alpha-3\beta)/2.
 \end{aligned}
\]
At a prefix of \(k\) bits, divide each residual by
\(2^k\) and take the next bit. A step of \(2^k\)
times \((u,v)\) changes the two left contributions
at that bit by \((v+(\alpha+[k=0])u,u)\). The
analogous matrix with \(\beta\) on the right is
also invertible. All four choices on the left
therefore have one partner on the right, including
the first step. Both residuals use the actual
previous digits.

At each state intersect each coordinate progression
with \([-\sqrt{2h/w},\sqrt{2h/w}]\) for its energy
weight \(w=2,1,6,3\). Reject an empty intersection,
a sum of minimum energies above the height, or a
target outside the sum of the two product intervals
found from the endpoint products. Test the two
equalities as integers once all four progressions
are singletons. Restore the two positive odd signs.
These are necessary filters and an exact terminal
test.

### A lower for this particular traversal

On every retained [centered slot](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
we have \(|t|<h/2\). Whenever
\(16\cdot2^k\le\sqrt{h/3}\), each progression
step is at most one quarter of its real half-width.
Both extremes reach at least three quarters of
that half-width in magnitude. Just the first
product interval contains
\([-9\sqrt2 h/16,9\sqrt2 h/16]\), and the other
straddles zero. The sum of minimum energies is at
most \(48\cdot 2^{2k}\le h/16\). All \(4^k\)
prefixes pass and none is terminal. In particular
\(h\ge\sqrt N>2^{166490579}\) allows \(k=83000000\),
already giving **\(2^{166000000}\)** states on
one slot. Supplying every target bit at the start
does not rescue this implementation.

The [integer projection](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyjoint.md)
and [constructive pairing](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyangle.md)
replace the four coordinates by \(r^2+6z^2=N\).
For the ideal query a positive pair has weight
\(\sum_{u\mid\gcd(h,t,z)}\chi_{-3}(u)\), odd
precisely for square common content. For the
ordinary query every positive pair has weight one.
Normalize the two signs by \(r=4-h\bmod8\) and
\(z=1\bmod4\). At \(m=2^s,\ s\ge3\) impose the
equation modulo \(2m\). There are two choices
for the next \(z\) digit and a unique forced
\(r\) digit, namely \((N-r^2-6z^2)/(2m)\bmod2\).
The minimum-energy test for these two progressions
still admits all \(2^{s-2}\) prefixes whenever
\(4m\le\sqrt{N/6}\). At \(s=166000000\)
this gives at least \(2^{165999998}\) states.

A different barrier arises if all next-block
congruences are retained jointly. The rank proof
in the projection note gives \(2^{82999970}\)
at a qualifying prime on the original wheel.
For the 23-answer wheel use \(s=80000000\) and
the same private-column proof with \(m'=s-30\).
Every stride is divisible by \(2^{160320851}\).
The coordinate CRT step for a next-block column
is below \(2^{2s-1}3\cdot2^{6169758}<2^{166169759}\).
This is smaller than \(\sqrt N/64\) on the new
clip. A prime has \(\gcd(h,t)=1\). Thus the
same real-box and wheel filters leave rank at
least **\(2^{79999970}\)** on such a slot, even
with its full address supplied. This lower concerns
the simultaneous continuation table. It leaves
open a way of computing only its final parity.

The [disjoint-lift comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md)
restricted information on either side of a join.
Here every test has both high words. The explicit
prefix count and the continuation rank apply to
the stated algorithms even with that extra input.
The [line decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyangle.md) can solve
many slots at once from one supplied low residue.
Its original 180,224-slot scan still requires
\(2^{110993782}\) three-dimensional reductions.
The new wheel's exponents above concern the rank
test, with no extrapolation of that scan price.

## Signed integer and binary replays

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlylift.py
~~~

The [independent arithmetic](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck.py)
used \(D=16,32,64\) with wheel one, then \(D=16\)
with wheel five. Set the height ceiling to
\(12DM\), with two slots, two slices and one
endpoint bit. The small lower clip uses \(X_0/8\)
so both ends can be exercised. The 5,952 signed
blocks gave 11,904 positions. Add the four
content checks \((h,t)=(9u,u)\) at
\(u=5,7,25,49\). On all 11,908 positions:

* The direct product and local formula matched
  in 11,281 projected bins, including 13 with
  nontrivial square content and 669 with nonsquare
  content. Across 11,348 raw terms the constructive
  map paired 736 nonfixed terms. All partners
  were present and mapped back. There were 5,676
  negative determinants requiring sign handling.
* Dropping content changed 401 answers. Replacing
  \(ab+3fg\) by \(ab+fg\) changed 4,732. Both
  ordinary forms agreed with direct half-divisor
  parity on all 10,012 positive norms.
* The two unary products agreed with 288 pooled
  masks including repeated rows. All 65,536
  binary patterns with group lengths \(8,4,2,2\)
  and 8,192 with lengths \(6,3,2,2\) passed the
  four-query descent test, with the last group
  untested. Three separate row probabilities
  reproduced the parity product by recursion.
  Sharing a single row in two trials gives
  miss probability \(1-p\). Independent trials
  give \((1-p)^2\).

The [lift replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlylift.py) took
the first and last 12 positive-norm addresses
per height branch per grid, 48 per ceiling.
The table lists both traversals. Empty and bound
rejections occur before expansion. Terminal misses
are actual singleton boxes failing the final
equalities. Hits count individual solutions.

| Ceiling | Traversal | Tested | Expanded | Empty | Bound | Terminal misses | Hits |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 192 | Four coordinates | 3,492 | 861 | 1,503 | 1,036 | 31 | 61 |
| 192 | Conic | 3,918 | 1,911 | 1,053 | 146 | 742 | 66 |
| 384 | Four coordinates | 7,144 | 1,774 | 3,297 | 1,965 | 52 | 56 |
| 384 | Conic | 7,598 | 3,751 | 2,017 | 284 | 1,492 | 54 |
| 768 | Four coordinates | 13,276 | 3,307 | 5,889 | 3,953 | 72 | 55 |
| 768 | Conic | 15,616 | 7,760 | 4,089 | 589 | 3,121 | 57 |
| 960 | Four coordinates | 15,172 | 3,781 | 6,593 | 4,626 | 128 | 44 |
| 960 | Conic | 18,994 | 9,449 | 5,004 | 844 | 3,653 | 44 |

Both sets of answers agreed with the independent
enumerations for all 192 inputs. Dropping the
slot carry changed the sets at 27, 29, 26 and
24 targets respectively. For each target, use
\(m=512\) and all 128 normalized low \(z\)'s.
Two-dimensional Gauss reduction and the exact
quadratic discriminant then recovered every
positive pair in 24,576 line solves. The shorter
continuation checks through \(s=9\) verified
13,744 affine line entries, 256 slope differences
and 104 private columns. Coarse three-dimensional
boxes gave 1,492 nonzero cross-product checks
and 60 noncollinear cases needing a fallback
versus 11 collinear cases with at least three
points. The replay checks the plane fallback
and cross congruences, leaving the general
three-dimensional decoder as a paper bound.

The pricing check's timings are already in the
[pooling note](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md). The two
lift runs took 1.76 M4 CPU seconds, 1.82 summed
wall seconds and 39,796,736 bytes peak RSS
including generation and sign checks. The
second run verifies a disjoint sample per
branch. No training, production search, GPU
or cloud computation was involved.
