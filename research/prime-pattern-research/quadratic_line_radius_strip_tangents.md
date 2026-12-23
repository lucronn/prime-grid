# Counting the signs of a Gaussian tangent

## Protocol · 2026-12-18

Use the [squared progression](quadratic_line_radius_strip_square_line.md)
with its actual first label, upper endpoint and orientation.
Predict that a single reduced tangent lattice and two partial
CRT lists suffice to count all its signs, including both radial
endpoints and all points on a line. Compare against lifting and
counting every low seed separately. Reject on any integer
disagreement. Test two shortcuts separately, counting transverse
line hits alone and dropping the lower endpoint. Retire a
production method that needs even one streamed bit per direction
if that already exceeds the budget.

* Use every prefix at heights 5–8, then 9, for products 1, 5,
  7 and 35. Include empty ranges. Check the whole low-pair set
  independently and compare the resulting counts to positive
  odd square enumeration. At height 161 use ten odd primes
  through 31 and a deterministic single direction. Check the
  first label, a middle prefix and the full interval against
  all 1,024 independent lifts.
* Check the disk counter on a small integer grid including
  tangencies, duplicate centers and endpoints. Charge both
  half-lists, reduction, arrangement setup, boundaries and
  skew directions. Use one low-priority local thread.

## One direction, two lists

Write \(w=\omega(W)\), \(S=W\prod_{p\mid W}(1-\chi_{-1}(p)/p)\).
For a low pair \((x,z)\) the homogeneous lattice consists of
\((4Wu,8Wv)\) with \(xu+4zv=0\bmod W\). At each prime power
\(q\Vert W\) the row is unimodular. Two rows with the same
kernel differ by a unit scalar, as seen by evaluating both
on a vector sent to one by the first row. Since their norms
are the same unit, that scalar squares to one, hence equals
\(\pm1\bmod q\). There are exactly \(G=S/2^w\) directions.
Choose one local solution per simultaneous sign pair, then
take CRT products. This accounts for both nonunit coordinates
when different primes divide them.

Let \(o\) be one oriented physical lift, \(a,b\) its Gauss
reduced basis with \(J=\det(a,b)=32W^3\). For each \(q\)
choose \(\delta_q=-2\bmod q^2\) and zero modulo \(4(W/q)^2\).
For any subset, \(k=1+\sum\delta_q\) is one modulo four and
has \(k^2=1\bmod 8W^2\). Thus \(ko\) is the correct oriented
lift of exactly that sign choice. Split the changes
\(\delta_q o\) into two lists of subset sums, adding \(o\)
to just one list. Reduce each entry into \([0,1)a+[0,1)b\).
All lifts are uniquely
\[
              l+r+i a+j b,\qquad i,j\in\mathbb Z.
\]
The two lists have at most \(M=2^{\lceil w/2\rceil}\) entries
each. Doubling the lists costs \(O(M)\) vector operations
after the local multipliers, lift and reduction.

For squared radius \(n<D^2\) put \(A=a\cdot a\) and
\(h=\lfloor\sqrt{An}\rfloor\). The transverse condition is
\[
       -h\le \det(a,l)+\det(a,r)+jJ\le h .
\]
The [line gap](quadratic_line_radius_strip_square_line.md)
gives \(2h<J\), so \(j\in\{0,-1,-2\}\). Sort one list's
determinants and binary-search three intervals per entry of
the other. This counts intersecting lines in \(O(M\log(2M))\).
It can reject an empty disk. A line hit still needs a
longitudinal lattice point.

For fixed \(j\) an integer \(i\) must satisfy
\[
     -h\le a\cdot(l+r)+j(a\cdot b)+iA\le h .
\]
Bound \(a\cdot(l+r)\) by the sums of the two separate minima
and maxima. The resulting range of \(i\) has
\(O(1+D/\|a\|)\) terms since \(|a\cdot b|\le A/2\).
For each translation count the points \(r\) in disks of
squared radius \(n\) centered at \(-l-i a-j b\), with
multiplicities. Subtract the count through the integer just
below the first label from the count through the actual last
label. Empty intervals return zero. This includes every
point on a long chord.

## Exact disk queries

Split the centers into blocks of \(B=\lceil M^{1/3}\rceil\).
For a block, mark the integer abscissas where a disk starts
or stops being active and isolate the floor of each real
intersection abscissa in its own integer slab. For centers
\((x,y),(u,v)\) at squared distance \(s>0\), the two possible
abscissas are
\[
    (x+u\pm |y-v|\sqrt{(4n-s)/s})/2,\qquad s\le4n.
\]
Integer roots give the needed floors and ceilings, including
exact tangencies. Identical centers retain their multiplicity.
Within a slab the active sets and both orders of upper arcs
(original and reflected across the horizontal axis) are fixed.
For singleton slabs ties can use either order. Compare two
values \(c+\sqrt U,d+\sqrt V\) by arranging \(c\ge d\),
then comparing \(2(c-d)\sqrt U\) with
\(V-U-(c-d)^2\) by sign and squaring. For a query count active
disks minus those with upper arc strictly below it in each
orientation. Two binary searches include the circle itself.

Scan the already sorted query list per block, sorting arcs at
the first query of each occupied slab. There are \(O(B^2)\)
slabs, so the work per block is
\(O((B^3+M)\log(2M))\). With \(O(M/B)\) blocks the cost per
direction per endpoint is
\[
   O((1+D/\|a\|)M^{5/3}\log(2M))
\]
operations on \(O(\log W)\)-bit integers, with \(O(M+B^2)\)
such words of working memory. Each operation still carries
its big-integer cost. The local CRT data, basis reduction and
multiplier setup add polynomial work in \(\log W\) per
direction. Local choices can be streamed by lifting one free
coordinate digit at three and solving for the other through
its unit derivative. At the other primes enumerating the
field solutions costs polynomial work in the wheel cutoff.

## Skew directions

There is an aggregate bound for this wheel. Put \(Q=D/(4W)\),
\(R=\operatorname{rad}(W)\), \(L=Q/T\). If \(D/\|a\|\ge T\),
then \(a=(4Wu,8Wv)\) gives a nonzero pair in \([-L,L]^2\).
Set \(g=\gcd(u,v,W)\). For \(p^e\Vert W\) with \(t=v_p(g)<e\),
the divided pair \((u/g,v/g)\) is nonzero modulo \(p\).
Its perpendicular row is unique projectively modulo \(p^{e-t}\).
Exactly \((p-\chi_{-1}(p))/2\) projective rows occur modulo
\(p\), so the allowed fraction of divided pairs is
\((p-1)(p-\chi_{-1}(p))/(2p^2)\le1/2\).
The row determines at most one local direction modulo
\(p^{e-t}\), with \(p^t\) lifts. If \(t=e\), all local
directions together number at most \(p^e\). Thus at most
\(g\) directions are compatible with each pair.

For \(g\le L/R\), count allowed divided pairs by complete
CRT classes modulo \(R\). Each class has at most
\((2L/(gR)+1)^2\) representatives, and at most a fraction
\(2^{-w+\omega(g)}\) of classes qualify. For \(g>L/R\)
use at most \(9(L/g)^2\) pairs when \(g\le L\), and none
otherwise. Summing gives
\[
 \#\{D/\|a\|\ge T\}
 \le 9L^2 2^{-w}\prod_{p\mid W}(1+2/(p-1))
       +9LR\,\tau(W).
\]
Integrate from 1 to \(Q\), adding \(G\) for the first unit.
The product is below \(31^2\), \(Q^2\le W/16\),
\(G>W/(31\cdot2^w)\). The last term contributes at most
\(9QR\tau(W)\log Q<G\), using
\(R<3\cdot2^{24678263}\), \(\tau(W)=(b+1)2^{w-1}\),
\(w=1077870\) and \(W>2^{110730920}\) from the
[wheel census](quadratic_line_radius_strip_dense.md).
Thus the average \(D/\|a\|\) is below 17,000. The argument
bounds skew across all directions without assuming uniformly
distributed signed intercepts.

## Replay and cost

The [replay](quadratic_line_radius_strip_tangents.py) passed
all 78 grid comparisons and all 138 prefixes in 20 small
populations, seven empty. There were 5,526 directions and
29,412 distinct low pairs. Replacing radial counts by the
difference of transverse hits changed 33 prefix parities.
Omitting the lower endpoint changed 55.

After the first run a stronger cost control shared the same
basis and half-lists, then enumerated their Cartesian product
once, reusing each surviving chord across all endpoints.
The second run gave these CPU milliseconds. Both middle
methods pay the common setup. Separate lifts include their
own setup.

| Heights | Common setup | Disk grouping | Shared enumeration | Separate lifts |
| --- | ---: | ---: | ---: | ---: |
| 5–8 | 29.101 | 57.555 | 9.020 | 88.429 |
| 9 | 32.856 | 183.394 | 13.717 | 116.915 |
| 161, one direction | .293 | 3.256 | .943 | 71.596 |

The ten-prime direction gave 0, 4 and 7 points. Its 64
half-list entries replaced 1,024 independent lifts but still
required 28 translations, 7,168 block queries and 621 occupied
slabs. Sharing the reduction accounts for the observed saving.
The two local M4 runs together took 2.35 CPU seconds, 2.51
wall seconds and at most 63,832,064 bytes peak RSS. Timings
are single-run comparisons. The arithmetic checks use the
same progression and an independent positive-square count at
small heights. There is no fitted model or prime-density
estimate in this test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_tangents.py
~~~

Across all directions the geometric bound is
\(O(S\,2^{-w/6}\log(2M))\) arithmetic operations per endpoint
for this wheel, plus setup. Yet \(G>2^{109653061}\) and
generating the two lists per direction already requires more
than \(2^{110191997}\) entries. Streaming one bit per direction
at 320 GB/s alone exceeds \(2^{109652994}\) years, before
proof or independent replay. Retire this enumeration for the
prize search. A further reduction must address many different
tangent kernels together while preserving both radial cuts.
