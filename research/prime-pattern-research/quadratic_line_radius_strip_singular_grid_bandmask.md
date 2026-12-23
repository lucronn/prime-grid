# When the digit cutoff separates adjacent signed cells

## Protocol · 2026-12-19

At the minimum exponent \(H=332192807,\ k=(H-3)/2\),
restrict to the actual 100-million-digit band and common
screen through seven. Give the uncolored signed masks
through \(k\) and the three-color signed masks through
\(k-1\). Test whether these determine **every individual
ordinary bit**. The normalized signed representatives lie
on lattices of step \(3\cdot2^{k-2}\). Predict no remaining
cycle among at most five consecutive positions, since the
only possible cycle meets a forbidden residue at seven.

* Derive the bound on the window diameter from logarithms.
  Check every length through five and every residue at seven
  by elimination. Include a six-position control, omitting
  the screen, and lowering each precision separately. Compare
  directly with all allowed positive positions at miniature
  \(k=9,10\) and fresh \(k=11,12\), using the same normalized
  radius. Carry the actual signs and colors in that check.
* At \(W=2048\) prove more than \(2^{2000}\) disjoint
  ambiguities per tag after TF45 when either precision is
  reduced one bit on the full positive sparse family. Use
  the two- and four-label switches and a single truncated
  inclusion-exclusion polynomial. Distinguish the much
  shorter [actual scan](quadratic_line_radius_strip_singular_grid_shortscan.md) from
  the entire permitted prefix range.
* Price individual mask access on a prescribed screened
  scan under the [four-block plan](quadratic_line_radius_strip_singular_grid_pairscan.md).
  Require an exact rank or disjointness argument, and state
  the scope of the lower bound. No target powers, empirical
  prime assumption or training needed.

## Exact separation in the digit band

Choose the signed representative \(x=\pm w=1\bmod4\).
The physical sign fixes \(x\bmod3\), and the signed color
fixes \(x\bmod9\). Equal squares at depth \(a\) require
\(x-x'=0\bmod2^{a-1}\) since \(x+x'=2\bmod4\).
Here the digit cutoff is exactly
\[
 |x|\le r\,2^k,\qquad
 r=\sqrt{8-10^{99999999}/2^{332192804}}
       \in(1.87342,1.87343).
\]
The [replay](quadratic_line_radius_strip_singular_grid_bandmask.py) evaluates the exponent
via 60-digit logarithms. Rounding each elementary result
to nearest incurs less than \(10^{-48}\) in the exponent
even after multiplying by its integer coefficient. The
same outward margin of \(10^{-46}\) on the radius is
well inside the displayed interval.

Fix a residue of \(x\) modulo \(D=3\cdot2^{k-2}\).
Write \(x=x_0+tD\). All the observations decompose over
these lattices. At depth \(k\) the uncolored signed cells
in this lattice give sums for each \(t\bmod2\). At depth
\(k-1\) the colored cells give sums for each \(t\bmod3\).
The interval has length \(8r/3<5\) in these units, so it
contains at most five consecutive integers.

Each surviving position is an edge between its two bins.
The sums are vertex parities. In a forest a leaf reveals
its incident bit, so successive leaf removal determines
all bits. A cycle gives an ambiguity by flipping its edges.
Among \(t=0,\ldots,4\) there are no parallel edges. Only
colors 0 and 1 have two members. The only possible cycle
therefore uses \(0,1,3,4\), up to translation. Modulo
seven the normalized step \(D/2^k\) is \(-1\), and a
label is divisible by seven when \(x/2^k=\pm1\bmod7\).
The residues \(t\pm1\) of these four indices cover all
seven choices. At least one of the four is absent.
**Every surviving bit is recoverable**, and any further
common sieve preserves this property. This assumes sums
taken on the digit-restricted, screened population.
Unrestricted raw transfer values include other positions.

All 35 cases at lengths one through five had zero
deficiency after screening. At length six two of seven
origins failed. Before screening at length five the
deficiency was one. The direct test grouped actual
positive \(w\) by their signed square and tag, with
no normalized lattice in the elimination algorithm.

| \(k\) | Positions | Survive through 7 | Deficiency before screen | After | Lower sign depth one | Lower color depth one |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 320 | 229 | 64 | 0 | 55 | 46 |
| 10 | 639 | 456 | 127 | 0 | 109 | 91 |
| 11 | 1,279 | 914 | 255 | 0 | 219 | 183 |
| 12 | 2,558 | 1,827 | 510 | 0 | 438 | 364 |

## Sharpness over the full sparse family

Use \(W=2048,\ d=k-W,\ w=1+b2^{d-1}\) on any
one signed tag, with odd \(0<b<2^W\). As in the
[larger-height obstruction](quadratic_line_radius_strip_singular_grid_depthroute.md),
the following are changes to binary assignments consistent
with the specified observations. They do not claim two
different arithmetic values for a given divisor function.

* Lower the sign depth to \(k-1\). Take \(7/16<w/2^k<1/2\).
  Flip the two bits at \(w,w-9\cdot2^{k-2}\) using signed
  representatives. They have the same tag and squares
  through \(k-1\). Only the first is in the positive
  sparse subset. Both magnitudes are below \(29\cdot2^k/16\).
* Lower the color depth to \(k-2\) while keeping the sign
  depth \(k\). Take \(0<w/2^k<1/16\) and flip the four
  bits at \(w+3t2^{k-3}\) for \(t=-4,-1,0,3\). All
  magnitudes lie in band. Differences of four in \(t\)
  preserve the signed bins, and differences of three
  preserve the colored ones. Only \(t=0\) is positive
  and below \(2^{k-1}\) in this signed convention. The
  other short physical position comes from a negative
  representative, so its magnitude is three modulo four.

For either choice the normalized intervals for the signed
representatives are disjoint as the base varies, and
taking absolute values cannot identify opposite signed
representatives since both are one modulo four. All
four squares equal one through \(d\), excluding proper
lifts by the [order bound](quadratic_line_radius_strip_singular_grid_order.md).
In either open interval there are at least \(2^{2040}-1\)
consecutive indices on a fixed tag, since the interval
for \(b\) has length \(2^{2045}\) and step 18.

At seven the pair forbids at most four residues. For the
four-position change the forbidden normalized residues
are exactly \(1,2,4,6\). At all other split primes up to
\(2^{45}\) allow eight roots, and at inert primes none.
By the [prefix and mass bounds](quadratic_line_radius_strip_singular_grid_shortscan.md)
the mass above seven is at most \(M=4(2.77-2/7)\).
The extra negative log of the product is bounded by
\[
 \sum_{p\ge17}\frac{32}{p(p-8)}
 \le4\sum_{j=9}^{16}\frac1j<13-M
\]
using \(-\log(1-u)-u\le u^2/(2(1-u))\). Handle seven
exactly and use order 41 for the other primes. Since
\(e<11/4\), the lower density after truncation exceeds
\[
 \frac37(4/11)^{13}-M^{42}/42!>8.3255\cdot10^{-7}.
\]
CRT rounding costs at most \(7\sum_{j=0}^{41}2^{48j}<2^{1972}\)
positions. This certifies over \(2^{2019}\) disjoint changes
per tag for each weakened system, all members surviving
TF45. Even an interval of \(2^{2039}-1\) such indices
leaves more than \(2^{2018}\). In the four miniature
tests 34 pairs and 33 quadruples survived through seven.

## What a mask reading buys on the actual scan

In the 2040-bit start range, \(b=9+18(u+i)\) gives
\(w/2^k<1/16\). This is the second interval above.
A signed color at \(k-1\) **alone** isolates that position
within the band. Its nearest other possible representative
is at distance \(9\cdot2^{k-2}\), beyond the band even
after subtracting \(w\). The first counterexample above
uses larger prefixes, outside this scan.

Every two distinct targets in one scan are separated
by less than the lattice step \(D\). They therefore belong
to different components. Each permitted single-cell parity
reading at the two stated depths touches at most one
target. For an exact XOR of \(m\) selected bits, at least
\(m\) such readings are required in the arbitrary-bit
model, even adaptively. Otherwise flipping an untouched
target preserves the answers. The singleton colors attain
the bound. Shallower **aggregate** readings spanning several
lattices would be an additional operation, outside this
two-depth access model.

A fully populated four-block schedule with all earlier
blocks even can use all \(2^{22}\) individual readings
if one acquires each block in full and caches it. The
193.92–201.61 days left on the projected budget allow
3.99–4.15 seconds per position for that strategy. This
is an operation target. Computing even one mask at this
depth, restricting it to the sieve, and distinguishing
prime flags from square cofactors remain unpriced.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_bandmask.py
~~~

One run used .03 M4 CPU, .05 wall seconds and peak
RSS 18,104,320 bytes. No large powers or accelerator.
