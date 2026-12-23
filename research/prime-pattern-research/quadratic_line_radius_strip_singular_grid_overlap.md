# Dyadic parities across many centers

## Protocol · 2026-12-19

Give an idealized decoder exact dyadic row parities
all the way to the proof divisor, including the
odd-wheel proof residue. Allow many different
centers, arbitrary changes of height, all positions
outside the size band and direct readings of some
remaining labels. Ask if these masks alone force
any further individual mark.

* For distinct centers, predict at most four shared
  labels in **any one** residue modulo the proof
  divisor. Bound the number of representations of
  a fixed squarefree part by four in the same class.
  Use the logarithms of the odd prime powers as
  weights in a binary distance bound, and include a
  real size coordinate for the two-center problem.
  Test every shared-label and norm pair on centers
  \(8,24,\ldots,4088\) at depths four and five,
  then six and seven. Require examples where the
  rows overlap. Check all binary cuts on five words.
* Allow arbitrary powers of five in a center with
  \(5\nmid w\). Require at least one centered gap
  survivor on every three consecutive positions of
  a half-step progression, when \(A<D^3/8\).
  Check \(D=2^a,\ a=7,8\) then fresh \(9,10\) at the
  upper edge and at all \(8\cdot5^{2e}31^2\) below it
  for \(e=1,2\). Try odd multipliers 1, 3, 5 and an
  even-multiplier control on the second difference.
* Check an explicit three-position sieve through
  \(2^{128}\) by finite rational bounds. Compare
  inclusion–exclusion with enumeration on four small
  primes. Use two centers with a common label to test
  whether toggling it and private positions preserves
  every dyadic parity and both wheel categories.
  Reject any failed inequality or identity. Use one
  tiny local low-priority replay and no target powers.

The prediction is a limitation of information from
these parity masks and supplied bits. A prime proof
or an additional identity for the actual arithmetic
function can distinguish inputs that a parity oracle
alone treats identically.

Before replay add \(A=8696\) and \(50648\) to keep
the pair tests nonvacuous at depth seven. The first
has two norm-seven solutions, the second shares
labels 919 and 23 with \(A=1544\).

## What a complete table would determine

Fix \(X=2^{332192807}\), \(a=117510945\), \(D=2^a\),
\(Y=2^{25}\), \(P=\prod_{5\le l\le Y,\ l\ \mathrm{prime}}l\).
Take distinct centers
\[
             2X<A=8b\,31^{2j}<D^3/8,\qquad j\ge1.
\]
Require \(b>0\) odd, \(b=1\bmod3\), \(31\nmid b\),
and \(A\) a nonzero nonsquare at every wheel prime
at least five except 5 and 31. At five permit a
nonsquare or a multiple of five. This includes
the [oriented construction](quadratic_line_radius_strip_singular_grid_aligned.md)
and \(b=5^E b_0\) with \(5\nmid b_0\). Use positive
\(w<\sqrt A\), \((w,186)=1\), also excluding \(5\mid w\)
when five divides the center. All labels \(N=A-w^2\)
are seven modulo 24. Every prime is marked by
\(f(N)=\tau(N)/2\bmod2\).

Give a decoder the following information for free.

* Supply the exact parity at every dyadic depth
  through \(a\). At each depth also split into the
  two categories \(N=A-1\bmod3P\) and its complement.
  This includes the entire
  [specified proof class](quadratic_line_radius_strip_singular_grid_ray.md)
  at \(N=-1\bmod D\). The finest cells are indexed
  by \(c=N\bmod D\), \(c=7\bmod8\), and the category.
* Supply the exact bits outside \(N>X\), on labels
  divisible by any prime through \(2^{128}\), and on
  those divisible by any of up to \(2^{80}\) further
  primes per center. Include **all prime factors of
  \(b\)** in these lists. Thus \((w,A)>1\) is covered
  even for prime powers. Per-center disclosures
  concern that center's actual row. Also supply all
  bits failing the centered proof gap test at
  \(N=-1\bmod D\).
* Supply every bit on \(N=pz^2\) with positive
  integers \(z\) and \(p\le2^{2000000}\). This
  includes the [small prime part](quadratic_line_radius_strip_singular_grid_pair.md)
  exclusions, even without their sampling assumptions.
  Finally allow direct readings at arbitrary positions.

For at most \(2^{2074944}\) centers and the same
number of direct readings in total, **each finest
cell still has more than \(2^{2074947}\) unrevealed
labels occurring at no other center**. These are
called private below. This is a count of available
positions, with no assumption of random primes.
For every remaining individual bit, two assignments
of the unrevealed binary values agree on the
entire parity transcript and all supplied bits,
and differ at that bit. Consequently even an
exact evaluation of these masks through the proof
precision would still need more information for
localization.

The bound applies to deductions from masks and
given readings. The alternate assignments need
not be values of the divisor function. Other
arithmetic identities, further filters, smaller
intervals, deeper masks or a proof on a chosen
label give additional information. A directly
certified prime would already resolve the search.

## Why changing heights does not isolate a label

For two heights of the same \(b\), the two precise
odd-wheel categories \(N=A-1\bmod3P\) are disjoint
across the centers. A shared label would require
\(P/(5\cdot31)\mid 31^{2|j-k|}-1\).
The left side exceeds \(2^{47999992}\) by the
[wheel estimates](quadratic_line_radius_strip_ternary_line.md).
The center ratio is below \(2^{20340026}\) by the
allowed range. The argument removes five even
when it divides \(b\) to a high power.

The following stronger bound includes **different**
\(b\)'s and intersections with another center's
unrestricted row. For any fixed odd \(c\bmod D\),
two distinct centers have at most four shared
labels in this residue. The proof uses a weighted
binary distance. For five words of total coordinate
weight \(W\), the sum of their ten pair distances
is at most \(6W\), since a binary cut separates at
most six pairs. For three words the corresponding
maximum is \(2W\). A real coordinate with distance
given by absolute difference can be included with
weight equal to its range. Split it at each gap
between successive values and use the gap as the
weight of that cut.

Let \(A<B\), \(\Delta=B-A\). Write each shared
label as \(A-w_i^2=B-v_i^2\). Choose the signs of
\(w_i,v_i\) separately to make them one modulo four.
All \(w_i\) now coincide modulo \(D/2\) since their
squares agree modulo \(D\) and the sum of two of
them has valuation one. The same holds for \(v_i\).
Set
\[
     R_i=v_i+w_i,\qquad L_i=v_i-w_i,\qquad R_iL_i=\Delta.
\]
Here \(v_2(R_i)=1\). For distinct labels,
\[
  0<|(R_i-R_j)(L_i-L_j)|=
          \frac{\Delta(R_i-R_j)^2}{|R_i R_j|}.
\]
Its valuation at two is at least \(v_2(\Delta)+2a-4\).
At each odd \(q^e\parallel\Delta\), put
\(l_i=v_q(R_i)\). The product has valuation at least
\(\min(l_i,l_j)+\min(e-l_i,e-l_j)=e-|l_i-l_j|\).
Use \(e\) binary coordinates of weight \(\log_2 q\)
to encode \(l_i\) via the indicators \(l_i\ge1,\ldots,e\).
Append the real coordinate \(r_i=\log_2|R_i|\).
The same product is at most
\(4\Delta\,2^{|r_i-r_j|}\), giving pair distance
\[
       \sum_{q\ {\rm odd}} |l_i-l_j|\log_2 q
                    + |r_i-r_j| \ \ge\ 2a-6 .
\]
Both \(|R_i|\) and \(|L_i|\) are below \(2\sqrt B\).
Thus the real coordinate range is at most
\(\log_2(4B)-\log_2\Delta\). The whole weight is
at most \(\log_2(4B)<3a\). Five labels would imply
\(10(2a-6)<6\cdot3a\), impossible. For the original
fifteen-bit envelope \(B<2^{332197929}\) even three
are impossible since \(3(2a-6)>2\log_2(4B)\).
The other row may be measured as a whole because
every shared label considered here already has the
prescribed residue at the first center.

### The square-cofactor debit

Fix \(p>0\) and a cell \(c\). After removing
\((w,A)>1\), suppose the remaining label is \(pz^2\).
Now \(w^2+pz^2=A\), \((pz,A)=1\), and \(p,z\)
are odd. Give both coordinates signs one modulo
four. As before, the signed \(w_i\)'s coincide
modulo \(D/2\), and so do the \(z_i\)'s.
For two distinct labels,
\[
 0<A-w_iw_j-pz_i z_j
   =\tfrac12\big((w_i-w_j)^2+p(z_i-z_j)^2\big)
   \le2A.
\]
The difference is divisible by \(2^{2a-3}\).
For each odd \(q^e\parallel A\) the ratio
\(w_i/z_i\) is one of the two roots of \(-p\)
modulo **the whole prime power**. Equal choices
force \(q^e\) to divide the displayed difference.
Weight the two choices by \(e\log_2 q\). Since
\(v_2(A)=3\), comparison with \(2A\) gives pair
distance at least \(2a-7\) and total weight below
\(3a\). Five labels are impossible by the same
cut count. This argument allows arbitrary powers
of five and 31. Squarefreeness of \(b\) is unnecessary
once all its prime factors have been screened.
The debit per cell is at most \(4\cdot2^{2000000}\),
including all positive \(p\) in that range.

## Enough positions survive the filters

Use \(0<w<\sqrt X\), so \(N>X\). Put \(m=3DP\).
For the category \(N=A-1\bmod3P\), require
\(w^2=1\bmod3P\) and \(w^2=A-c\bmod D\).
There are two roots modulo \(D/2\) of the latter
condition on \(w\) and two choices at every odd
wheel prime. The four roots modulo \(D\) pair
under translation by \(D/2\). With
\(\pi(2^{25})=2063689\), this gives \(2^{2063689}\)
progressions of step \(m/2\). In each, group
successive positions into disjoint triples.
As \(m<2^{166085108}\), each progression has more
than \(2^{11294}\) complete triples.

For the complement fix one of the dyadic roots,
\(w=1\bmod3,\ w=1\bmod31,\ w=2\bmod5\).
These conditions give a progression of step
\(465D/2\), with more than \(2^{48585448}\) triples.
It passes the wheel and misses the exact odd
proof residue at five. In particular \(5\nmid w\)
when the center contains \(5^E\).

### Centered gap

Each step is \(hD/2\) with \(h\) odd. Whenever
\(c=-1\bmod D\), write \(k=(N+1)/D=Dc'+t\) with
\(-D/2\le t<D/2\). A [gap failure](quadratic_line_radius_strip_singular_riesel_window.md)
means \(c'>0\) and \(t^2+4c'\) is square. Then
\(t=u-v,\ c'=uv\) for positive integers \(u,v\),
so \(|t|\le c'-1\). Since \(N+1\le A<D^3/8\),
we have \(c'\le D/8\). But on a triple,
\[
         t_2-2t_1+t_0\equiv -h^2 D/2\equiv D/2\bmod D.
\]
All three absolute values cannot be below \(D/8\).
At least one position passes. This is the reason
for using the half step. We first sieve all three
positions together, so that the gap survivor also
passes every smaller-prime screen.

### Finite triple sieve

Let a progression have \(T>2^{11294}\) complete
triples. For a prime \(Y<q\le2^{128}\), each of
the three positions excludes at most two classes
of the triple index modulo \(q\), since the step
and three are units. Call their union size \(r_q\le6\).
The primes in \((2^k,2^{k+1}]\) divide the middle
binomial coefficient at \(2^{k+1}\), so there
are at most \(2^{k+1}/k\) of them. Consequently
\[
 \lambda=\sum r_q/q\le12\sum_{k=25}^{127}1/k<20,\qquad
 \prod(1-r_q/q)>e^{-21}>3^{-21}.
\]
The product bound follows by
\(\log(1-x)\ge-x/(1-x)\). Stop inclusion–exclusion
at 81 primes, a lower bound. For the corresponding
product model the omitted error is at most the
next elementary symmetric sum, at most
\(20^{82}/82!<2^{-50}\). For actual triples the CRT
count for a subset differs from its product main
term by at most \(\prod r_q\) positions. Summed
through order 81 this costs at most
\(82(6\cdot2^{128})^{81}/T<2^{-676}\) in fraction.
Finally, \(2^{80}\) additional primes above this
bound remove a fraction below \(7/2^{48}\) by a
union bound including the endpoint terms. Thus
more than \(2^{-35}\) of the triples survive.

Before the square-cofactor, overlap and direct
reading debits, the two categories have more than
\(2^{2063689+11294-35}=2^{2074948}\) and
\(2^{48585448-35}\) eligible-size positions per
cell respectively. Subtract at most
\[
          4\cdot2^{2000000}+4\cdot2^{2074944}+2^{2074944}
\]
from each. The claimed private counts follow.

### Two subrows with a power of five

The [depth-29 and depth-30 plans](quadratic_line_radius_strip_singular_grid_single.md)
use the full dyadic proof residue without requiring
the old odd-wheel progression. Apply the argument
separately for each fixed \(a\). Use the single
\(465D/2\) progression as a subset of each dyadic
cell, and the same primitive condition \(5\nmid w\).
All primes in \(b\), including those larger than the
triple sieve bound, are included in the per-center
lists. The finite overlap and gap conditions hold
in both cases.

* At depth 29, take \(a=139000000,\ Y=2^{25}\) and
  \(2X<A<2^{416078889}<D^3/8\). There are more
  than \(2^{27096393}\) complete triples before
  the sieve. The same 81-term bound applies.
* At depth 30, take \(a=117510945,\ Y=2^{21}\) and
  \(2X<A<2^{352143029}<D^3/8\). Require the same
  wheel conditions through this smaller \(Y\).
  Now \(12\sum_{k=21}^{127}1/k<23\).
  Stop at 85 primes. The surviving fraction exceeds
  \(3^{-24}-23^{86}/86!-2^{-152}-7/2^{48}>2^{-39}\),
  since \(86(6\cdot2^{128})^{85}/T<2^{-152}\).
  The initial \(2^{48585448}\) triple bound applies.

Both plans therefore retain the stated private
lower bound for every dyadic cell, including the
one at minus one. The same result applies at
coarser depths. Each comparison concerns a fixed
finite family obeying the given height ceiling.

## Consequence for locating a mark

For any unrevealed label, change its bit. For each
center in which it appears, change one different
unrevealed private bit in the same finest cell.
These compensating positions are distinct and
affect no other center. Every supplied parity,
including all coarser ones, is preserved. This
applies also to an adaptive transcript after its
queries have been fixed.

For a quantitative worst-case comparison, fix
the center family and all free readings before
choosing private bits. Start all other unknowns at
zero. In each cell whose given parity still needs
one, put one mark uniformly in its private pool.
The construction realizes every consistent set
of these answers. With \(t\) direct bit tests and
one guess the chance of locating a new mark in
this comparison is at most \((t+1)/2^{2074947}\).
Before the first hit all tests follow the all-zero
path, so a union bound suffices even with randomized
test choices. This is an artificial distribution
for an oracle lower bound. It supplies no estimate
of actual prime density or of a polynomial-time
algorithm using the arithmetic of the labels.

## Finite checks

The [replay](quadratic_line_radius_strip_singular_grid_overlap.py)
uses integer products for all distance comparisons.
It found 3,504 shared-label pairs and 73 fixed-norm
pairs across the four depths. The largest groups
were three and two. All 13,338 odd-step gap triples
obeyed the second-difference test, including 38
at powers of five. There were 404 failed individual
entries. All 5,388 even-step controls gave zero
second difference modulo \(D\). The sieve check
used 128 subsets.

For a separate test of the linear ambiguity use
\(A=8\cdot625\cdot31^2,\ B=8\cdot1075\cdot31^2\).
The positions 61 and 1,861 give a shared label.
Take \(w<2000\) coprime to \(186b\), six dyadic bits
and split by \(w^2=1\bmod15\). There were 1,022
distinct labels in 32 cells with at least 30
private labels each. All 1,022 toggles preserved
the parities. These miniature counts check the
identities independently of the large-height
inequalities. The two subrow adaptations above
use the displayed bounds analytically.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_overlap.py
~~~

One low-priority M4 run used .09 CPU seconds,
.11 wall seconds and 29,212,672 bytes peak RSS.
No production powers, full sieve array, GPU, cloud
or training. An independent prime-researcher checked
the large inequalities and both subrow adaptations.
The exact rational survival floors exceed
\(9.5577\cdot10^{-11}\) and \(3.4663\cdot10^{-12}\).
The extra check took .04 M4 CPU and .05 wall seconds,
peak 17,088,512 bytes. For the two powered plans
these are counts in unsplit dyadic cells.
