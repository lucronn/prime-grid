# Counting a high-word interval of the signed Euler roots

## Protocol · 2026-12-19

For the [Riesel windows](quadratic_line_radius_strip_singular_riesel_window.md)
test a grouped tally of
\(2i(3i-1)+j(2j+1)=r+hQ\). Predict that a low
prefix of modulus \(L=2^{a-2}\) leaves at most one
line per prefix after lifting to \(L^2\). Count
the entire remaining selection with an integer
quadratic and dyadic classes. Bound the total
number of candidate points if a packed block is
requested. Check how far the prefix modulus can be
reduced while preserving the single-line property.

* At \(a=5,6\) and fresh \(a=7\), take all draws
  at widths \(2^w,\ 1\le w\le a-4\). Compare every
  interval's integer count with direct positive
  norm counts. Check the packed mask with the
  full-root scan before and after the same small
  sieve. Include negative controls dropping lifts
  or taking only the first point of a line.
* Check the quadratic-class identity over small
  moduli, including repeated and constant cases.
  At larger miniature heights test the geometric
  obstruction for smaller prefixes and a sparse
  selection of complete blocks. Reject on any
  mismatch. Use only one low-priority thread and
  no target powers or large search.

## One line per low word

Write \(F(i,j)=6i^2-2i+2j^2+j\) for signed \(i,j\).
Use the window's \(a\ge5,\ n=2^w,\ K=3a-5-w,\ Q=2^{K-3}\)
and \(r=(C-7)/24\) with \(0\le r<Q\). Here \(L\) denotes
the low prefix modulus, \(L=2^{a-2}\). For \(1\le w\le a-4\),
\[
 L^3=4nQ,\qquad R=Q/L^2=2^{a-4-w},\qquad
 E=r+(2n-1)Q<L^3/2 .
\]
The target is the number of pairs with \(F=r+hQ\) for
any interval of integers \(h\) in \([n,2n-1]\). Its parity
gives the XOR of the corresponding marks. Indeed
\(24F+7=4(6i-1)^2+3(4j+1)^2\), with exactly one signed
representative of each positive odd norm solution since
the first coordinate is prime to three.

For \(0\le i_0<L\), solve \(F(i_0,j_0)=r\bmod L\) in
\(0\le j_0<L\) by the [window's Newton lift](quadratic_line_radius_strip_singular_riesel_window.py).
The difference quotient of \(2j^2+j\) is odd, so this
root is unique. Substituting \(i=i_0+Lu,\ j=j_0+Lv\)
and lifting to \(L^2\) gives the translated lattice
\[
 v=\mu u+c\bmod L,\qquad
 \mu=\frac{2-12i_0}{4j_0+1},\qquad
 c=\frac{(r-F(i_0,j_0))/L}{4j_0+1}\pmod L .
\]
Impose the rectangle \(6i^2-2i\le E,\ 2j^2+j\le E\).
Its widths in \(u,v\) have product
\[
 \frac{\sqrt{1+6E}\sqrt{1+8E}}{6L^2}<L .
\]
The doubled area of a triangle in a rectangle is
at most its area, by maximizing over the corners.
Three noncollinear lattice points have doubled area
at least the determinant \(L\). Thus **all** the points
of the lifted lattice in this rectangle lie on one line.
The \(v\)-width is less than \(L\), giving at most one
point for each \(u\). Convexity makes the sorted points
a consecutive arithmetic progression along the line.

For \(u_{\min}\le u<u_{\min}+s\), the point count is
\[
 \sum_{k=0}^{s-1}\left(
 \left\lfloor\frac{v_{\max}-c-\mu(u_{\min}+k)}L\right\rfloor
 -\left\lfloor\frac{v_{\min}-1-c-\mu(u_{\min}+k)}L\right\rfloor
 \right).
\]
Two [Euclidean floor sums](pell.py) suffice. Binary
search on \(s\) recovers at most the first two points
regardless of the progression length. All bounds use
integer square roots, division and exact signs.

## Grouped count after the last lift

For a nonempty progression of length \(m\), use its
first point \((i,j)\) and step \(L(d,e)\) in the original
coordinates. For \(0\le t<m\),
\[
 \begin{aligned}
 P(t)&=\frac{F(i+Ldt,j+Let)-r}{L^2}=At^2+Bt+C_0,\\
 A&=6d^2+2e^2,\qquad
 B=\frac{(12i-2)d+(4j+1)e}{L},\qquad C_0=\frac{F(i,j)-r}{L^2}.
 \end{aligned}
\]
Both \(B,C_0\) are integers by the two lifted points.
For a singleton take \(A=1,\ B=0\) on \(t=0\).
The constraint \(P(t)=0\bmod R\) is a union of at
most **two disjoint dyadic progressions**.

1. Divide \(A,B,C_0,R\) by their common gcd. At \(R=1\)
   every remaining \(t\) works.
2. For odd \(B\) each root modulo two lifts uniquely
   by the odd derivative \(2At+B\). There are at most two.
3. For even \(B\) and even \(A\), \(C_0\) is odd and
   there are no roots. Otherwise the unique possible
   digit is \(b=C_0\bmod 2\). Substitute \(t=b+2s\)
   and return to step 1. All coefficients are now
   even, so the modulus decreases. Compose the affine
   substitutions to return to the original \(t\).

The extra threshold \(h\le H\) gives
\[
 (2At+B)^2\le B^2+4A(HR-C_0).
\]
A negative right side gives an empty interval. Otherwise
intersect the integer interval from its square root with
\([0,m-1]\) and count each progression by floor differences.
Two such thresholds give one requested interval without
visiting its separate roots. The work is
\(O(L\,\mathrm{polylog}\, E)=O(E^{1/3}\mathrm{polylog}\, E)\)
bit operations and polynomial space in \(\log E\) for one
query. The old signed loop takes order \(\sqrt E\) inputs.

## Cost of the complete bit block

The total number of rectangle points for **all** low
words is less than \(5L\), before the last lift. To see
this, two distinct prefixes differing by \(2^s\) times
an odd number have \(j_0\)'s equal modulo
\(\min(L,2^{s+1})\). This follows by subtracting the
two form congruences. In the slope difference the
numerator change \(12(i_0-i'_0)\) has valuation \(s+2\).
The term from changing the denominator vanishes modulo
\(\min(L,2^{s+4})\). Hence the slopes coincide modulo
\(2^{\min(\log_2L,s+2)}\) and differ at the next bit if
it exists. All slopes are \(2\bmod4\), each occurring
exactly four times.

Choose the first point of each nonempty prefix and
subtract it from all later points, in \(u,v\) coordinates.
Their differences obey \(1\le d\le D_u,\ |e|\le D_v\)
for integral spans \(D_u<\sqrt{L/2},\ D_v<\sqrt{2L}\)
by \(4i^2\le E,\ j^2\le E\) on integer points.
For \(s=v_2(d)\) the condition \(e=\mu d\bmod L\)
requires \(e=2^{s+1}\bmod 2^{s+2}\). At most
\(2D_v/2^{s+2}+1\) values qualify and each is compatible
with at most \(4\cdot2^s\) prefixes. As \(2^s\le d\),
the total including first points is at most
\[
 L+2D_uD_v+2D_u(D_u+1)<5L .
\]
For a packed answer one can therefore traverse only the
accepted progressions and toggle bit \(P(t)/R-n\) when
in range. This has the same asymptotic time with a
mutable output array and an additional \(n\) bits of space.
The small checker uses Python integers and also sweeps
every sublevel to test all interval differences. Only
two low-root tables are needed in principle across draws,
since \(3r+1=(C+1)/8=0\bmod L/2\). The intercept changes
with the draw and streaming avoids storing such tables.

## How much smaller can the prefix be?

For \(L\ge128,\ n\ge4\), every dyadic \(M\le L/32\)
has a prefix with noncollinear points after lifting to
\(M^2\), even restricting to the real shell
\(r+nQ\le F\le r+(2n-1)Q\). For \(M\ge16\), the slope
argument at \(M\) gives a prefix with
\(\sqrt M\le\mu<\sqrt M+4\le2\sqrt M,\ \mu=2\bmod4\).
Use the basis
\[
  (1,\mu),\quad(k,\mu k-M),\qquad k=\lfloor M/\mu\rfloor .
\]
Its determinant has magnitude \(M\). For \(M\le8\)
use \(\mu=2,\ k=0\), representing the slope modulo \(M\).
Take the fundamental cell of this translated lattice
containing \((i,j)=(0,7L^{3/2}/16)\) in the original
coordinates. Its four vertices obey
\[
 |i|\le2M^{3/2}<L^{3/2}/80,\qquad
 |j-7L^{3/2}/16|\le4M^{3/2}<L^{3/2}/40 .
\]
These follow by summing the absolute coordinates of
the two basis vectors and scaling by \(M\). Substitution,
using \(L^{3/2}>1000\), gives
\(5L^3/16<F<7L^3/16\), inside the shell since \(n\ge4\).
The checker rounds the target ordinate down first and
verifies membership directly. Thus a uniform dyadic split
requiring collinearity **before** the last lift must use
at least \(L/16\) prefixes. The obstruction applies to this
specific geometric reduction. It leaves open cancellations
between different prefixes after the last lift.

## Reproduction and decision

The [checker](quadratic_line_radius_strip_singular_root_tally.py)
agreed with direct positive norm counts on every integer
interval. All packed bits matched the original full-root
loop, with the same sieve through 13 checked separately by
gcd. The controls take the first point only, or skip the
last lift and round \(P(t)/R\) down. Errors count differing
bits before sieving. At \(a=8,\ldots,11\) use \(w=2,3\)
and draw indices \(0,\lfloor J/3\rfloor,J-1\).

| Heights | Blocks | Labels | Intervals | Prefixes | Rectangle points | Marks after sieve | First errors | Rounded errors |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5, 6 | 112 | 288 | 560 | 1,664 | 861 | 89 | 35 | 46 |
| 7 | 448 | 1,536 | 4,352 | 14,336 | 7,540 | 360 | 180 | 370 |
| 8–11 | 24 | 144 | 552 | 5,760 | 3,188 | 24 | 26 | 74 |

All 4,680 coefficient triples modulo 2, 4, 8 and 16
matched direct residue sets including multiplicity checks
for overlaps. At \(a=9,\ldots,16\), widths \(w=2,a-4\)
and the same three draw choices, all 312 smaller-prefix
cells passed. The tests concern exact identities. Reused
labels across widths give no extra independent evidence
for prime density. There is no training, fitted ranking
or stochastic gain estimate. The low-priority M4 replay
took .74 CPU seconds, .82 wall seconds and 24,182,784
bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_root_tally.py
~~~

At \(a=110730937\), this replaces more than
\(2^{166096390}\) inputs by \(2^{110730935}\) prefixes
per draw. Even \(2^{60}\) entire prefixes per second
would need \(2^{110730875}\) seconds per block. The
[window budget](quadratic_line_radius_strip_singular_riesel_window.md)
allows 1,951,309 seconds for each of nine blocks at
\(w=26\), or 2,195,223 seconds for each of eight at
\(w=31,32\), with 85.74 days of modeled proof and
independent replay, one sieve day and 75 reserve days.
Its conditional discovery floors require actual block
acquisition. This approach fails that cost test. A next
test is whether grouping the four equal slopes can cancel
the lift-dependent intercepts under a common threshold,
then whether such grouping extends to many slope classes.

## Follow-up protocol

Over all draws sharing \(r\bmod L\), count collisions
within a slope class at the **same** high word and draw.
Predict that at most \(O(L^{-1/2})\) of represented
points can have such a partner. A sharper target is
a uniform bound of \(12(L^{3/2}/M)^3\) unordered pairs
per low-root family for dyadic prefix classes modulo
\(4\le M\le L/2\), including \(M=L/4\) for equal slopes.
Check the forced slope and bound on all points at
\(a=6,\ldots,9\), and record how many slope groups
produce no odd entry anywhere in their table.

## Cancellation within equal slopes is scarce

Fix a permitted \(\rho=r\bmod L\), put \(X=L^{3/2}\)
and consider **all** signed points with
\[
   X^2/4\le F<X^2/2,\qquad F=\rho\bmod L .
\]
Each gives a valid draw and high word by dividing by \(Q\).
Indeed \(3\rho+1=0\bmod L/2\) ensures that \(24r+7\)
is \(-1\bmod 2^a\). Two points occupy the same exact
address if and only if their integer \(F\)'s are equal.

Suppose two distinct points at the same address share
\(i\bmod M\). Their \(j\)'s coincide modulo \(M\) by
the odd difference quotient. Write their difference as
\(M(d,e)\), choosing the order with \(d>0\). Neither
coordinate difference can vanish by injectivity of each
univariate form on the integers. Subtraction gives
\[
 (12i-2)d+(4j+1)e+M(6d^2+2e^2)=0 .
\]
Comparing valuations gives \(v_2(e)=v_2(d)+1=s+1\).
Divide by \(2^s\) and reduce modulo \(2M\). The slope
is forced to be \((e/2^s)/(d/2^s)\bmod 2M\), so the
slope calculation above fixes \(i\bmod M/2\).

Since \(|i|<X/2,\ |j|<X\), there are at most \(X/M\)
choices of positive \(d\), at most \(4X/M\) nonzero
signed \(e\)'s, and at most \(1+2X/M\le3X/M\) choices
of \(i\) per displacement. Each then fixes \(j\)
uniquely by the displayed equality. This proves
the claimed \(12(X/M)^3\) bound per family.

For \(L\ge 1600\), the box
\(0\le i\le X/16,\ 2X/5\le j\le9X/20\) lies inside
the shell. Each \(i\) admits at least \(X/(40L)\)
values of \(j\) in the required low residue, yielding
at least \(L^2/640\) points. Each \(i\bmod M\) group
also has at least \(X/(32M)\) choices of \(i\), hence
at least \(L^2/(1280M)\) points. Every point of an
identically vanishing group must have a partner.
Twice the pair bound thus limits the fraction of
groups with zero parity at **every** address to
\[
 30720\,L^{5/2}/M^3 .
\]
At \(M=L/4\) the groups are exactly the equal slopes,
and this fraction is below \(2^{21}/\sqrt L\).
The proportion of all points with any partner inside
their slope group is below \(2^{20}/\sqrt L\).
These are aggregate bounds across the supply of draws.
They allow a particular block to be empty and do not
bound a direct computation combining unrelated slopes.

All 28 family and modulus bounds passed. At successive
heights 6 through 9, the equal-slope partner counts
were 25/117, 61/470, 112/1,858 and 256/7,435. All 120
slope groups contributed an odd bit somewhere. The
follow-up used .16 CPU seconds and .20 wall seconds,
with 23,543,808 bytes RSS. Total for the two runs was
.90 CPU seconds and 1.02 wall seconds. The replay now
includes both. A further reduction would need a way
to skip empty prefixes for a **given** draw or a
cross-slope identity respecting the high-word threshold.
