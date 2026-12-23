# A joint finite reader for both signs and all multipliers

## Protocol · December 20, 2026

The two square lifts in the [ordinary dissection](prime_norm_window_wheel_quarticordinary.md)
agree through the physical band. Instead of constructing
the full modular functions, recover the surviving coordinate
pairs directly. Use \(X=2^a,\ M=4X^3,\ b=1+vX^2+tX^3\),
\(t=(-1)^a s\) and the physical 633 pairs \((v,s)\).
Require all positive \(x,y\) with \(x\) odd at every
\(x^2+y^2=b+Mn,\ 0\le n\le X/4\). At \(n=X/4\)
return ordinary and primitive parities. The latter should
give exactly the FLINT primality label, including when
ordinary parity admits an extra hit.

Try one joint three-dimensional box per low prefix instead
of [one affine line per label and prefix](prime_norm_window_gaussian_lifts.md).
Sign \(x\) uniquely to give \(x=1+8h\), and take
\(y=4w>0\). Fix \(w\bmod D,\ D=2^d\) with
\(X\le D\le X^2/16,\ 16D^2\mid X^3\).
Lift \(h+4h^2+w^2=0\bmod D\) once. Use the two high
coordinate indices and \(v\) as three lattice coordinates.
All multipliers share the lift and both cubic signs agree
to this accuracy. Try to prove an elementary bound
\(O(D+V X^4/D^2)\) on the **total** work before bit costs
for all \(|v|\le V\). Include generated outside points,
rank defects, identical high coordinates and empty boxes.
Compare to the balance for single-multiplier searches.
The prime-researcher agent proposed counting differences
from one point per occupied prefix. Test that argument
in the signed coordinates, especially the high-valuation
exceptions.

* Use a low-priority M4 thread and exact integer decisions.
  For each reduced basis check lattice equality and the
  orthogonal length inequalities used in the work proof.
  Require agreement with a separate enumeration that fixes
  one coordinate and solves the shared low congruence.
  Count missed and extra points, empty prefixes, all
  modular hits, all positions, terminal pairs, ordinary
  and primitive errors. Explicitly test negative signed
  first coordinates and exclusion of the zero second
  coordinate. Test whether any height in the controls
  permits discarding odd or even low prefixes globally.
* Start with \(a=8,\ D=1024,\ V=7\). Then test all
  \(V=239\) at \(a=8\) and if the pilot permits at
  \(a=9,\ D=2048\). Use all allowed rows and check
  the rectangular modular screen even on the excluded
  multipliers. Extend to \(a=10,11\) on \(V=7\) with
  \(d=\lfloor(3a-4)/2\rfloor\). Bound cost before each
  scale. Require at least one supported multiple-point
  prefix. Do no fitting or inference on unresolved labels.
* For actual batching compare the work bounds at both
  ends of the 26 bins, charging the prefix walk, basis
  construction, branching, exact filters, output and
  replay. Compare any claimed savings against the full
  [calendar](prime_norm_window_wheel_quarticturn.md).
  No target primality powers, GPU or cloud work. A
  smaller exponential bound alone gives zero speed
  credit to the discovery estimate.

## A single walk over the multiplier band

The two sign choices can share a reduced lattice across
**all** \(2V+1\) multiplier values. The total number of
enumeration nodes for one exponent, including branches
outside the requested box, is
\[
 O\left(D+(2V+1)X^4/D^2\right).
\]
Each node and prefix costs polynomially many bit operations
in \(a+\log(2V+1)\). Balancing gives order
\((2V+1)^{1/3}X^{4/3}\) up to bit costs when the chosen
power of two fits the common congruence. Direct coordinate
expansion has order \(X^2\) even for one row. The
[earlier individual lift](quadratic_line_fourth.md) already
achieved exponent \(4/3\) in \(X\) for a related norm.
Here the gain is joint dependence on the multiplier width.

### The exact box

Let \(R=X^2+X-1\). For every physical row all the required
positive norms are below \((X^2+X)^2\). Since they are
one modulo 16, \(4\mid y\) and exactly one sign of the
odd coordinate gives \(x=1\bmod8\). Use this signed \(x\)
throughout and recover its absolute value at output.
Set \(B=X^2/(16D)\). For each \(0\le s<D\), solve
\[
 h_0+4h_0^2+s^2=0\bmod D,\qquad 0\le h_0<D.
\]
The difference quotient is odd, so each residue has a
unique lift, found by Newton doubling. Put
\[
 \alpha=1+8h_0,\quad C=(h_0+4h_0^2+s^2)/D,\qquad
 x=\alpha+8Dk,\quad y=4(s+Dj).
\]
The exact bounds are \(|x|\le R,\ 1\le y\le R\).
Both indices have spread at most \(4B\), since
\(D\ge X\). The first \(j\) is one at \(s=0\) to
remove the axis. The full affine condition is
\[
 \alpha k+2s j=Bv-C\bmod D .
\]
Indeed the norm is
\(1+16D(C+\alpha k+2s j+D(4k^2+j^2))\).
The desired class modulo \(16D^2\) is \(1+vX^2\),
independent of both the sign and the normalized index.

At each retained point divide the norm minus \(1+vX^2\)
by \(X^3\). Reject a remainder or an even quotient.
An odd quotient has the unique form \(4n+t\) for
\(t=\pm1\). Keep \(0\le n\le X/4\) and
\((v,(-1)^a t)\) in the physical list. This recovers
the finite section without carrying along either square
lift. Each pair appears once per admitted index. At the
last index, summing only coprime pairs modulo two gives
the [proved primality bit](prime_norm_window_wheel_quarticgaussian.md).
The same enumeration can stream that bit without storing
a prefix or using the comparison table.

### Why the enumeration cost includes the discarded points

Let \(W\) be the larger of the two integer spreads and
\(R_0=VW\). In order \(j,k,v\), subtract each interval
midpoint and scale by \(2V,2V,W\), respectively.
The resulting box lies inside \([-R_0,R_0]^3\). With
\(T=-2s/\alpha,\ U=B/\alpha\bmod D\), the difference
lattice has basis
\[
 (2V,2VT,0),\quad(0,2VD,0),\quad(0,2VU,W).
\]
The intercept is \(-C/\alpha\bmod D\) in the second
index, with the midpoint correction as above. In the
[implementation](prime_norm_window_wheel_quarticjointbox.py),
FLINT supplies a reduced basis \(b_1,b_2,b_3\).
Exact congruences and determinant equality certify that
it generates this same lattice. Use normals
\(b_1,\ (b_1\times b_2)\times b_1,\ b_1\times b_2\)
oriented to have positive dot product with the respective
basis vectors. These point along the Gram–Schmidt
directions, of lengths \(t_i\) before normalization of
the basis residuals. The program checks
\(\|b_i\|\le2t_i\) by squared integer comparisons.
Such bases exist by fixed-dimensional LLL reduction
with the usual \(3/4\) and \(1/2\) parameters.

Visit the third, second and first coefficients in that
order. For normal \(n_i\), the residual point \(P\)
must satisfy \(|n_i\cdot P|\le R_0\|n_i\|_1\).
The yet unchosen basis vectors are orthogonal to \(n_i\).
Two integer divisions therefore give an inclusive range
covering every valid coefficient, of cardinality at most
\(1+2\sqrt3 R_0/t_i\). The whole tree costs at most
four times the product of those bounds. Empty levels
are included.

Conversely the distinct kernel vectors
\(\sum_i c_i b_i,\ 0\le c_i\le
\lfloor R_0/(3\|b_i\|)\rfloor\)
lie in the radius-\(R_0\) ball. Their count bounds that
product up to an absolute constant, using
\(\|b_i\|\le2t_i\). Thus it suffices to count kernel
vectors with index differences
\(|J|,|K|\le4B,\ |m|\le2V\), where
\[
                 \alpha(s)K+2sJ=Bm\bmod D.
\]
The following argument came from the prime-researcher's
difference count. It does not rely on random residues.

* If \(B\nmid J\), put \(i=\nu_2(J)<\log_2 B\).
  Necessarily \(2^{i+1}\mid K\). For fixed \(J,K,m\),
  divide the congruence by \(2^{i+1}\). The term in
  \(s\) is now an odd multiple of \(s\). The other
  variable part changes by a multiple of eight times
  the two-part of a change in \(s\), since subtraction
  of the low root equations gives the same divisibility
  for the change of \(h_0\) as for the change of \(s\).
  The sum therefore preserves the first differing bit
  and takes each value once modulo \(D/2^{i+1}\).
  Exactly \(2^{i+1}\) prefixes solve the condition.
  There are at most \(8B/2^{i+1}+1\) choices of \(K\).
  This gives \(O(B)\) solutions per \(J,m\) and
  \(O((2V+1)B^2)\) in total.
* If \(B\mid J\), then \(B\mid K\) as well. The two
  indices have at most 81 joint choices. For each
  prefix, \(m\) lies in one class modulo \(D/B\).
  This contributes \(O(D+(2V+1)B)\) including the
  zero vector and coincident high coordinates.

Summing proves the claimed bound. The extra rectangular
term at \(s=0\), negative coordinates, multiple compatible
multipliers and multiple points in one row are handled
by exact endpoint tests. No determinant or distribution
hypothesis on the actual primes is needed.

## Checks on finite outputs

The independent reference inverted \(h+4h^2\) by a
table modulo \(X^2/16\), then enumerated all admissible
signed first coordinates per positive second coordinate.
Every generated modular triple agreed, including the
excluded multipliers. A separate prime-researcher
calculation tabulated the first coordinate by
\(1-x^2\bmod X^2\). It gave the same two full-panel
modular, finite, occupied and odd counts, including
the terminal positions.

| \(a,V\) | \(D\) | Leaves | Modular triples | Finite terms | Occupied | Odd | Endpoint terms | Ordinary odd | Prime |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, 7 | 1,024 | 10,753 | 3,945 | 701 | 282 | 109 | 11 | 3 | 3 |
| 8, 239 | 1,024 | 313,579 | 123,802 | 32,176 | 13,469 | 5,022 | 677 | 105 | 93 |
| 9, 239 | 2,048 | 1,443,940 | 492,894 | 63,646 | 25,112 | 8,706 | 657 | 87 | 73 |
| 10, 7 | 8,192 | 46,080 | 15,690 | 2,848 | 1,076 | 348 | 23 | 3 | 3 |
| 11, 7 | 16,384 | 185,911 | 61,279 | 5,461 | 2,008 | 627 | 18 | 2 | 2 |

All primitive terminal parities matched FLINT. The
full-panel false marks dropped from 12 and 14 to zero.
Negative first coordinates accounted for 327 and 334
terminal terms. Neither low parity can be thrown away.
The 93 primes split 52 and 41 by even and odd \(w\),
the 73 split 32 and 41. In both full panels all
prefixes had modular hits, with maxima 160 and 320.
The smaller bands had 75, 1,469 and 1,207 empty
prefixes. The pilot at eight is part of the full panel.
The counts test a deterministic formula, with neither
model training nor extrapolation of prime frequencies.

### Cost

Choose
\[
 d=\min\!\left(\left\lfloor(3a-4)/2\right\rfloor,
 \left\lceil(4a-4+\lceil\log_2(2V+1)\rceil)/3\right\rceil\right).
\]
The toy heights use the first branch. In the full panel
at eight and nine the final joint walks took .1071 and
.4100 CPU seconds, compared with .0170 and .0634 for
the table reference. At ten and eleven in the narrow
band the walks took .1083 and .2965 against .1835 and
.7992 seconds. These comparisons cover modular point
generation. With exact filtering, reference comparison
and primality checks the latter two runs took .306
and 1.141 seconds. The local timings include Python and
FLINT overhead.

For \(V=239\) on the 26 bins the second branch wins.
The walk visits \(2^{110730938}\) prefixes at the
first exponent and \(2^{110872931}\) at the last.
Balancing separately for the 474 distinct multipliers
and sharing each sign pair would visit 59.25 times
as many prefixes under this rounding convention.
This is a 98.3122% reduction in **prefix count**.
Reduction and clipping now operate in dimension three.
No measured 59.25-fold runtime improvement follows.

The [single-proof budget](prime_norm_window_wheel_quarticthreeforms.md)
leaves 10,939,577.84 seconds after charging screening
preparation, one general-field primary, all setup,
handoff, corrections, reserve and independent proof.
At the assumed rates the exact reader needs 7,658,580
of the 9,306,635 eligible TF17 inputs or 7,233,103 of
8,790,679 at TF18. A full sweep of all 106,496 exponents
has 102.723 seconds per joint panel. Even a single
prefix walk on one exponent is infeasible before
charging roots, basis reduction, branching and output.
Retain [269,031.04 projected years at .500091001](prime_norm_window_wheel_quarticturn.md).
There is no new target verdict or discovery speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticjointbox.py
~~~

The first pilot's .032 CPU seconds inside the comparison
supported extending to the two full panels. Those took
under one CPU second inside the comparisons, permitting
the two larger narrow checks. All four parent processes
including the final consolidated replay cost 6.34 CPU
and 6.57 wall seconds on one M4 thread, peak 69,107,712
bytes. No GPU or cloud. Next test whether the number of
distinct occupied positions itself is prohibitive before
parity, using explicit families of actual surviving pairs.
