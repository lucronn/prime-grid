# Direct parity on the affine pieces of the wheel trace

## Protocol · 2026-12-18

Test the [wheel trace](quadratic_line_radius_wheel_trace.md)
as a scalar calculation after all alias cancellations. Predict
that one chart per exchange orbit modulo \(m=3^r\) suffices,
with \(m\) the least such power satisfying \(64m^3>X^2\).
Compare with rounding the ternary descent to half the height.
Keep both signs modulo eight, the actual selector, the local
wheel bits, both box conventions and the decoder tags as
controls. Require the exact final word and every individual
chart parity. A discrepancy rejects the proposed contraction.

* On \(a=9,11,13,17\), use one ternary drop and the
  [miniature wheel rule](quadratic_line_radius_wheel_trace.py).
  Use \(u=1,3,5\) and at most the first three positive odd
  slopes in range. Test the half-height calculation too at
  9 and 11. Compare with direct divisor counts and the
  original selected terms at every possible offset. Include
  the single weight for \(3\nmid ut\) and its failure
  on the other list.
* Check the affine-line identity at powers \(3,9,27\),
  the inverse graph's translations, powers of two and
  fixed classes under exchange. Test signed cyclic prefixes
  on the local primes 7, 17 and 23. Test the last quadratic
  digits on synthetic progressions with repeated or zero
  steps. Check an actual small shell at \(a=9\) for failure
  one ternary digit below the proposed precision. Count
  the effect of skipping the remaining digits and of
  mishandling fixed classes. Include a synthetic nonzero
  lift \(31\cdot190079\) at \(a=11\) and a mirrored
  two-entry segment in a fixed class.
* Bound chart and mask setup, all slopes, all batches and
  finite progression ends. One low-priority local thread,
  small arithmetic only and ball logarithms for target costs.
  No accelerator, new prediction data or ledger edits.

### Refinement before a second small replay

Move the equal signs modulo eight into \(H=2^p3^r\).
At \(p=3\), test the extra congruence \(de=N\bmod64\)
inside the affine chart, predicting a threefold reduction
in ternary classes at the target. At \(p=4,7\) test whether
all aliases can be dropped at the respective production
depths. For \(a=9,11,13,\ u=1\), use the first at most
two slopes and both box conventions. Compare chart vectors
with the original selected sums at \(3\le p\le7\) and
remove the local masks when the new congruence suffices.
Check orbit counts, the negative corner example and the
two target offset intervals. Bound the best ratio to the
continuous area cutoff for \(p\le16,64,128,512\).

## Take the scalar projection first

Use \(X=2^a,\ a=166096417,\ N=N_t=(X-1)^2-X(Lut)^2\)
from the [complete radius](quadratic_line_radius.md).
Write \(h=3^b,\ b=209590342-j\) at drop \(j=3\)
on full boxes and \(j=7\) on trimmed ones. All labels
are nonsquares, units at three and one modulo \(X\).
Keep both three-unit tests, the symmetric boxes and
\(d=e=\epsilon\bmod8,\ \epsilon=\pm1\). Every label
factorization satisfies these tests.

The original ordered trace weight is
\[
 D(d)\,[h\mid de-N]\,\omega^{(de-N)/h}\,
     (1+a_P(d)+a_P(e)),\qquad
 a_P(d)=\bigoplus_{\ell\mid P}[(d/\ell)=-1].
\]
Here \(D\) is the [trailing-bit selector](quadratic_line_radius_orientation.md).
Use the phase only on trace support. At every lift
\(de=N+8hk\), the [wheel certificate](quadratic_line_radius_wheel_trace.md)
makes the last factor \([k=0]\), so the phase can be
dropped. On units the following linear expansion holds
over \(\mathbb F_2\):
\[
 [de=N\bmod h]=\bigoplus_{v\bmod h}
                  [Nd+ev^2-2Nv=0\bmod h].
\]
Multiplication by \(e\) gives \((ev-N)^2=N(N-de)\).
Reflection in \(N/e\) cancels all but a possible fixed
point. Group by \(v\bmod m\) for \(m=3^{\lceil b/2\rceil}\).
Reflection pairs distinct classes unless \(ev=N\bmod m\).
In that class replacing \(v\) by \(v+mi\) leaves the
equation unchanged modulo \(h\), since \(h\mid m^2\).
There are an odd number of lifts. This gives the direct
half-height control with \(d=v,\ e=N/v\bmod m\)
and one affine congruence on the higher digits.

### Exchange of factor order

For any ternary \(m\mid h,\ m>1\), transposition maps
the chart \(v\) to \(w=N/v\bmod m\). Use \(v<w\)
once and impose \(d<e\) in a fixed chart \(v=w\).
Both orientations have identical box membership. At
zero offset exactly one satisfies \(D\), and the wheel
kills every other offset. The new weight is therefore
just \(1+a_P(d)+a_P(e)\). There are
\(m/3+[N=1\bmod3]\) orbits, each with two signs.
Indeed a unit square modulo \(m\) has two square roots,
and the squares are exactly the units one modulo three.

Two generates the units modulo \(m\), so reciprocal
dilations permute the formal inverse graph. A translation
by \((b_0,c_0)\) preserves it precisely when
\[
 c_0v^2+b_0c_0v+b_0N=0\bmod m
\]
for every unit \(v\). Taking \(1,-1,2\) forces
\(b_0c_0=0,\ c_0=-b_0N,\ 3b_0=0\bmod m\).
These suffice since \(v^2=1\bmod3\). At \(m\ge9\)
there are three translations, and at three only the
identity. No nonidentity pure translation or dilation
preserves every **ordered shell sum** after masking.
For \(d=1,\ 0<e<X^2\) the unoriented sum is supported
only at \(v=1\), with value one from \(e=N\).
For the original selector use the transposed slice
\(e=1,\ 0<d<X^2\). This tests reuse of individual
sums before exchange or any further cancellation.

## Shorter charts with quadratic tails

Choose the least \(m=3^r\) with \(64m^3>X^2\).
Here \(m^2\mid h\). In \(2^i\le d<2^{i+1}\) use
\(0<e<2^{2a-i}\). The trim splits the shell at
\(23\cdot2^i/16\) and shortens the upper part's
prefix to \(23\cdot2^{2a-i}/32\), strictly. Every
rectangle has area at most \(X^2\). In a chart
and sign put \(S=8m\) and write
\[
 d=d_0+Sx,\quad e=e_0+Sy,\quad
 y=-e_0d_0^{-1}x+\frac{N-d_0e_0}{S}d_0^{-1}\pmod R,
 \qquad R=\min(m,h/m).
\]
The starts are the first entries in the two intervals
with the prescribed residues and sign. The quotient
is integral. Since \(R\mid S\), this is the condition
\(de=N\bmod SR\). The affine lattice has index \(S^2R\),
equal to \(64m^3\) on the shorter list and \(64mh\)
at half height. Both exceed the rectangle area.

The determinant on three points of this lattice is
divisible by its index. Its absolute value, twice the
triangle area, is at most the rectangle area. Hence all
points in this intersection are collinear. Convexity
makes the intersection one finite arithmetic progression,
allowing a singleton or an empty set.

For \(y=cx+f\bmod R\) count the points in
\(0\le x<I,\ 0\le y<J\) by two
[Euclidean floor sums](pell.py),
\[
 \sum_{x=0}^{I-1}
 \left(\left\lfloor\frac{cx+f}R\right\rfloor
 -\left\lfloor\frac{cx+f-J}R\right\rfloor\right).
\]
Prefix bisection locates the first two occupied positions
in lexicographic order when present, including vertical
lines. Their difference is the step in this lattice.
Dividing out a coordinate gcd could introduce points
outside the lattice.

Write \(d=d_1+Pi,\ e=e_1+Qi\) for \(0\le i<C\).
The residual polynomial is
\[
 (d_1e_1-N)+(d_1Q+e_1P)i+PQi^2.
\]
Let \(g\) be the gcd of its coefficients and \(h\).
If \(g=h\), sum the segment. Otherwise retain the
digits \(i=j+3z\) on which the polynomial at \(j\)
vanishes modulo \(3g\), with the actual finite ends.
The new common divisor is at least \(3g\).
After division by \(g\) the reduction modulo three
is a nonzero polynomial. Two distinct roots are simple,
so each has at most one continuation at later levels.
A repeated root leaves a single branch before stripping
the next common power. Thus there are at most two live
progressions at any depth. One can iterate with a bounded
number of records. In a fixed chart \(d<e\) clips each
final progression by one linear inequality.

Start with the parity of the clipped length. For each
local prime on each side, a zero step modulo \(\ell\)
leaves a constant. Otherwise factor out the step and
sum the resulting unit-step residues by a cyclic prefix
table, including whole periods. XOR the step's bit once
per nonzero residue in the interval. All these residues
are units on trace support. The replay also checks the
correction at zero off support. The calculation avoids
looping through the individual terms of a long segment.

## Free low-word precision

When \(d=e=\epsilon\bmod8\), requiring \(de=1\bmod64\)
is the affine test \(d+e=2\epsilon\bmod64\).
Include it in the chart. More generally take
\(H=2^p3^r\) with \(3\le p\le a,\ r\ge1,\ 3^{2r}\mid h\).
Use \(v\bmod H\) in the two split signs with \(3\nmid v\)
and \(w=N/v\bmod H\). In the floor sums replace both
\(S,R\) by \(H\). This tests \(de=N\bmod H^2\)
and gives lattice index \(H^3\), so \(H>X^{2/3}\)
suffices. The quadratic tail still enforces the
remaining ternary digits.

There are \(H/6\) classes before exchange. At these
precisions \(N=1\bmod2^p\). Its square roots in the
split signs number two at \(p=3\) and four at larger
\(p\), by the valuations of two consecutive even
neighbors. The orbit count is exactly
\[
 H/12+[N=1\bmod3]
       \begin{cases}2&p=3,\\4&p\ge4.\end{cases}
\]
At \(p=3\) the ternary exponent drops from 69,863,447
to 69,863,446. This cuts the leading chart count
including both signs by a factor of three. Each offset
must have \(2^{2p-3}\mid k\) since \(h\) is odd.
Intersect with \([-9,18]\) and \([-729,1049]\)
at the two respective drops.

| Binary exponent \(p\) | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nonzero offsets left at drop 3 | 3 | 0 | 0 | 0 | 0 |
| Nonzero offsets left at drop 7 | 222 | 54 | 13 | 3 | 0 |

Once no offset remains, the parity after clipping is
just the parity of the segment length. All character
tables can then be omitted. The following ball-logarithm
calculation minimizes \(H/X^{2/3}\) over \(3\le p\)
up to each cap, using the least admissible \(r\) at each.

| Maximum \(p\) | Chosen \(p\) | \(r\) | Ratio to area cutoff |
| ---: | ---: | ---: | ---: |
| 3 | 3 | 69,863,446 | 1.332828162 |
| 16 | 9 | 69,863,442 | 1.053098794 |
| 64 | 47 | 69,863,418 | 1.024940932 |
| 128 | 66 | 69,863,406 | 1.011145605 |
| 512 | 486 | 69,863,141 | 1.000643496 |

## Scale and limits

The original half-height orbit counts before the two
sign loops have base-two logarithms at least
166,096,413.1217 and 166,096,409.9518 at drops three
and seven. The shorter pure ternary list has log count
above 110,730,942.0811 with 69,863,445 or 69,863,441
quadratic digits left. This reaches the classical
summatory-divisor exponent and the [midpoint study's](quadratic_line_radius_midpoint.md)
scale by a different scalar sum.

The mixed version with \(p=486\) still exceeds
\(2^{110730941}\) exchange orbits per slope. The area
criterion alone forces \(H/12>X^{2/3}/12\).
This bound is specific to visiting this list. In the
first construction one fewer ternary digit loses the
collinearity guarantee on an actual miniature. At
\(a=9,\ N=511^2-512\cdot17^2,\ m=9\), the points
\((577+72x,41+72y)\) with \((x,y)=(0,1),(1,5),(2,0)\)
are in the same chart of shell 9. Their index-coordinate
determinant is \(-9\).

Each chart uses a modular inverse and \(O(a)\) rectangles.
Allow \(O(a)\) prefix queries per rectangle and \(O(a)\)
integer divisions per floor sum. The residual test takes
\(O(a)\) rounds with bounded branching per segment.
All operands use \(O(a)\) bits. With characters, add the
shared wheel solve, \(O(\sum_{\ell\mid P}\ell)\) prefix
setup and storage and two local sums per prime per
terminal progression. With offsets removed only scalar
parities and one tag XOR per marked slope remain after
the chart counts. The replay stores a bit per chart for
comparison. A scalar implementation can XOR as it goes.

At 8,192 slopes and 1,024 charged draws an explicit sweep
would visit over \(2^{110730964}\) orbits. Streaming even
one bit per visit at 320 GB/s exceeds \(2^{110730897}\)
years. The [discovery budget](quadratic_line_radius.md)
allows 17,950–20,120 seconds per batch after reserves,
slot costs, deterministic proof and independent replay.
The calculation leaves the conditional .50539735 floor
dependent on the same unverified prime mean. A further
reduction would need to combine distinct charts before
the scalar test or replace the area criterion.

## Replay

The [first pass](quadratic_line_radius_wheel_chart.py)
matched all 50 chart vectors and 28 tagged-word comparisons
across 7,600 exchange orbits. There were 1,107,212 floor
sums, 61,793 occupied segments and 146 terminal progressions.
Of the coarse segments 5,279 had more than two points,
with maximum 4,041. Stopping before the residual digits
changed 22 bits. Applying the one-sided modulo-three
formula to the wrong list failed twice. The independent
small controls checked 728 affine identities, six inverse
graphs, 867 local prefix sums and 640 quadratic tails.
Dropping the fixed-class inequality loses the mirrored
pair \((1,73),(73,1)\).

The mixed pass matched 50 more chart vectors, with 85,674
floor sums and 4,407 occupied segments. These miniature
labels had **no admitted nonzero offsets**. A separate
synthetic check uses \(31\cdot190079=N+8\cdot3^{12}\)
at \(a=11\). The full box admits it, the sign at seven
cancels it, and the trim and the modulo-64 condition
each exclude it independently. The production offset
counts use the exact two integer intervals above.

The two M4 passes took 1.30 and .47 CPU seconds,
1.41 and .49 wall seconds, with 61,358,080 and
61,177,856 bytes peak RSS. Use the command below,
then append the argument **--mixed** for the second pass.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_wheel_chart.py
~~~
