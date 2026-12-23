# Certifying an angular grid for one folded product

## Protocol · 2026-12-19

For the independent rotation construction, obtain sixteen
distinct primes \(p_j=a_j^2+3b_j^2\), \(0\le j<16\).
Take \(a_j\) odd starting at \(2^{90}+1\), in increasing
order, and \(b_j\) the multiple of four nearest to
\(a_j\tan(\pi/2^{j+2})/\sqrt3\). Limit each search
to 4,096 proposals. Use FLINT's proved primality test.
Prove the angles accurate within \(2^{-70}\) radians,
using directed rational enclosures independent of
floating-point trigonometry. Require
\(2^{80}<p_j<2^{184}\). Bound the scaled period and
produce the public integer
\(\lfloor2^{80}\sin^2(\pi/2^{17})\rfloor\).
No full-sized candidate tests.

For a reduced instance multiply by \(97\cdot337\)
from \((7,4),(17,4)\). Compare all positive lifts of
each original norm by direct enumeration at the new
radius. Test the one-sided angular cutoff using only
the first coordinate on the left and a single fixed
bound on the right. Check the lifted product against
directly clipped points, and the one-to-one assignment
outside the angular uncertainty interval. Charge every
uncertain original direction, even where its bit is
unchanged. Take steps 192 and 384, four consecutive
positions and every positive anchor seven modulo 24
below the step. Include all non-coprime inputs as a
separate control. Test omitting the sloping cutoff at
fixed upper radius. Record any discrepancy, exact
setup cost and the unresolved arithmetic of the read.

## Construction and replay

The [angle derivation](prime_row_unwrap.md) specifies
the bijection and the filtered quotient. The
[integer replay](prime_row_angles.py) constructs the
actual multipliers. Put \(R=2^{192}\) and begin with
\(c=\cos(\pi/2)=0\). For an enclosure \(L\le Rc\le U\),
bound \(R\cos(\arccos(c)/2)\) by taking integer
square roots of \(R(R+L)/2,R(R+U)/2\), adding one
at the upper endpoint. Before the update the slope is
\[
 \tan(\arccos(c)/2)/\sqrt3
       =\sqrt{(1-c)/(3(1+c))}.
\]
Evaluate the decreasing expression outward on the same
scale. Both ends rounded to the same multiple of four
after multiplying by \(a_j\) at every proposal. If
\(t\) ranges over the two scaled slope endpoints, check
\[
       2^{71}\max_t |a_jt-b_jR|<a_jR .
\]
The Lipschitz bound for arctangent and \(\sqrt3<2\)
give the requested angular accuracy.

The successful proposal indices in order, starting
at one with \(a_j=2^{90}+2i_j-1\), are

~~~
94 23 214 22 38 26 188 4 112 217 85 71 40 20 11 64
~~~

All sixteen prime proofs passed in 1,229 proposals.
The product has **2,882 bits**. Both enclosures of
\(2^{79}(1-\cos(\pi/2^{16}))\) have integer part
**694511667102007**. Use this numerator over \(2^{80}\)
for the exact unary test. For the original wide draw
\(s>X/2^{30}\), so the normalized lifted period
\(Ps/32>2^{332195654}\). Explicit dense multiplication
is more expensive than the original method. These
constants settle the existence and setup of the
rotation grid, leaving the implicit calculation open.

In the toy panel both deviations from the ideal angles
are below \(1/64\) radian, as checked with the same
directed slopes. Ideal boundaries for the source angle
\(\phi\) are multiples of \(\pi/4\). The test
\(|\sin(4\phi)|\le1/8\) covers the sum of the two
errors with slack for rounding. Squaring gives
\(1024uv(u-v)^2\le(u+v)^4\) for \(u=4x^2,v=3y^2\).
Direct enumeration found 340 lifts on 94 coprime
labels. All 83 sources outside the uncertain region
had exactly one selected image. Two sources were
uncertain and one lost the one-image property.
Both shared-prime labels failed the naive fourfold
count. The modular filter matched direct angular
clipping on every row. Using a fixed vertical cutoff
alone changed 27 label parities.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_row_angles.py
~~~

The combined small replay and prime construction used
.23 M4 CPU seconds, .38 wall seconds and 32,866,304
bytes peak RSS. This timing excludes arithmetic on
physical labels.
