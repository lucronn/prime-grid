# One affine line for a fixed pair of spin traces

## Protocol · 2026-12-19

Use the [integer spin join](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
to count at a **prescribed dyadic address** rather than
a prescribed exact joined trace. Given short signed
traces \(\tau_1,\tau_2\), predict a single affine
lattice for the two coordinates \(m,u\), after orienting
the cross coordinate by its odd part. When the norm
has enough known bits compared with the cross valuation,
predict at most one parallel line through the entire disk
after binary Gauss reduction. The full ellipse should
then give at most two solutions, independent of the
number of possible lifted long traces. Try gaining one
extra lattice bit by absorbing the last square digit in
a linear term. Count the inputs potentially requiring
a fallback, including zero cross, at production height.

First compare **all exact norm solutions** with a direct
progression for every short input pair and every signed
address at small widths, including nonrepresented short
labels. Use adjacent even, odd lengths \(K,K+1\) at
\(K=4,6,8\), then \(K=10,12\). Include tight and loose
widths, true circle intersections and empty classes.
Check the resulting parities against independent cone
walks on every available address. For the one-line
regime include constructed larger inputs by sampling
a few actual palindrome pairs at \(K=16,24,32,48\)
and checking the address progression directly. Keep
the last size fresh. Test dropping the extra square
digit without changing the modulus, retaining just
positive cross coordinates after choosing the odd
orientation, or discarding every fallback. Reject a
proof on one discrepancy. Record small cases with two
intersections if found. Price the raw trace-pair count
and the maximum cost of one fallback, and compare
with the sparse word join. No production powers,
candidate testing, model fitting, accelerator or cloud.

### Replay choices before the first run

Use \(B=5,6\) for the full ranges, with \(B=8\) as
an extra check through \(K=8\). Here \(B\) counts
known bits of the dot coordinate, one more than the
signed address. Use seed 20261219 and 64 actual word
pairs per larger size, with \(B=K-3,K,K+1\).
For an artificial double intersection set
\(m=-5-2^{B-1}-5\cdot2^{B-5},\ u=4\) at \(B=16,24\).
The equation should have the second point
\(m+2^B,u+2^{B-2}\) in the same oriented class.
Treat these as ellipse checks only.

### Boundary audit after the progression test

The first full run had one double intersection on a
small raw label pair. Recover that example and check
its two multiplicities. For actual words use the two
projectors giving the [cyclic kernel](quadratic_line_radius_strip_singular_grid_cmgram.md).
Predict \(v_2(u)=2+j\) where \(j\) is the common prefix
length of the periodic palindromes. Check the dot and
cross identity at higher precision than either word,
including complete agreement. Write \(s=v_2(u)\).
At adjacent lengths \(K,K+1\) test
\(v_2(\tau_1\tau_2-z)=\min(K,2s-2)\) off the tie.
On a tie predict at least three further bits. Check
the sharpness and the failure of the stronger
\(K+1\)-bit congruence when \(2s-2>K\). Use all
palindrome pairs at \(K=2,4,6,8,10\), with the final
size held out. Include the coprime zero-cross case.

The tied lower bound passed but all 62 ties missed
the proposed sharpness. Refine it to the **integer**
identity \(\tau_1\tau_2=z\) on every tie, and to
\(\tau_1\tau_2-z=-2^K\) above the tie. Predict that
these are precisely the two long common-prefix cases.
Reduce each to the central two or three letters by
conjugating out the common half. Retest the earlier
cases, then use fresh exhaustive \(K=12\) and specific
large examples of both kinds. Check the converse
using the dot norm. Test both branches of the exceptional
rule in the original signed normalization.

## Recovering every long trace at one address

Let \(K\ge2\) be even. Take the two short words at
lengths \(K,K+1\) with signed traces \(t,v=1\bmod4\)
and the odd center minus. Write
\[
 D_1=2^{K+2}-t^2,\quad D_2=2^{K+3}-v^2,\quad R=D_1D_2,
 \qquad T=tv .
\]
The [spin count](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
uses \(m=T-2z\) and \(u=4c\) for each joined trace
\(z\). Its norm equation and the address restriction
are
\[
 m^2+5u^2=R,\qquad 4\mid u,\qquad
 m=m_0=T-2w\bmod 2^B                                    \tag{1}
\]
at the signed address \(z=w\bmod2^{B-1}\),
\(w=1\bmod4,\ B\ge3\). In (1) take \(m_0\) reduced
to \([0,2^B)\). Count one of the two signs of \(u\).
All solutions give \(m=3\bmod4,\ z=1\bmod4\).
At \(u\ne0\) keep one parity bit precisely when
\(\gcd(D_1,D_2,m,u)\) is square. The commuting
case is the single all-minus pair at these coprime
lengths, or use the divided count in the spin proof.
The fixed-pair solver can return solutions of zero
multiplicity. It uses the raw signed trace ranges,
including labels with no representing word.

Set
\[
        U=(R-m_0^2)/5\bmod 2^{B+1}
\]
using modular division. The extra bit is free from
squaring \(m\). If \(U\ne0\), require \(v_2(U)=2s\)
even with \(s\ge2\). Let \(d=B-2s\). The odd part
must be one modulo \(2^{\min(3,d+1)}\).
For \(d\ge2\) the odd square root oriented to be
one modulo four is unique modulo \(2^d\). Indeed two
such odd units have sum of valuation one, and changing
bit \(j\ge2\) changes bit \(j+1\) in the square.
Denote this root by \(g\). Every nonzero absolute
cross has exactly one sign with that orientation.
Put
\[
 m=m_0+2^B x,\qquad u=2^s g+2^{B-s}y,\qquad
 c_0=\frac{R-m_0^2-5(2^s g)^2}{2^{B+1}} .
\]
Expand (1) and reduce after division by \(2^{B+1}\).
The \(x^2\) term vanishes modulo \(2^d\). Since
\(y^2=y\bmod2\), the last bit from \(y^2\) gives
the extra half-modulus in the linear congruence
\[
       m_0x+5(g+2^{d-1})y=c_0\bmod 2^d.                     \tag{2}
\]
The coefficient of \(x\) is odd. Thus (2) has an
affine plane lattice of index \(2^d\), with determinant
\(\Delta=2^{3(B-s)}\) in the original \((m,u)\)
coordinates. Its intersection with the ellipse
recovers all required solutions of (1) up to sign.

### When one line is enough

Use the [plane reduction](quadratic_line_radius_strip_annulus.py)
on this lattice, obtaining a shortest basis vector
\(a\) with \(\|a\|^2\le 2\Delta/\sqrt3\).
Parallel lines in its direction have spacing
\(\Delta/\|a\|\). If
\[
                         \Delta\ge5R,                        \tag{3}
\]
this exceeds \(2\sqrt R\), the enclosing disk
diameter. One division locates the only possible
line by rounding the determinant intercept into the
interval \([-\|a\|\sqrt R,\|a\|\sqrt R]\).
For an origin \(b\) on that line put
\(Q(x)=x_1^2+5x_2^2,\ \langle x,y\rangle_5=x_1y_1+5x_2y_2\).
Its only possible parameters are
\[
 j=\frac{-\langle a,b\rangle_5\ \pm
           \sqrt{Q(a)R-5\det(a,b)^2}}{Q(a)} .
\]
Require a nonnegative perfect-square radicand and
integer quotient, and count a tangent once.
The argument uses only known short labels and the
address. It can skip all individual lifted \(z\)'s
at that pair. An independent paper check also gives
\(15\Delta^2>64R^2\) as a sufficient condition by
reducing in the \(Q\) metric. The replay uses (3).

When \(U=0\), too few odd bits are available, or
(3) fails, a direct fallback enumerates \(m\)
in (1) with \(|m|\le\sqrt R\), first retaining
the at most two compatible classes modulo five.
Check \((R-m^2)/5\) for a square with root divisible
by four. The boundary calculation below
also resolves the highest valuations directly on
word pairs. The small implementation uses the scan
to verify those cases.

## Cross valuation, matching signs and an integer tie

Let \(P,Q\) denote the signed normalized spin elements
for actual word pairs. In the two-adic representation
the two eigenvalues of each have odd difference
\(d_i\), with \(d_i^2=-D_i\). The eigenline of the
unit eigenvalue has slope \(x_i\). Self-adjointness
for the [common form](quadratic_line_radius_strip_singular_grid_cmgram.md)
gives \(P=\lambda_{\rm small} I+d_1\Pi_1\) and the
analogous formula for \(Q\), where the \(\Pi_i\)
are orthogonal projectors onto those lines. Put
\(X=X(x_1)\ominus X(x_2)\) in the cyclic coordinates.
Then
\[
 \operatorname{tr}(\Pi_1\Pi_2)
 =\frac{H(x_1,x_2)^2}{H(x_1,x_1)H(x_2,x_2)}
 =\frac1{1+20X^2}.
\]
Using \(z=\operatorname{tr}(PQ)\) gives
\[
 m=d_1d_2\left(1-\frac{2}{1+20X^2}\right),\qquad
 u^2=\frac{16R X^2}{(1+20X^2)^2}.                             \tag{4}
\]
This exact identity works even above the state
history length of either word. The valuation of
\(X\) counts the common terminal letters on the
periodic walks, since opposite signs land in opposite
parities and a common letter gains one bit. For
palindromes these are common initial letters. Thus
\(s=v_2(u)=2+j\), where \(j\) is their common
periodic prefix length, with infinity for equal
periodic words.

There is a sharp distinction at \(j=K/2-1\).
For \(u=0\) set \(s=\infty\). Direct expansion gives
\[
       z(T-z)=2^{K+1}t^2+2^K v^2-2^{2K+3}+5u^2/4.            \tag{5}
\]
If \(2s-2<K\), then \(v_2(T-z)=2s-2\). For actual
pairs the two remaining cases give **integer equalities**
\[
 \boxed{
 \begin{array}{ll}
  2s-2=K &\Longleftrightarrow\quad z=T,\\
  2s-2>K &\Longleftrightarrow\quad z=T+2^K .
 \end{array}}                                                 \tag{6}
\]
Indeed \(T-z=\operatorname{tr}(P\,\operatorname{adj}Q)\).
Remove \(j_0\) common outer letters on both sides.
For \(P=A P_0 A^*,\ Q=A Q_0 A^*\), the trace of
this product gains \(\det A\det A^*=(\det A)^2\).
The powers of five in the two normalizations cancel
the five part of this square. Up to the two signs
the remaining multiplier is \(2^{2j_0}\).

At equality in (6) take \(j_0=K/2-1\).
The inner words are \(ee,fef\) or \(ff,eee\),
where \(e\) is minus and \(f\) plus. For each pair
the trace of the first times the adjugate of the
second is zero. For example the ordinary product
traces before dividing by five are 45 and 25,
equal to the products of the two separate traces
by \(e^2=-e-2,\ f^2=-5f-10,\ \operatorname{tr}(ef)=5\).
Above the tie the entire \(K/2\) free signs agree.
The central words are empty and \(e\), so
\(|T-z|=2^K\). After dividing (5) by \(2^K\),
the right side is three modulo four. Since
\(z=1\bmod4\), the sign is negative. These
disjoint alternatives prove the converses as well.

A general necessary condition at \(s\ge S\) is
\[
           tv=w\bmod 2^{\min(B-1,\,K,\,2S-2)} .              \tag{7}
\]
The cap at \(K\) is needed. At \(K=2,\ B=4\)
the two words \(++\) and \(+-+\) have
\(t=1,\ v=-3,\ z=w=1,\ m=-5,\ |u|=8\).
Their product agrees with the address modulo four
and fails modulo eight. This counterexample
was found during independent review.

## Production bounds

At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md),
\(K=166490646,\ B=K-22=166490624\).
Since \(R<2^{2K+5}\), (3) holds whenever
\(3(B-s)\ge2K+8\), hence through \(s=55,496,857\).
There are then at most two possible long traces
per raw pair. The actual line may be empty. A
general solver costs polynomially many bit operations
in \(K\) per such pair, including the dyadic root,
two-dimensional lattice reduction, intersection
and the square-gcd test. The small replay uses
bit-by-bit lifting and ordinary Euclidean divisions.
For higher \(s\), (7) requires agreement on
110,993,714 bits. For each fixed \(t\), odd and
invertible, this determines at most one \(v\) in
its entire signed range. Thus **at most \(2^{83245323}\)**
raw pairs can contribute through the fallback.
These can be generated separately by modular
division and a range test. For the two special cases
(6) only the two stated integer lifts of \(T\)
can contribute. In the general fallback the interval
for \(m\) has length less than \(2^{K+7/2}\).
There are fewer than \(2^{26}\) possible lifts before
the restriction at five.

The much larger rectangle of over \(2^{166490646}\)
raw trace pairs would still be visited to apply the
generic solver directly. Even one bit per candidate
in the smaller fallback bound is unaffordable if
all must be processed. This is a price for the
enumerations, leaving open a way to address
solutions without forming the two short ranges.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmspinline.py)
uses the offline environment of the annulus code.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinline.py
~~~

For 7,744 raw pairs there were 108,288 address
comparisons and 10,516 norm solutions across the
tested widths. Direct cross-coordinate enumeration
agreed throughout. All 156 independent cone slots
matched with 54 ones. Among 379 lattice calls there
were 42 solutions, one double. At \(K=8,\ t=-31,\ v=-35\),
\(B=8,\ w=9\), the two triples \((m,|u|,z)\) were
\((-213,36,649),(43,100,521)\), each of multiplicity
one. Keeping just one would change the parity.
Discarding all fallback solutions would lose 10,474
norm solutions in this small, low-precision sample.

For 768 sampled larger addresses, 652 used the
lattice and 116 the direct progression. Every result
agreed with scanning the progression. All 192 fresh
addresses at \(K=48\) used the line method. Omitting
the square-digit term in (2) lost 317 of the 652
recovered solutions and requiring the oriented cross
to be positive lost 334. Both synthetic ellipse
checks gave two intersections. The targeted words
force at least one hit and do not estimate hit rates.

The first 1,364 word-pair boundary checks disproved
the conjectured sharpness on all 62 ties. The expanded
test covered 5,460 pairs including 126 exact ties,
126 above the tie and six zero crosses. All 5,454
finite prefix lengths matched. The integer formulas
also passed 96 constructed tests through \(K=192\).
A missing dependency in the default Python
environment cost .15 M4 CPU seconds and .19 wall
before using the existing offline environment. The
progression run took 1.56 CPU seconds and 1.72 wall.
The boundary runs took .44 and .47 CPU seconds,
.46 and .49 wall. Total **2.62 M4 CPU seconds**,
2.86 summed wall, peak RSS 68,993,024 bytes.
No GPU, cloud, training or new prime labels.
