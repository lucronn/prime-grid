# Distinct matched radii on a complete wheel row

## Result · 2026-12-19

With probability of exception below \(2^{-54999460}\) over
all 386 starts, each physical integer contribution to a
[complete signed row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
has a different first radius from every other contribution
in its row. The second radii are also distinct. This includes
different points at a single slot and covers every descendant.
It concerns the integer terms on the right of (3), after
exact cancellation and normalization of the center sum and
before parity reduction. Raw terms at the separate centers
may have large multiplicities. The proof uses no assumptions
on the distribution of primes.

Use \(K=166490646,\ T=2^K,\ H=2^{K/2},\ d=111490646\).
For an oriented input \(z=(u,v)\), with \(u=1\bmod4\)
and \(v\) even, put
\[
 R=u^2+v^2,\quad W=v^2+2uv-u^2,\quad e=(W+1)/8.
\]
The second input has \(S,W',e'\). A point is the ordered
pair of inputs, with \(2y=R+3S\) and
\(x=(W-3W')/2=1+4(e-3e')\). At fixed height equality
of either radius implies equality of the other in its own
role. The claim allows a first radius to equal a second
radius in a different point.

## A bound independent of the sampled starts

Take all points with \(R,S<2T\). Count ordered pairs of
**distinct** points having the same respective \(R,S\).
For any fixed gap \(\Delta x=x_1-x_0\) divisible by
\(2^{K/2+2}\), including gap zero, the count is
\[
                         <2^{K+489}.                         \tag{1}
\]
In particular for \(K/2+6\le b\le K\) the count with
\(2^b\mid\Delta x\) is
\[
 \boxed{\displaystyle
   <2^{2K-b+494}\quad\text{or}\quad
   <2^{2K-b+492}\ \text{if }R+3S<2T.}                       \tag{2}
\]
Neither bound imposes a root congruence, a fixed height,
the wheel, or a slot test. Indeed \(|W|\le\sqrt2 R\) gives
\(|x|<6T\) in the full pair of disks and \(|x|<\sqrt2 T\)
in the smaller shell. The numbers of possible signed gaps
are less than \(32T/2^b\) and \(8T/2^b\), respectively.

### Nonzero differences on each circle

Write \(a=e_1-e_0,\ c=e'_1-e'_0\). Then
\(a-3c=\Delta x/4\). For distinct oriented inputs on
one circle write \(z_1-z_0=2^t p\) with \(p\) primitive
at two. The circle fixes the even coordinate modulo four
by \(R\bmod8\), so \(t\ge2\). The midpoint \(m\) has odd
first and even second coordinate. Since \(m^t p=0\),
\(p_1\) is even and \(p_2\) odd. Thus
\[
 W_1-W_0=2^{t+1}(m_2-m_1,m_1+m_2)\cdot p,\qquad
 v_2(a)=t-2 .
\]
This is the [circle isometry](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelbinparity.md).
Agreement of \(e\) modulo \(H\) forces identical inputs:
the implied coordinate differences are multiples of \(4H\),
exceeding the diameter \(2\sqrt2 H\). Consequently when
\(H\mid\Delta x/4\), either zero difference would force
both inputs to repeat. For (1) both \(a,c\) are nonzero.

### Counting over all radii at fixed address difference

Let \(C(a)\) count all ordered equal-radius pairs of inputs
in \(R<2T\) at difference \(a\ne0\), and set \(C(0)=0\).
Now use a primitive **integral** direction
\[
 z_1-z_0=2k(p_1,p_2),\qquad
 (z_1+z_0)/2=l(-p_2,p_1),\qquad k>0 .
\]
The midpoint is integral and perpendicular, so \(l\) is
integral and nonzero. Polarizing \(W\) gives
\[
 2a=kl(p_1^2+2p_1p_2-p_2^2)
    =kl\big((p_1+p_2)^2-2p_2^2\big).                        \tag{3}
\]
For a fixed absolute norm \(s\) of
\(\alpha=(p_1+p_2)+p_2\sqrt2\), there are at most
\(2^{40}\tau(s)\) possible directions. In fact each
\(|p_i|<2H\), so both embeddings of \(\alpha\) have
absolute value between \(1/(8H)\) and \(8H\).
There are at most \(\tau(s)\) ideals of norm \(s\)
in \(\mathbb Z[\sqrt2]\) by the split, inert and ramified
prime ideal counts. Generators for a principal ideal
differ by units \(\pm(1+\sqrt2)^j\), giving at most
\(2(1+\log_{1+\sqrt2}(64H^2))<2^{40}\) possibilities.
This uses the same elementary ideal bound as the
[paired count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md).

Summing over \(k|l|s=2|a|\) and both signs of \(l\) gives
\[
                        C(a)\le 2^{41}d_4(2|a|),
\]
where \(d_r\) counts ordered products of \(r\) positive
integers. This is a counting argument with no need to
compute decompositions at the production scale.
All \(|a|<T\), since each \(|W|<3T\).

### Second moment and the gap

At a fixed gap the two circles contribute at most
\[
 \sum_c C(3c+\Delta x/4)C(c)\le\sum_a C(a)^2
 \le 2^{83}\sum_{m\le2T} d_4(m)^2
 \le 2^{83}\cdot 2T(1+\log(2T))^{15}<2^{K+489}.
\]
The first inequality is Cauchy with an injective affine
map. For the third, \(d_4(m)^2\le d_{16}(m)\): at each
prime every pair of four-part exponent lists of the same
total occurs as the row and column sums of a nonnegative
integer \(4\times4\) matrix. Summing \(d_{16}\) by first
choosing fifteen factors yields the stated harmonic bound.
Here \(1+\log(2T)<2^{27}\) with the natural logarithm.
This proves (1).

## Wheel and a height-only label

For the wheel \(q=2^{16},\ R'=4J,\ J=M2^{166442935}\)
and the slots satisfy \(-2q\le i<2q\). A collision has
\(\Delta x=4Jh,\ |h|<4q\), hence fewer than \(2^{19}\)
possible gaps satisfying (1). Each physical pair of points
determines at most one legal start, since it fixes \(y\)
and \(x\bmod R'\). The [sampler count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
is \(H_*>2^{2K-d-23}\). Union bounding over 386 starts gives
\[
 \Pr(\text{any repeated matched radius})
 <2^{9+19+K+489-(2K-d-23)}
 =2^{d-K+540}=2^{-54999460}.
\]
There is no conditioning on which rows or slots get selected.

In particular the first height index \(n=(R-1)/4\) alone
distinguishes every term within a row outside this event.
It can equivalently be obtained from the matched right
index \(n'=(S-1)/4\) as \(n=y/2-1-3n'\). A shorter
randomized label uses two independent uniform evaluation
points in the [guard's 64-bit field](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.md).
Pack the \(K-1\) bits of \(n\), padded to 2,601,417
64-bit coefficients, as a polynomial. Use its two values
as the label, with the same two points for the entire
schedule, independent of all the starts. The probability
of a collision at distinct heights is at most
\(\eta=(2601416/2^{64})^2<2^{-84}\).
Conditionally on row masses with sum \(N\), the chance
of any within-row hash collision between distinct heights
is at most
\[
             \min(1,N^2\eta/2)\le N\sqrt{\eta/2}.
\]
The [first moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
gives \(\mathbb E N<386\cdot72322<2^{25}\), hence the
extra probability is below \(2^{-17}\). A third independent
point lowers that bound to \(2^{-38}\). Reusing the seed
across rows requires no independence between collision events.

The two-value label needs 128 seed bits and two streaming
field evaluations per explicit height, each fewer than
2,601,417 multiply-adds by Horner's rule. For fixed seeds
each binary character of the label is a linear mask on the
height bits. This provides a separator given a height.
Finding the occupied labels or applying the mask to an
implicit height series still needs an algorithm. Enumerating
all \(2^{128}\) labels would already exceed the search budget.
These paper bounds supply no measured end-to-end speedup.
