# Counting all three signed progressions in one pass

## Protocol · 2026-12-19

Use the [full-width three rows](prime_norm_half_quotient.md)
with their actual stride and the final two [affine
secant bits](prime_norm_half_straddle.md). The width of
the first row is \(n=2^{22}\). Treat its address as
a third bounded integer coordinate. Keep the same
scale and basis for both shorter rows. Charge fitting
the basis even when all the projections miss. Solve
one exact quadratic for a whole clipped progression.
Compare to a separate full pass for each address and
to the [earlier cube filter](prime_cube_quotient.md).
A win on the leading count of classes requires a
deterministic bound on **all** remaining lines.
Price projections, verification and conversion to
the 45 bits separately. No prime frequencies fitted.

* Set \(k=166096420,\ p=110730954,\ T=2^p\).
  Bound lines beyond the first by short differences
  across classes, including pure slot steps, a
  nontrivial common power of two in both spatial
  differences, and abnormally large powers of two
  in the slope. Test the high-valuation count by
  an independent enumeration of differences and
  square congruences. Separately calculate the
  first moment of all affine survivors on the
  original anchor law and compare to exact counts
  on full small intervals of anchors.
* Use power-of-two boxes of lift lengths \(U,V=U/2\)
  with \(U=2,4,8\) and row capacities two or four.
  Check small precisions with normalized determinant
  at least 16. Include equal starts, signed extremes,
  the true secant and a tangent-only control, very
  even strides, spurious modular matches, and exact
  solutions at interior parameters. Compare every
  affine triple and exact solution with the direct
  signed rectangle. Verify the terminal signs by an
  independent positive norm count when the ellipse
  fits. Reject the reader for any difference. Test
  pure slot and nonprimitive shifts even if rare on
  random draws. Include a case with several projected
  lines and cases where the determinant condition fails.
* For the physical exponents use integer inequalities
  without constructing full labels. Count scale changes
  between separate and joint reads as operation counts.
  Compare with the budget for a T4 proof and independent
  signed replay. A polynomial in bit length per class
  still costs far too much if the class count is large.

### Tightening the test before running it

Use a planar Gauss reduction after the initial
three-dimensional reduction, as suggested in
independent review. The last orthogonal direction
does not change. At least one of the two planar
vectors has nonzero spatial part. Test the claim
that each extra line gives a distinct positive
multiple of that vector of scaled length below two.
Charge both signs. Count the extra constraint
modulo four on the primitive differences. Aim for
at most \(3.75T\) line intervals including empties
on the complete three-row calculation.

## Result

On the [fixed TF25 law](prime_norm_prefix.md), the
entire 45-bit answer for \(2^{23}\) positions can be
computed with the following deterministic operation
counts. Put \(T=2^{110730954}\).

* \(T\) low root lifts and three-dimensional basis
  reductions, shared over every address and all three
  independent starts. Include one planar reduction in
  each setup. There are \(3T\) top interval tests.
* Fewer than \(3.75T\) line clips, counting empty
  intervals. Each nonempty line needs at most one
  quadratic solve. No individual scan over the slot
  indices or over all points on a line is needed.
  The number of nonempty lines is at most
  \(2^{110730948}(1+2^{-864955})\) by the independent
  [uniform estimate](prime_norm_half_uniform.md).
* The algorithm streams complete classes. There is
  polynomial work in \(k\) per setup, projection,
  clip or solve and polynomial space in \(k\) overall.
  More generally the leading class scale here is
  \((n\,2^{2k})^{1/3}\), where \(n\) is the largest
  row width. The bound on extra clips below uses
  the actual large common dyadic divisor.

This improves the number of setups by **16,384**
compared with the specified one-line-per-slot scan
below. These setups have different arithmetic costs.
The method is still impractical. In particular it does
not beat the exponent of the [higher-degree single-label
methods](prime_cube_quotient.md). Its purpose is to
measure how much computation survives when the
slot coordinate participates in the lift itself.

## One common reduction

Use \(k=166096420,\ n=2^{22}\), with row lengths
\(n,n/2,n/2\). Let \(G(r)=2r^2+r,\ H(s)=24s^2+9s\)
and seek \(G(r)+H(s)=A+iD\), where \(A=(N_0-31)/32\)
varies between rows and \(D\) is the common positive
stride divided by 32. All starts agree modulo
\(M=2^{d-4}\), and \(M\mid D,\ d\ge117521799\).
In particular \(N_i=-1\bmod 2^d\). Write
\[
 \begin{gathered}
 p=110730954,\quad T=2^p,\quad w=d-4-p\ge6790841,\\
 U=2^{k-2-p}=2^{55365464},\quad V=U/2,\quad
 \delta=D/T .
 \end{gathered}
\]
Thus \(3p=2k+22,\ 2^w\mid\delta\). Use the signed
rectangle of lengths \(TU,TV\) centered at zero
with left endpoints included and right endpoints
excluded. For \(0\le x<T\), find the unique
\(0\le y<T\) satisfying \(G(x)+H(y)=A\bmod T\)
by [precision doubling](prime_norm_half_jump.md).
Both quadratic difference quotients are odd, so
\(x\mapsto y\) preserves dyadic distance. This
graph is the same for all rows.

Write \(r=x+Tu,\ s=y+Tv\). The exact test through
modulus \(4T^2\) on the original normalized value is
\[
 \begin{aligned}
 \alpha u+\beta v-\delta i&=(A-G(x)-H(y))/T\bmod 4T,\\
 \alpha&=4x+1+2T,\qquad \beta=48y+9 .                     \tag{1}
 \end{aligned}
\]
Indeed \(2T(u^2-u)\) and \(24Tv^2\) vanish modulo
\(4T\). The coefficient \(2T\) supplies the last
secant bit. Since \(\beta\) is odd, set
\(\lambda=-\alpha/\beta,\ \eta=\delta/\beta\)
modulo \(4T\). The homogeneous integer basis consists
of \((1,\lambda,0),(0,4T,0),(0,\eta,1)\).
The affine offset has just its middle coordinate
nonzero, given by the right side divided by \(\beta\)
modulo \(4T\). The actual ranges of \(u,v\) are
consecutive integer intervals of lengths \(U,V\)
for every \(x\). The slot index is in its actual row
interval, starting at zero.

### Two projections and a quadratic

Divide the coordinates by \(U,V,n\) respectively
on every row. This confines all points under
consideration to an axis-aligned box of diameter
strictly below \(\sqrt3\), using the closed hull of
its integer endpoints after scaling. The scaled
determinant is
\[
                     4T/(UVn)=128 .
\]
Clear denominators with one common multiplier for
integer arithmetic. In scaled units take a reduced
basis \(b_1,b_2,b_3\) with successive orthogonal
lengths \(l_j\) satisfying \(l_j^2\le2l_{j+1}^2\).
Ordinary LLL with standard size reduction and
parameter \(3/4\) suffices. Then
\[
            128=l_1l_2l_3\le 2\sqrt2\,l_3^3 ,
\]
so \(l_3>\sqrt3\). Even determinant 16 suffices.
After this step Gauss-reduce the first two vectors
in their own plane. This preserves the top projection
and gives \(\|b_1\|\le\|b_2\|\le2l_2/\sqrt3\)
with the **new** second orthogonal length, by the
angle bound. The second reduction was suggested by
an independent review of the first work estimate.

Project the box minus the offset on the normal to the
first two vectors. The permitted integer coefficients
of \(b_3\) form an interval with at most one member.
Subtract its contribution if it exists. Project on
the in-plane normal to \(b_1\) and obtain a consecutive
interval of candidate coefficients of \(b_2\).
Each one gives a line. Its parameter is the remaining
integer coefficient of \(b_1\). Intersect the three
coordinate intervals by signed integer division.
All projections use integer dot products and the
two extrema of a linear form on a box. There is no
required floating-point comparison.

On a nonempty line use the original unscaled
\((r,s,i)=(r_0,s_0,i_0)+t(a,b,c)\). Substitute in
\(G(r)+H(s)-A-iD\). The quadratic coefficient is
\(2a^2+24b^2\). If this vanishes, \(c\ne0\) and
the linear coefficient is \(-Dc\ne0\). Otherwise
check the integer square root of the discriminant
and both possible divisibilities. Check the interval
and original equality on each distinct root. XOR the
[specified weights](prime_norm_half_quotient.md)
for each point, so that repeated hits of a slot
cancel in pairs. These include the A parity, address
and field cube, and the two B address halves. No
prime test is inferred merely from a congruence.

## Pricing every candidate line

At a given \(x\) let \(q_x\) be the greatest number
of lines **beyond the first** in the second projection
over the three rows, set to zero on misses. We have
\(q_x l_2<\sqrt3\). At least one of \(b_1,b_2\)
has nonzero spatial part. Pick one such vector.
Its positive and negative multiples through \(q_x\)
are \(2q_x\) distinct homogeneous vectors with
scaled length below two. This holds even if the
slot stride vanishes completely in (1). It suffices
to bound, over \(x\) and with multiplicity, all
integer solutions of
\[
 \alpha a+\beta b=\delta c\bmod 4T,\quad
 |a|<2U,\quad |b|<2V,\quad |c|<2n,\quad (a,b)\ne(0,0).   \tag{2}
\]
Here \(a,b,c\) are differences in \(u,v,i\).
They need not be differences between actual hits.

### Small common valuation

Put \(j=\min(v_2(a),v_2(b))\) with infinite
valuation at zero. If \(j<w\), both valuations must
equal \(j\). Divide by \(2^j\) and write
\(a'=a/2^j,\ b'=b/2^j\). For fixed differences
there are at most \(2^j\) values of \(x\).
Indeed, in the difference between two left sides
after division, \(4a'(x-x')\) has valuation exactly
two below that of \(48b'(y-y')\). Equality modulo
\(4T/2^j\) forces \(x=x'\bmod T/2^j\).

For \(j\le w-2\) we also have \(a'+b'=0\bmod4\).
For \(j\le\log_2 V-1\), there are \(2U/2^j\) signed
choices for \(a\) and \(2V/2^j\) for \(b\) of valuation
\(j\). Exactly half of the pairs have the required
sum, by sign reversal of one odd component. The
resulting bound at these low valuations is at most
\[
           \sum_{j\ge0} 2UV\,2^{-j}(4n-1)
               = 16UVn-4UV .                              \tag{3}
\]
For simplicity charge all \(j\ge J=6790840\)
by a separate estimate, so (3) is used only for
\(0\le j<J\). This avoids any need for an upper
bound on the exact common valuation of the stride.

### Large common valuation

For each \(J\le j\le\log_2 U\), let
\(R=T/2^j,\ z=\delta c/2^j\), rejecting a noninteger
\(z\). Set \(X_0=4x+1,\ Y_0=16y+3\).
Then \(4X_0^2+3Y_0^2=-1\bmod T\) by the low graph
and the physical low label bits. Use (2) only
modulo \(T\), so \(a'X_0+3b'Y_0=z\bmod R\).
Write \(F=a'^2+12b'^2,\ Q=4b'X_0-a'Y_0\). Then
\[
 3Q^2=-F-4z^2\bmod R,\qquad
 F X_0=a'z+3b'Q\bmod R .                                  \tag{4}
\]
Since at least one of \(a',b'\) is odd, \(v_2(F)\le4\).
When \(a'\) is twice an odd number and \(b'\) is
odd this follows from \(1+3=4\bmod8\) after division
by four. The other cases give valuations zero or two.
Thus a fixed \(Q\bmod R\) permits at most \(64\cdot2^j\)
values of \(x\), including the factor four in \(X_0\).

Put \(m=p-j,\ h_*=\min(m,v_2(F+4z^2))\).
A square congruence in (4) gives at most
\(4\cdot2^{h_*/2}\) roots by removing the two-part
and using the at most four odd roots, including
the zero-residue case by direct counting.
For fixed \(b',c,j\), at most 16 classes of \(a'\)
modulo \(2^h\) have \(h_*\ge h\) for each \(0\le h\le m\).
For even \(b'\), \(a'\) must be odd and no positive
\(h\) is possible. For odd \(b'\) the valuation of
\(12b'^2+4z^2\) is two or four, so the same square
bound proves this claim, including \(h\le4\).

Over all \(|a'|<2U/2^j\), bound the sum of
\(2^{h_*/2}\) by counting all thresholds through
\(h_*\). Its upper bound is
\[
 \sum_{h=0}^m 16\left(\frac{4U}{2^{j+h}}+1\right)2^{h/2}
             <256U/2^j+64\sqrt{T/2^j}.
\]
The endpoint term is needed on short intervals.
There are at most \(6V/2^j\) choices of \(b'\)
since \(2^j\le U=2V\), and fewer than \(4n\)
choices of \(c\). Multiplying by \(256\cdot2^j\)
for the two equations in (4) and summing over
\(j\ge J\), the total divided by \(UVn\) is below
\[
       2^{24}\left(2^{-J}+\frac{\sqrt T}{U}2^{-J/2}\right)
                          <2^{-3000000}.
\]
Here \(\sqrt T/U=2^{13}\). This costs less than
the \(4UV\) saved by the strict slot bound in (3).
Consequently (2) counts fewer than \(16UVn\)
signed differences over all classes. We get
\[
 \sum_x q_x<8UVn=T/4,\qquad
 \#\text{line clips}\le3\sum_x(1+q_x)<3.75T .
\]
The bound holds for every permitted slope and
every choice of starts. Projecting actual affine
points in place of the homogeneous differences
would omit empty lines from the cost.

## Actual affine occupancy and scale

At any fixed slope, \(A\) advances by \(MW\) on
the anchor word, \(W\) odd. The \(K=2^{k+400}\)
equally likely anchors cover complete periods
modulo \(4T^2/M\) in that word. In the signed
box exactly \(T^2UV/M\) pairs match the fixed
residue of one slot modulo \(M\), since the
coordinate lengths are multiples of \(M\) and
both quadratics are permutations modulo \(M\).
Each such pair matches the required higher bits
with probability \(M/(4T^2)\). The mean is thus
\(UV/4\) per slot, or **\(T/64\)** over all
\(2n\) slots. This does not assume independence
between slots. The [Fourier proof](prime_norm_half_uniform.md)
gives the much stronger pointwise estimate at this
precision. In particular each nonempty clipped line
contains at least one of those affine triples.
Their total bounds the number of actual root calls.

For the comparison run the same \(4T_0^2\) congruence
at a fixed slot with \(T_0=2^{110730945}\). The two
lift lengths have product smaller than \(4T_0\)
since \(3\log_2 T_0>2k-7\). A triangle of lattice
points in their rectangle has doubled area below
the determinant, hence all points are collinear.
A [two-dimensional line solver](prime_norm_lines.md)
can finish this class with one exact quadratic.
Applying that scan independently at all addresses
costs \(2^{110730968}\) setups. The present approach
uses \(2^{14}\) times fewer setups at a higher
dimension. A second choice \(p=110730953\)
uses half the setups, with determinant 16 and
a larger bound on line clips. No elapsed-time
ratio follows from these counts.

The older [shared subset sum](prime_cube_quotient.md)
uses different labels, including a different wheel.
Its higher-degree per-label construction has an
exponent near \(3k/5\), already smaller than \(2k/3\).
This experiment isolates the gain from processing
slots together at the affine stage. Even one bit
per setup at 320 decimal GB/s would take over
\(2^{110730887}\) years. The scale remains beyond
the [direct calendar](prime_near_precision.md) of
139,017–159,354 years for 50% on one M4 thread and
one T4 at the reference rates.

Under Dirichlet GRH and zero prior exclusions each
position has over \(2^{k+377}\) eligible prime
anchors at each slope. The [natural-address design](prime_norm_half_quotient.md)
has a conditional .5024741660 net floor with the
.002002 execution loss. A 365-day budget charges
75 reserve days, 10,800 setup seconds, 16–80 seconds
for the 83,048,406-byte input, .001 seconds per
position, and two T4 passes of 546,863,877 squares
and 761,534,917 linear steps each for the primary
and independent signed replay. The unfilled
16,196,707–17,719,841 seconds must include the
whole calculation above, field arithmetic and
any retries. A qualifying claim would still need
the actual proof, independent verification and
refereed publication under the [EFF rules](https://www.eff.org/awards/coop/rules).

## Checks

Run [prime_norm_half_batch.py](prime_norm_half_batch.py)
with the [single-thread command](prime_norm_half_mix.md).
The five scale panels with six slopes each used
2,976 shared reductions and 8,928 row projections.
Every one of the 319 affine triples and 38 exact
hits agreed with the separate signed table.
All 40 applicable positive counts agreed. Using
the tangent alone would lose 20 true hits.
The first pass missed the intended multiple-line
case. Adding a forced slope of minus one and a
stride invisible in (1) gave four lines and an
interior hit. Including that panel there were
7,392 top misses, 978 second misses, 562 line
clips and 297 nonempty lines, 100 with only the
slot changing. A small determinant allowed two
top planes.

The second pass exposed a missing complete-period
condition in the toy mean test. Over 99 panels
and 2,988 anchor draws all 23,712 survivors matched
the count from the fixed residue. The simple
volume mean held on all 36 complete panels and
failed on 60 of 63 short panels. The independent
displacement tally found 6,120 occupied low cases
and 190 high cases, including 30 where the low
multiplicity bound would fail. All 1,280 square
tests passed. Including both incomplete runs,
the three replays used .84 M4 CPU seconds, .92
summed wall seconds and 70,893,568 bytes peak RSS.
No full physical label was generated.
