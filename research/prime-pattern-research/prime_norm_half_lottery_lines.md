# Exact line constraints for the signed packet

## Protocol · 2026-12-20

Follow the [last independent-moment experiment](prime_norm_half_lottery_cubics.md)
using the [unguarded packet](prime_norm_half_lottery_runs.md).
Require zero variance of one primitive linear functional of
the two chart coordinates. Use integer sites throughout and
intersect each line with the true signed clip and the two
inclusive turn bounds before taking any convex hull. Count
all lines needing setup, including offsets without a hit.

* Choose a line direction by minimizing the outer ellipse
  projection in the physical quadratic metric. Test the
  shortest direction and a primitive direction in the same
  chart with extra local exclusions. Separate lines with
  zero, one and two maximal dyadic progressions, including
  singular ones. Derive a way to account for all locally
  viable offsets by intervals or progressions. Compare exact
  clipped roots with direct substitution on all lines in
  small signed panels. Check both branches and the endpoints.
* At degree two require every moment congruence valid on
  the unrestricted line hits. Compare the variance interval
  and congruences against the integral span of evaluation
  differences. Determine whether empty lines can pass even
  with the turn in range at every site. Derive a physical
  count or a conditional fraction with the denominator
  specified. Charge every direction and offset. Keep the
  two proof depths and full packet costs.
* At higher degree bound the determinant of the univariate
  moment matrix from both sides, allowing dyadic congruences
  and then arbitrary moduli. Test whether a singular matrix
  forces an actual hit. Try a separator using each distinct
  residual value just once. Require counterexamples or a
  proof for replacing exact values by low residues and for
  using real sites. Compare finite degree cutoffs with the
  previous two-coordinate results. No false rejection of a
  genuine point is permissible.
* Use seed 166. For all dyadic moduli through 64 test small
  integral quadratics with leading coefficients 1 through 5,
  linear and constant terms from −3 to 3. Compare against
  every residue. Check Newton denominators by direct integral
  span indices through degree six. For the clipped panels
  take \(S=4,8,16,32\), \(M=16,64,256\) and 11 turns
  starting near \(32F\), \(F=2S^2M\). Also use exact
  32,767-turn clipping with \(S=8,16\) on small moduli.
  Compare with a separate physical enumeration. Check
  high-word alternatives and planted endpoint turns at
  scaled legal packet heights \(p=251,501\), including
  rows 0 and 1023. Use only small local arithmetic.
* For physical bounds retain the first nonempty bitmap
  choice, both proof paths, setup, input, reserve, repeated
  operations and independent signed replay. Reject the
  route as a yearly search if even the per-offset cost
  exceeds the available budget. No ranking is fitted.
  Do not infer prime enrichment from arithmetic tests.

## Replay details before implementation

Use three small moduli 16, 64, 256 for the short panels
and 16, 64 at both larger turn panels. Generate direct
hits by indexing the second signed summand by its full
residue and retaining every match of the first. Check
the minimum-width projection and a second primitive
direction of physical gcd two on the same chart. For
the latter choose the shortest such vector with primitive
basis coordinates of absolute value at most two. Charge
the selection and both traversals separately. Evaluate
the moment screen on empty as well as occupied lines.
Compare the characterization at degree two with the
lattice of integral moment vectors through degree two
on the exhaustive coefficient controls.

For a high-degree counterexample use branch one, \(S=4\)
and equal signed increments. Impose the symmetric
polynomial \(7(z^2+z+c)\) and a legal low label. Try
a mixture of paired integer sites around the true ring
with vanishing first moment. Round the successive moments
of the transformed variable using signed interpolation
stencils. Require positivity, no eligible site on the
line, both parity roots and every unrestricted congruence
through degree 12 on a small legal example, then derive
a separate physical bound. Test 128 consecutive legal
anchor choices satisfying the extra residue on the
scaled \(p=251\) panel, keeping the first genuinely
empty line for the constructive replay. Use an independent
integer discriminant check over all 32,767 turns on that
line and on each planted line in the scaled endpoint test.
For real sites, verify the separate two-root obstruction.
Reject every proposed exact shortcut on one discrepancy.

## Additional comparison before the determinant scan

Try taking the moment determinant on the *turn* itself.
For \(h(z)=a z^2+bz+c\), \(T=h/M\), a prime not
dividing \(2a\) allows completion to consecutive factors
over that prime. Compare univariate leading denominators
from three sources. Use \(j!\), use the extra factors
of \((2j)!/j!\) at every odd inert prime, and use
all extra odd factors after removing a common multiplier
on the symmetric line. Compute the first strict determinant
failure and its preceding neighbor with directed logarithms.
Include the case where a primitive spatial direction
still has even coordinates. Compare with the direct
squared binomial over the whole turn interval.
For the symmetric lower construction test the worst-case
Chebyshev reserve at degrees 126 and 127 and include the
cost of the dyadic-only tail to degree 65,536. These
high degrees use scalar inequalities only.

## Tighter interval comparison after the first scan

The elementary Chebyshev determinant crossed at order
1,535 with inert primes and 106 on the paired example.
Check the exact maximum interval determinant, obtained
by equal masses at the Legendre extrema, through both
crossings. Use interval arithmetic and check adjacent
signs. For the offset count compare the two adjacent
physical bases at the fixed-row projection optimum.
Test the projection of the real ring and the average
number of spurious quadratic answers on the regular
shortest-direction charts analytically. For the paired
lower construction compare mean zero to an integer mean
chosen to absorb the odd denominator at every odd
degree. Verify the two mean choices separately in the
small replay.

## Geometry and the proposed test

Use the [two-packet sampler](prime_norm_half_lottery_runs.md).
For one row let
\[
 \begin{gathered}
 k=166096420,\quad F=2^{2k-59},\quad S=2^s,\quad
 M=F/(2S^2),\quad N=32767,\\
 f(v,t)=6v^2+(6e-1)v+e+8t^2+3t,\quad e=0,1,\\
 401408F\le E<401408F+F/8,\quad
 J_0=E+31/96,\quad J_1=J_0+(N-1)F.
 \end{gathered}
\]
On a fixed chart with \(v=v_0\bmod S\) use the exact
affine lift through \(4S^2\). Its points are
\(P+S(zu+yw)\) with \(u,w\) an integer basis of the
kernel of \(c=\lambda a\bmod4S\) in coordinates \((a,c)\).
The absolute determinant is \(4S\).
The slope is
\[
 \lambda=-(12v_0+6e-1+6S)/(16t_0+3)\pmod{4S},
 \qquad 8t_0^2+3t_0=E-a_e(v_0)\pmod S
\]
with \(a_e(v)=6v^2+(6e-1)v+e\).

A positive distribution with integer moments and zero
variance of an integral primitive projection has one
integer value for that projection on its entire support.
Complete the projection to a unimodular pair so that the
fixed coordinate is \(y\). The remaining variable is \(z\).
At fixed offset \(y\), write
\[
 h_y(z)=(f(P+S(zu+yw))-E)/(2S^2)
       =a z^2+B(y)z+C(y),\quad T=h_y/M .
\]
Here \(a=q(u)\) for \(q(u)=3u_1^2+4u_2^2\),
\(B(y)=B(0)+2\langle u,w\rangle_q y\), and \(C\)
has leading coefficient \(q(w)\). The polynomial is even
on integral inputs. The desired sites form
\[
 K_y=\{z\in\mathbb Z:0\le h_y(z)\le (N-1)M\}.
\]
This is a union of up to two integer intervals. The
pointwise turn bounds already imply the individual list
cuts since the two signed summands are nonnegative.
The real turn \(T\) may be fractional in \(K_y\).
The **hit test** is \(T\in\mathbb Z\).

For the moment test through degree \(d\) allow a probability
distribution on \(K_y\). Require integral expectation of
every rational polynomial of degree at most \(d\) taking
integer values on
\(\mathcal T_y=\{z\in\mathbb Z:h_y(z)=0\bmod M\}\),
without clipping this latter set. Equivalently impose
the corresponding linear congruences on the moments,
with the constant moment one. A true site always passes
as a point mass. The stronger test here may use all
congruences valid after specifying the offset.

### Optimizing and batching the offset calculation

Completing the squares gives
\(f+31/96=6(v+(6e-1)/12)^2+8(t+3/16)^2\).
The length of the real outer projection in \(y\) is
\[
                 L_1=\frac{\sqrt{a J_1/24}}{2S^2}.           \tag{1}
\]
This follows by maximizing the determinant against \(u\)
on the ellipse and dividing by \(4S^2\).
The exact integer range is given by the quadratic inequality
\(4a[C(y)-(N-1)M]-B(y)^2\le0\). Compute its endpoints
with an integer square root. At each offset obtain \(K_y\)
by the same operation twice, subtracting \(h_y\le-1\).
Metric Gauss reduction minimizes (1) among all primitive
directions. The shortest vector has \(a\le16S\), since
the metric area is \(4S\sqrt{12}\) and the sine of the
reduced angle is at least \(\sqrt3/2\).

For a primitive chart direction put \(g=\gcd(u_1,u_2)\).
It divides the dyadic determinant, so \(g=2^d\).
For \(d<s+2\) the two components of \(u/g\) are odd.
The following is a local test before matching roots to
the finite integer chords, for \(M\ge16\).

* If \(d=0\), \(a\) and \(B(y)\) are odd, \(C(y)\) is
  even and both parity roots lift uniquely on every line.
* If \(2\le d\le s+2\), the linear coefficient has
  valuation one. Indeed the gradient dotted with \(u/g\)
  has valuation \(s+2-d\). Multiplying by \(g/2S\)
  gives the result. For this valuation use the kernel
  condition with tangent \(12v+6e-1+6S\) and the fact that
  \(u/2\) is outside the kernel. The \(6S\) term has higher
  valuation. This also handles an axial vector at the
  last depth. Divide by two to get one simple root.
* If \(d=1\), write \(h_y=4a_0 z^2+4L(y)z+C(y)\).
  Here \(a_0\) is odd, \(L\) has odd slope and \(C\)
  has odd quadratic and linear coefficients. Indeed \(w\)
  must have odd components, and \(u/2\) satisfies the
  gradient congruence modulo \(2S\) with the next bit
  prescribed by primitivity. On the parity with \(L\)
  odd we need \(C=0\bmod8\), giving one class modulo eight.
  This is sufficient by simple lifting after division by four.
  On the other parity take \(C=0\bmod4\), giving one class
  \(y=y_0+4t\). Both uniqueness statements use odd difference
  quotients on the specified parity. Complete the square.
  The condition is that
  \[
       (L(y)/2)^2-a_0 C(y)/4
  \]
  is square modulo \(M/4\). In \(t\) this polynomial has
  even leading coefficient and odd linear coefficient.
  Pull back the zero class and each of the square classes
  \(2^{2j}\bmod 2^{\min(m,2j+3)}\), \(2j<m=\log_2(M/4)\),
  by precision doubling. This gives disjoint progressions
  in \(O(1+\log M)\) root calls. Their density including
  the first parity is \(1/8+\Pr(\text{square mod }M/4)/4\),
  tending to \(1/6\), with additive counting error at most
  the number of progressions on any interval.

One may choose a direction after allowing this discount.
Write \(\alpha=\sqrt{J_1/24}/(2S^2)\) and
\(r_0=\sqrt{q(u_{\min})}\). Every direction has at least
\(\alpha\sqrt{q(u)}/8-1\) locally viable offsets in (1).
The shortest direction has at most \(\alpha r_0+1\).
For \(\alpha r_0\ge1\) only lengths through \(24r_0\)
can improve this integer count. Packing disks of radius
\(r_0/2\) gives at most \(49^2\) vectors to examine,
including nonprimitive ones. This prices an optimization
of the local projected count, before finite-chord filtering.

There are many different physical lines even with repeated
chart representations. For a fixed primitive spatial
direction \(u_0\) with odd components and a fixed physical
line take one affine point \(P\) on it. Any other such
point is \(P+j u_0\) with
\[
  j(B_*+2q(u_0)j)=0\bmod4S^2,\qquad B_*=\nabla f(P)\cdot u_0 .
\]
If \(j\ne0\bmod S\), writing \(l=\nu_2 j<s\) forces
\(\nu_2 B_*=l+1\), then \(j=-B_*/(2q(u_0))\bmod S\).
There is at most one other low class. The fixed-line
counterexample below already gives a lower count on
distinct offsets without relying on this multiplicity
estimate.

## Degree two, with both dyadic branches

If \(\mathcal T_y\) is empty, reject. Otherwise the
[exact quadratic solver](prime_norm_half_lottery_lifts.py)
gives one progression \(r+P\mathbb Z\) or two disjoint
progressions \(r+P\mathbb Z,s'+P\mathbb Z\). For integer
mean \(\mu\) and variance \(V\), the degree-two conditions
are exactly
\[
 \begin{array}{ll}
 \mu=r\bmod P,\quad V=0\bmod 2P^2 &\text{one},\\
 \mu=r\bmod D,\quad V+(\mu-r)(\mu-s')=0\bmod PD
   &\text{two},\quad D=\gcd(P,s'-r).
 \end{array}                                                   \tag{2}
\]
For one class use \(1,(z-r)/P,\binom{(z-r)/P}{2}\).
For two use \(x=(z-r)/D,\ m=P/D,\ \delta=(s'-r)/D\).
At two the scaled classes are \(0,\delta\bmod m\) with
\(\delta\) odd. The first three local basis polynomials
are \(1,x,x(x-\delta)/m\). At odd primes the progressions
are dense and ordinary binomials through degree two add
no condition to integral moments. This proves (2).

For nonempty \(K_y\) let \(a_*,b_*\) be its extremes.
The mean lies between them. If \(l\le\mu\le u_*\) are
the nearest sites on either side, allowing both to equal
the mean, the possible variances fill exactly
\[
       [(\mu-l)(u_*-\mu),\,(\mu-a_*)(b_*-\mu)] .
\]
Both endpoints come from two-site mixtures, and the
corresponding quadratic inequalities hold pointwise on
the support. Mixing fills the interval. Thus testing (2)
over possible means is exact for this relaxation. It can
cost a full scan of the means. The ordinary root solver
instead intersects at most two progressions with at most
two chords. A single class with connected support already
gives a hit from the mean, but a gap can defeat this rule.

### A physical lower bound on false passes

For \(64\le s\le\lfloor2k/5\rfloor-20=66,438,548\),
fix any legal row and branch. On each chart choose a
shortest direction, breaking ties arbitrarily. Call it
regular if \(g=1\). Count regular offsets whose line
minimum is at least one spacing below the inner turn,
that is, \(\min_{\mathbb R}h_y\le-M\).
This is the projection with \(J_0-F\) in (1). Define
\(L=\sqrt{J_0/24}/(2S^{3/2})\). Here \(L>2^{25}S\),
\(M>(16S)^3\) and \(M>2^{22}(16S)\).

For a regular offset put \(b=B(y),c=C(y),g_*=\gcd(a,b)\).
If \(g_*\le32765\), select \(1\le i\le32765\) with
\(Mi=c\bmod g_*\), possible since \(a\) is odd.
Choose an integer \(\mu\) satisfying
\(b\mu=Mi-c\bmod a\) nearest the vertex. Its distance
is at most \(a/(2g_*)\), smaller than the inner half-gap
\(\sqrt{M/a}\). The nearest two inner sites on opposite
arms have \(h_y\) between zero and \(M\), since shifting
a boundary by a unit changes the value by at most
\(2\sqrt{434175 Ma}+a<M\). The two outermost sites have
values between \((N-2)M\) and \((N-1)M\).
Mixing these two bracketing distributions at mean \(\mu\)
therefore achieves \(\mathbb E h_y=Mi\). Its second moment
is \((Mi-b\mu-c)/a\), integral by construction. For the
two simple roots (2) now holds since \(a\) is a unit
modulo \(M\) and the roots differ by a unit. Every such
offset passes the complete quadratic test.

Here are explicit counts for the denominator and exceptions.

1. The \(S\) low classes give different slopes in one
   class modulo four. The difference of two slopes has
   valuation \(2+\nu_2(v-v')\) because the inverse of
   \(8t^2+3t\) preserves the difference valuation and
   the term with coefficient 12 dominates that with 16.
   Orient the first component of each shortest vector
   positively. For \(g=2^d\ge2\) a possible primitive
   spatial pair determines at most \(g/2\) classes, by
   requiring the slope congruence modulo \(4S/g\) but
   failure modulo \(8S/g\). Its first component is odd
   and its second is prescribed modulo four. The number
   of pairs in the rectangle around \(q\le16S/g^2\) is
   at most
   \((2\sqrt{S/3}/g+1/2)(\sqrt S/g+1)\).
   Summing after multiplying by \(g/2\) over dyadic
   \(2\le g\le4\sqrt S\) gives at most
   \(S/\sqrt3+(s+4)2\sqrt S<.578S\).
   Regular vectors with \(a<2S\) contribute at most
   \((\sqrt{2S/3}/2+1/2)(\sqrt{2S}/4+1)<.145S\).
   Hence more than \(.276S\) charts are regular with
   \(a\ge2S\). The denominator exceeds \(.39SL\) by
   the inner projection and integer endpoint rounding.
2. Three cannot divide \(g_*\). If \(3\mid a\) then
   \(3\mid u_2,\ 3\nmid u_1\), and the first gradient
   component is a unit modulo three. At every other odd
   prime dividing \(a\), the slope of \(B(y)\) is a unit
   by \(a q(w)-\langle u,w\rangle_q^2=12(4S)^2\).
   For each \(t>32765\) coprime to six dividing \(a\),
   at most \(4L/t+1\le4.001L/t\) offsets have \(t\mid b\).
   To bound directions with \(t\mid a\), use the at most
   \(2^{\omega(t)}\le\tau(t)\) roots of
   \(3+4(u_2/u_1)^2=0\bmod t\). Each set of odd pairs
   in one root class has mutual metric distance at least
   \(2\sqrt t\), since half a difference still satisfies
   the same linear congruence. Packing and dividing by
   two for sign gives at most
   \((1+4\sqrt{S/t})^2/2\) per root. This is at most
   \(32S/t\) throughout \(t\le16S\), and \(8.01S/t\)
   up to \(2^{20}\). Each regular vector fixes one chart.
3. By partial summation with
   \(\sum_{t\le X}\tau(t)\le X(1+\log X)\),
   the tail of \(\sum\tau(t)/t^2\) past \(X\) is at most
   \(U(X)=2(2+\log X)/X\). The exceptional offset count
   divided by \(SL\) is at most
   \(4.001[8.01U(32765)+32U(2^{20})]<.029\).

Thus more than **92.5%** of these central regular offsets
pass, for every anchor. The number containing an actual
hit is at most \(6\sum_{i=0}^{N-1}\tau(96(E+iF)+31)\).
Indeed the signed norm embeds injectively within the branch
in the Eisenstein integers of that norm, and unique
factorization gives at most six unit choices times the
divisor count. For a label below \(2^{2k}\) this count
per turn is bounded by \(6(2k+1)^6 2^{k/2}\), treating
the six primes below 16 separately and using
\(j+1\le2^j\le p^{j/4}\) for the others. This is
exponentially smaller than the margin above 92.5%.
Even counting only false passes gives the same percentage
floor. This denominator excludes the singular directions
and the two ends of the outer projection.

## When the moments must include a hit

### A separator for finite support

Suppose the support gives at most \(n\) distinct exact
values \(h_i\) of \(h_y\), all missing \(M\mathbb Z\).
For \(t_i=\nu_2 h_i<\log_2 M\) form
\[
                 \prod_i \frac{h_i-h_y(z)}{2^{t_i}} .         \tag{3}
\]
It vanishes at every support site. Its expectation is
odd, since the constant product is odd and each term
containing \(h_y^j\) has even expectation by
\(\mathbb E[h_y^j]\in M^j\mathbb Z\). Each such term
loses at most \(j(\log_2 M-1)\) powers of two.
This contradiction requires only degree \(2n\) and
the displayed power congruences. The argument works
also for several variables with one quadratic residual.

The actual values matter. At \(h=z^2+7,\ M=8\) put
weights \(41/48,3/32,5/96\) on \(0,4,12\).
All three values have residue seven. The mean is one,
the second moment nine, and (2) holds on the odd class
with variance eight. The mean of \(7-h\) is \(-9\),
even though every value is a multiple of eight.
The expectation need not preserve pointwise divisibility
with rational weights.

### A short-span certificate

For two classes use \(x,\delta,m\) from (2). At two
the alternating Newton sites
\(0,\delta,m,\delta+m,2m,\delta+2m,\ldots\) give
degree \(i=2j+\epsilon\) leading denominator
\(m^j 2^{\nu_2(j!)}\) in \(x\). Indeed at the next
site the \(j\) predecessors in its own class give this
valuation and all opposite differences are units.
On the opposite class there are at least \(j\) same-class
predecessors as well. Dividing the monic Newton product
by this power of two is integer-valued. Successive
evaluation at the sites proves maximality by interpolation.
In \(z\) multiply the denominator by \(D^i\), giving
\(D^\epsilon(PD)^j2^{\nu_2(j!)}\). At odd primes the
usual binomial basis adds the odd part of \(i!\).
For one progression the full denominator is \(P^i i!\).

Let \(H_n(X)=(\mathbb E X^{i+j})_{0\le i,j\le n}\).
With leading denominators \(b_i\) in \(X\), changing
basis in the Gram matrix gives
\(\det H_n(X)\in(\prod_{i=1}^n b_i)^2\mathbb Z\)
when the corresponding product congruences are included.
On an interval of width \(W\), the monic Chebyshev
polynomial at degree \(i>0\) has sup norm
\(2(W/4)^i\). Use that triangular change and Hadamard
to obtain
\[
             \det H_n(X)\le4^n(W/4)^{n(n+1)} .               \tag{4}
\]
If the right side is strictly below the positive
multiple, the matrix is singular. A nonzero polynomial
of degree at most \(n\) has zero expected square, so
the scalar \(X\) takes at most \(n\) values. For
\(X=x\) this means at most \(n\) sites. With
\(X=T\) it means at most \(n\) distinct residuals.
In either case (3) forces a hit.

For example take \(X=x,\ W=\operatorname{diam}(K_y)/D\)
and only dyadic rows. At degree four the determinant
is divisible by \(m^2\) and the upper bound is
\(W^6/256\). The replay uses the more conservative
\(W^3<8m\). The proof also gives \(W^3<16m\).

### Uniform use of the turn variable

The width in \(T\) is always at most 32,766. Without
using any direction, the polynomial
\(\binom{T-1}{N-2}^2\) lies in \([0,1]\) there.
Indeed on each gap between its consecutive zeros the
absolute falling factors are bounded by the products
of factorials from the two ends. Equality to one is
possible only at the extreme turns. Its expectation
is integral under the full congruences. Consequently
it forces an integer turn, at degree \(4(N-2)=131060\)
in \(z\). This argument already applies on a whole
two-dimensional chart if every site is in the true ring.
A larger rectangular clip would invalidate the bound.

On a line improve the leading denominators in \(T\).
For an odd prime \(p\nmid a\) let
\[
 \beta=(B(y)/a-1)/2,\qquad
 X=(MT-C(y))/a+\beta(\beta+1)=(z+\beta)(z+\beta+1).
\]
Then
\[
      \frac{\prod_{i<j}(X-i(i+1))}{(2j)!}
       =\binom{z+\beta+j}{2j}
\]
is locally integer-valued on all integer \(z\), with
leading valuation \(-\nu_p((2j)!)\) as a polynomial in
\(T\). Use \(\binom Tj\) at other primes on unrestricted
hits. In particular every odd prime \(p=2\bmod3\)
is available. Otherwise \(p\mid 3u_1^2+4u_2^2\)
would imply \(p\mid u_1,u_2\) since \(-3\) is a nonsquare,
impossible for a primitive chart direction even if both
components are even.

It follows that we can use the uniform leading denominator
\[
 b_j=j!\prod_{\substack{p\ \mathrm{odd\ prime}\\p=2\bmod3}}
               p^{\nu_p((2j)!/j!)} .                         \tag{5}
\]
Scale each local polynomial by a unit to give leading
coefficient \(1/b_j\). Choose the lower coefficients
simultaneously modulo the local integers by the Chinese
remainder theorem, clearing the finite set of denominators.
The patched polynomial has integral values on all
unrestricted integer hits since \(T\) is integral there.
Products of these polynomials through order \(n\) use
degree at most \(4n\) in \(z\). This establishes the
divisibility for \(H_n(T)\). In the paired example below
take \(Y=(T-i_0)/7\). Its leading quadratic coefficient
is \(1/M\), so every odd prime is available in \(Y\)
and \(b_j=(2j)!/2^j\).

### Exact interval maximum

On \([-1,1]\) let \(P_n\) be the Legendre polynomial,
\(c_n=2^{-n}\binom{2n}n\) its leading coefficient and
\(Q=(x^2-1)P'_n/(n c_n)\). The monic polynomial \(Q\)
has \(n+1\) distinct roots \(x_i\), the endpoints and
interior extrema of \(P_n\). For their cardinal polynomials
\(\ell_i\), \(1-\sum\ell_i^2\) is a positive multiple
of \((1-x^2)(P_n')^2\). Indeed \(Q'=(n+1)P_n/c_n\)
so the interior zeros are double, and the leading sign
fixes positivity. The Gram matrix of the \(\ell_i\)
has trace at most one. Its determinant is at most
\((n+1)^{-(n+1)}\), attained by equal masses at the
nodes. Changing back multiplies this by the squared
Vandermonde. The resulting maximum is
\[
       D_n=\frac{(n-1)!\prod_{j=1}^{n-1}c_j^2}
                    {n^{n-1}c_n^{2n-1}} .
\]
For a derivation, use the product of \(|Q'(x_i)|\),
\(Q=(xP_n-P_{n-1})/c_n\), and reverse the resultant.
This gives \(D_n=c_n^{-n}R_n\) for
\(R_n=\prod_{P_n(t)=0}|P_{n-1}(t)|\).
The Legendre recurrence gives \(R_1=1\) and
\(c_n^{n-1}R_n=c_{n-1}^n((n-1)/n)^{n-1}R_{n-1}\).
Multiplying gives the stated formula. Scale the determinant
by \((W/2)^{n(n+1)}\) on an interval of width \(W\).

The [directed scan](prime_norm_half_lottery_lines.py)
uses FLINT balls and checks strict signs from the first
order through each crossing. The last two columns show
the log base two of the determinant multiple divided by
the exact maximum, rounded to two decimals.

| Variable and denominators | First crossing in (4) | Exact first crossing | Degree in \(z\) | Previous | At crossing |
|---|---:|---:|---:|---:|---:|
| \(T\), ordinary factorial | 36,702 | not needed | 146,808 from (4) | | |
| \(T\), inert primes (5) | 1,535 | 1,534 | **6,136** | −2,797.12 | 559.90 |
| \(Y\), all odd primes | 106 | 106 | **424** | −35.92 | 265.57 |

Thus at degree **6,136** every feasible distribution on
every primitive line with all the indicated congruences
has an actual hit. A hit supplies a point mass, so this
is equivalence. The calculation presupposes a distribution
on the integer sites of the true ring. It gives no quick
algorithm for finding one or certifying that none exists.

## False distributions on genuine long lines

### An abundant family for every physical anchor

Set \(S=4,\ e=1\) and take
\[
        (v,t)=(4+4u,-3u)+4z(1,1),\qquad
        u=32\bmod64,\quad -2^{k-30}\le u<2^{k-30}.
\]
Here \(f=N_0+224(z^2+z)\) with
\(N_0=168u^2+203u+117<85F\).
Since \(N_0=E\bmod64\) for every physical row, this
is a signed chart line. The kernel slope is one, and
the direction has minimal metric norm seven.
There are \(2^{k-35}\) distinct offsets \(v-t=4+7u\)
on this same chart. For the other branch use
\((v,t)=(5+4u,3u)+4z(1,-1)\), \(u=52\bmod64\),
giving \(N_0=168u^2+245u+145\).
All labels have the required low word since
\(E=-1/3\bmod64\). The preceding divisor bound shows
that only an exponentially small fraction of these lines
can contain an actual hit for any fixed anchor.

Write \(C=(N_0-E)/32\) and choose
\(0\le i_0<7\) with \(C=i_0 M\bmod7\). Put
\[
 c=(C-i_0M)/7,\qquad Y=(z(z+1)+c)/M,\qquad T=i_0+7Y.
\]
The constant \(c\) is even, and the two dyadic roots of
\(z^2+z+c=M Y\) are simple at every integral dyadic \(Y\).
Both signs \(z=j,-j-1\) have the same \(Y\). For positive
\(j\) give them conditional masses
\[
            (j+1+\mu)/(2j+1),\qquad (j-\mu)/(2j+1)
\]
so that their conditional mean is the fixed integer \(\mu\).
Use the interior \(Y\) interval
\([1/4-i_0/7,4680+1/4-i_0/7]\), of width 4,680.
The corresponding turns are strictly inside the core.
For each target take the positive integer \(j\) just
below the real inverse. Since \(N_0<85F\),
\(200\sqrt M<j<300\sqrt M\) at physical size, so
successive \(Y\) sites are separated by less than
\(2^{-20}\). Both conditional masses are positive for
all means used here. The paired signs satisfy the actual
individual clips by nonnegativity of the two summands.

### Which moment increments are necessary?

At two, divide in \(z\) to write each rational polynomial
as \(A(Y)+zB(Y)\). The two roots over every dyadic \(Y\)
differ by a unit. Density and interpolation as in the
[dyadic argument](prime_norm_half_lottery_cubics.md)
show that \(A,B\) must be integer-valued locally when
the original polynomial is integral on unrestricted hits.
The conditional expectation replaces \(z\) by \(\mu\).
It suffices at order \(l\) that
\(\mathbb E(Y)_l\) be a multiple of \(2^{\nu_2(l!)}\),
where the parentheses denote a falling factorial.

At odd primes hits are dense in the whole local line.
The shifted binomials \(\binom{z+\lfloor d/2\rfloor}d\)
are a triangular integral basis, by ordinary binomial
translation. Put \(X=z(z+1)=MY-c\) and
\(P_l(X)=\prod_{i<l}(X-i(i+1))\). At degrees \(2l\)
and \(2l+1\) the two basis elements are exactly
\[
             P_l(X)/(2l)!,\qquad (z-l)P_l(X)/(2l+1)! .
\]
Their projections replace \(z-l\) by \(\mu-l\).
If \(\mu=0\), the combined odd modulus on
\(\mathbb E P_l(X)\) is the odd part of \((2l+1)!\)
since \(\gcd(l,2l+1)=1\). At the last even degree
use \((2l)!\) alone. Instead take
\[
          \mu=(\operatorname{lcm}(1,3,\ldots,129)-1)/2.
\]
Then \(2l+1\mid\mu-l\) for \(l\le64\). The even
row suffices at every such order. This mean has fewer
than 256 bits, far below \(j\).

Once earlier \(Y\) moments are integral, the two conditions
on the next moment give one integer residue by the Chinese
remainder theorem since \(M\) is a power of two.
The spacing through order 64 for the shifted mean is
\[
 B_l=2^{\nu_2(l!)}\operatorname{oddpart}((2l)!)
       =(2l)!/2^l .
\]
For the zero mean and both test degrees at that order
replace the numerator by \((2l+1)!\). At later orders
use dyadic congruences only, with increment at most \(2^l\).
The projected conditions imply integrality of the original
moments as well, by the monic relation
\(z^2=MY-c-z\) and the chosen integer mean.

### Maintaining positivity

For each order \(l\) snap the \(l+1\) Chebyshev extrema
of the interior interval to the available paired grid.
For nodes \(Y_i\), use the signed stencil with mass
\(1/\prod_{j\ne i}(Y_i-Y_j)\) at site \(i\).
Interpolation annihilates all lower moments and gives
one at degree \(l\). At the original extrema the
stencil's total variation equals the leading coefficient
of the alternating Chebyshev polynomial, namely
\(\tfrac12(4/4680)^l\). Below order 65 the minimum gap
is at least \(4680/l^2>1\). Thus the snapped norm is
at most \(\tfrac12[(4/4680)/(1-2^{-19})]^l\).
Through order 32,768 the physical mesh is in fact below
\(2^{-100}\), so the same relative error bound applies
even to the smaller gaps.

Reserve half the applicable increment times each absolute
stencil and distribute the remaining mass on the same
sites. Round successive moments to the nearest required
residue by adding the signed errors times the stencils.
Every correction is covered by the reserve and earlier
moments stay fixed. The complete reserve through order
64 with the shifted mean is below
\[
 \frac14\sum_{l=1}^{64}(2l)!
        \left(\frac{2}{4680(1-2^{-19})}\right)^l
       <.264603 .
\]
The dyadic continuation costs below \(2.0\cdot10^{-178}\).
For the zero mean through degree 126 the corresponding
initial reserve is below .745923. The single worst-case
half-step at degree 127 for that mean already costs more
than 4.08 on the entire width \(32766/7\), by the same
Chebyshev extremal bound. With the shifted mean, degree
130 would cost more than 1.60 for that single step.
These are limits of this reserve prescription.

This gives positive distributions on the actual integer
ring satisfying **every unrestricted polynomial congruence
through degree 129 and every dyadic one through 65,536**,
even on empty lines. The degree-424 bound in the table
gives the opposite result for the same family with all
moduli. The intervening exact threshold remains open.

For real sites the distinction is stronger. At \(Y=0\)
the two opposite real roots have exact turn \(i_0\).
On an empty line they are irrational. Give them positive
weights with mean zero. All raw moments are integral by
the monic quadratic recurrence. At two the roots also
exist with unit difference, so the constant term after
division is integral locally for every unrestricted
dyadic congruence. The real mixture thus passes at all
dyadic degrees. Formula (3) uses integer sites.

## Exact replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_lines.py
~~~

The [replay](prime_norm_half_lottery_lines.py) used seed 166.
The coefficient grid checked 1,470 quadratics, 30,870
residues and 15,268 variance envelopes. Across 222
different nonempty progression lists, 1,554 Hermite
pivots and 10,878 congruence checks agreed. Twenty
empty clipped sets of hits had quadratic witnesses.

| Turns | Direction | Charts | Offset progressions | Projected lines | Locally viable | Hit lines | Quadratic passes | True sites |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 11 | Shortest | 360 | 558 | 1,936 | 1,659 | 122 | 517 | 132 |
| 11 | Gcd two | 360 | 1,440 | 5,404 | 1,009 | 124 | 185 | 132 |
| 32,767 | Shortest | 96 | 136 | 39,955 | 35,492 | 32,107 | 35,492 | 118,812 |
| 32,767 | Gcd two | 96 | 336 | 110,010 | 22,915 | 21,757 | 22,857 | 118,812 |

The local batches agreed on **every** projected line with
the individual quadratic solve. They can be computed
without scanning the full projection. The replay scans
it for verification. The shortest-direction large panels
had 303 one-class and 3,082 two-class false positives.
The alternative had 16 and 1,084. On the short panels
the conservative degree-four test covered 659 and 458
two-class lines and excluded 59 and 18 quadratic false
passes. Both full traversals matched independent signed
enumeration, including the exact integer turns.

All 16 scaled legal endpoint plants and 16 empty high-word
alternatives agreed with 1,048,544 direct discriminants.
At \(p=251\) all 128 extra anchor choices on the paired
line were empty. The first had anchor zero. All its 32,767
discriminants independently confirmed emptiness. Exact
distributions of 14 sites each met every congruence through
degree 13 for means zero and 22,522. Smallest masses
exceeded .07096 and .07124 respectively. The checks also
confirmed irrational turn-zero roots and their integer
moment recurrence. These are identity and false-positive
controls, with no production prime labels or fitted model.

### Physical consequences

For fixed rows, (1) gives an upper bound on projected
length \(2\sqrt{J_1/24}/S^{3/2}\). At
\(s=110730931,110730932,110730933\) the respective upper
bounds are 4.204, 1.487 and .526. The last two give the
same bound of \(2^{110730933}\) line calls per row and
branch. Both branches and 1,024 rows cost at most
**\(2^{110730944}\)** line calls per packet. This saves
four exponent bits on the earlier fixed-row sufficient
line depth. It still exceeds the [rational chart call
bound](prime_norm_half_lottery_cubics.md) by 27,675,899
exponent bits. Each chart needs the inverse and reduction
and each retained line needs the actual clipped-root
matching and turn test. At the physical depths the
shortest vector has both components below \(4S\) and
equal dyadic valuations, so the inherited bound of
[660 substitutions](prime_norm_half_lottery_runs.md)
applies. The alternative direction also requires its
selection, local inversions and subsequent progression
traversal. Counting a solution of the higher moment
feasibility problem as one elementary operation would
underprice even a single line.

The obstacle is present at both ends. At the one-line
depth the construction explicitly visits \(2^{110730944}\)
charts. For \(64\le s\le66438548\), even after the cheap
quadratic test, more than \(.36SL\) central regular
offsets per row and branch remain for the shortest rule.
More generally, before checking finite chords at any
\(64\le s\le k/2\), the \(.276S\) charts with shortest
norm at least \(2S\) force at least
\(.276S(\sqrt2 L/8-1)\) locally viable projected offsets
for **any** one primitive direction per chart. For higher
\(s\) even one setup per chart exceeds \(2^{k/2}\)
per row and branch. This concerns explicit per-offset
solvers and per-chart setup. A computation aggregating
many finite-chord answers without visiting them separately
would require a new cost argument.

Keep the [two unguarded packets and complete proof
accounting](prime_norm_half_lottery_runs.md). Under
Dirichlet GRH and zero prior exclusions there are more than
\(2^{221461753}\) or \(2^{166096735}\) eligible prime
anchors per slot at fixed slope at proof depths
110,731,001 and 166,096,019. The deterministic acquisition
budgets from the [shared reader](prime_norm_half_lottery_cubics.md)
give conditional floors .52667404 and .52470821. Each
requires the entire acquisition within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds. These budgets charge
the two input pairs, reusable 4,194,176-byte bitmap,
128-bit rank choice, position work, setup, 75 reserve
days, one proof and independent signed replay. Per path
use 553,654,609 squares and 996,578,221 linear steps or
498,289,591 and 830,483,167, at .0066899224 T4 seconds
per square and 0–.001 per linear step. The execution,
distance and rank debits remain .002002, \(2^{-60}\)
and \(2^{-103}\). Even a bit per chart at the one-line
depth on one packet at 320 GB/s costs more than
\(2^{110730877}\) years. Retire offset-by-offset
acquisition. Keep **139,017–159,354 years for 50%** in
the [direct pilot model](prime_near_precision.md) on
one M4 thread and one T4 under independent final survivors.

Two prime-researchers independently supplied the projection,
singular batching, congruence and interval determinant
arguments and the symmetric construction. The local M4
replays and probes took **9.55 CPU seconds**, 10.98
summed wall seconds and 82,624,512 bytes peak RSS in
six low-priority runs. The final full replay used 4.15
CPU and 4.49 wall seconds. No GPU or cloud work.
