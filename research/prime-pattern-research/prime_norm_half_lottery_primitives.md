# Reflection intervals and the cost of their endpoints

## Protocol · 2026-12-20

Continue the [projection experiment](prime_norm_half_lottery_sections.md)
with the two original reflections. Replace the
successive approximate diagonals by conjugate
reflections interchanging the two halves of
a nested orbit class. Predict two consecutive
intervals of words with opposite orientations.
Check the exact partition including high lifts,
all local parities, repeated differences in
characteristic two, both endpoint values and
the remaining constant around the cycle.

For the first bit use every even exponent
\(6\le j\le16\) and every folding depth
\(1\le k\le j/2\). Compare the full cycle with
polynomial inversion and the first bit of the
two-branch reader. Count disagreements when
dropping high lifts and when retaining just the
lower endpoint with primitive normalized there.
A single discrepancy rejects an identity.
Compare the actual cost of acquiring endpoints
to the [terminal algorithm](prime_norm_half_lottery_sections.py).

For all six moments use the prescribed odd
depths \(5\le h\le15\), modulus \(8M\) with
\(M=2^h\), and a shear of a single limiting
graph. Compare pointwise with both original
branches. Check all aggregate bits by direct
evaluation, including the two real boundaries
and the odd gate. Test whether the horizontal
bin and two low bits replace the shear. Use
the same orbit intervals and repeated high
folds, and check a streaming alternative using
one affine line per class modulo \(2m\), where
\(M=2m^2\). Compare it with the shared Euclidean
method through \(h=23\). Time three repetitions
including setup, count operations separately,
and check missing shear, curvature and cut
controls. The objective is a reduction of the
exponent of the work.

Two prime-researcher derivations suggest testing
short local primitives and geometrically simple
primitives. For the latter use four nearby
orbit segments with increments \((1,\pm1)/7\)
modulo the unit square. Check whether the
ordinary and reflected weights cancel away
from the center and whether the mixed central
differences span all six bits. Include a real
graph witness at small precision, and seek a
proof at both physical depths allowing separate
residue classes, high bits, Boolean combinations
of polynomial inequalities and sparse exceptions.
A bound for all endpoints of one primitive
does not by itself rule out direct access to a
particular scalar. Retain the two packet laws,
actual acquisition budgets, proof and replay.
One low-priority M4 thread, no GPU or cloud,
no large search or prime-label fitting.

### Before replay

The inverse orientation from the prime-researcher
gives a second test, using the limiting vertical
coordinate over \(x=1,\ldots,M\). Try one common
interval for both odd corrections, undo the
quadratic carry by the \(2m\) stride, then reverse
the resulting slopes to reuse the four main
[concatenated floors](prime_norm_half_lottery_corners.md).
Predict ten floor calls per \(m\) and one
initial lift. Compare all six outputs, the
pointwise carries, the four parity classes of
the low bin bit and the augmented linear rank
over the prescribed depths through 19.

For the geometric test allow a dyadic fold
by \(T\le 2^{j/20}\) aliases, a free simultaneous
dispatch by both coordinates modulo any fixed
\(B\le2^{j/20}\) and their first \(\lfloor j/256\rfloor\)
high bits at the folded precision. Try to rule
out per-chart polynomial tests of total degree
\(2^{j/20}\) even with \(2^{j/2}\) arbitrary
exceptional points. Test central mixed differences
on ideal masks using exact rational coordinates
and the two possible odd gates. Include a
negative control omitting the reflected term
and a small actual folded path witness. Check
the numerical slack by integer exponents.

### After the ordinary floors

The first pass gave 506,175 Euclidean divisions
at \(h=23\), against 25,548 for the earlier
shared recursion. Try returning to stride \(m\).
The inverse graph has a uniform quadratic
coefficient \(3\bmod8\) after scaling. Reindex
the suffix of the odd interval by subtracting
one period. The difference of two complete
binomial sums should recover both restricted
bits on exactly the same slope descent.
Use a single half-stride Taylor step per pair.
Compare each shifted and original intercept
with the real points for \(h\le15\), and compare
aggregate results and divisions through 23.
Test a direct sum using the two possible starts
for the suffix, then compare the timing of all
methods with caches both empty and populated.
Retain the ordinary floor comparison.

### Independent check on the correction interval

Translate just its even horizontal points down
by \(M\) and reverse order. Predict that the
two sums of bits zero and one of the resulting
centered quotient over the prefix
\(x=-2t,\ 0\le t<(M+1)/3\) are \(B_2\)
and \(B_2+B_3\). Use direct quadratic evaluation
at the smaller modulus \(4M\) through \(h=15\).
Check both real endpoints and retain a control
dropping the final input.

## Results

The words do collapse into one interval of
differences. Its two uncanceled endpoints encode
exactly the original unknown answer. There is a
quantitative obstruction to recovering them by
a common geometric primitive, for **every
nonzero binary combination of the six moments**
and for the original quarter square. It applies
after folding up to \(2^{\lfloor j/20\rfloor}\)
high lifts.

In the other direction the six moments reduce
to one horizontal traversal with a uniform
quadratic coefficient. The two odd corrections
use only the first two bits of one shorter
prefix. A change of origin puts that entire
prefix on the same Euclidean descents as the
four main terms. This is a second realization
of the earlier operation count. Both methods
still need exponentially many descents.

## Putting the six bits on one fixed graph

Use \(M=2^h=2m^2,\ h\ge5\) odd, and \(T_h=(M/2-1)/3\).
Let \((x,y)\) satisfy
\[
 F(x,y)=18x^2+3x+24y^2+9y+1=0 .
\]
Write \(y=g(x)\) and \(x=-f(y)\) over the
dyadic integers. These permutations reduce at
all dyadic precisions. Here \(f=\Phi_{-1/3}\)
in the [original notation](prime_norm_half_lottery_toggles.md).
The target change is \(M/6\). Linearizing in
the first argument gives
\[
 Z=\Phi_{T_h}(y)+M/2
   = f(y)+M\frac{18f(y)-1}{3(12f(y)-1)}
   = -x+M(1-2y)\pmod{8M}.                                  \tag{1}
\]
The quadratic error has valuation at least
\(2h-1\). The fraction is \(3-2f\bmod8\),
and \(x+y=3\bmod4\) by the original equation.

Use \(q=8M=2^j\) here. Give zero weight outside
the centered interval \(-M/2\le y<M/2\).
Inside it take
\[
 x-1=r+Mn,\quad 0\le r<M,\quad
 G=(M-2)/3,\quad \chi=[r<G],\quad X=-n+2r+4\bmod8.
\]
Indeed \(Z\bmod M=M-1-r\), so \(X\) is the
quotient in (1) and \(\chi\) is the excess over
the [branch cut](prime_norm_half_lottery_toggles.md).
Also \(r=2-y\bmod4\). Put \(a_i(z)=\binom{z+1}i\bmod2\).
A single weight on the graph is
\[
 \begin{split}
 w={}&(a_2(X),a_3(X),a_4(X),a_5(X),\\
 &r_0(a_2(X)+a_2(X+\chi)),\\
 &r_0(a_3(X)+a_2(X+\chi)+a_3(X+\chi))) .
 \end{split}
\]
Subscripts on integers denote bits starting
at zero. Its XOR is \((A_2,A_3,A_4,A_5,B_2,B_3)\)
by the two-branch identity. This derivation
retains the lower and upper edges separately.

### Changing the direction of the sum

Now traverse \(0\le r<M\) once, putting
\[
 d=\left\lfloor\frac{g(1+r)+M/2}{M}\right\rfloor\bmod8 .
\]
There is exactly one \(n\bmod8\) placing
\(y\) in the required centered interval. Since
\(g'(1+r)=1+4r\bmod8\) is its own inverse there,
Taylor expansion gives \(n=-(1+4r)d\bmod8\).

One small parity identity removes several
terms. Over centered \(y\) in the four classes
\(0,1,2,3\bmod4\), the sums of \(n_0\) are
\(1,0,0,0\) at every \(h\ge4\). At \(h=4\)
the counts are \(1,2,0,2\), by substitution
modulo 32. When doubling \(M\), pair each
old \(y\) with \(y+M\) if negative and \(y-M\)
otherwise. The corresponding \(x\) changes by
the same signed \(M\bmod4M\), since the inverse
derivative is one modulo four. The new low
quotient bits sum to the old \(n_0\) on the
negative side and \(1+n_0\) on the other.
The additional \(M/8\) per class is even.
In particular \(\sum r_0n_0=\sum(1+r_1)n_0=0\).

To see the full change of variables, with
\(E=1+n_0\) the four main terms pointwise are
\[
  n_1+r_0,\quad E(n_1+r_0),\quad
  n_2+(1+r_0)n_1+r_1+1,\quad E(n_2+(1+r_0)n_1+r_1+1).
\]
The last two terms are \(r_0\chi E\) and
\(r_0(1+n_1+\chi(n_1+n_0))\).
These follow from the eight bin values or Lucas's
rule. In the sum, \(r\) is a permutation and
\(\sum r_0\chi=1\) because \(G=2\bmod4\).
Use \(n_0=d_0,\ n_1=d_0+d_1\) and
\(n_2+(1+r_0)n_1=d_2+d_1(d_0+r_0)\).
For \(I=\{G\le r<M:\ r\text{ odd}\}\) this gives
\[
 \begin{aligned}
 A_2&=\sum a_2(d),& A_3&=\sum a_3(d),\\
 A_4&=\sum(a_4(d)+r_0a_2(d)),&
 A_5&=\sum(a_5(d)+r_0a_3(d)),\\
 B_2&=1+\sum_I d_0,& B_3&=\sum_I d_1 .                       \tag{2}
 \end{aligned}
\]
In particular both correction bits have the
same interval. Translate its even \(x=1+r\)
by \(-M\) and reverse order. This subtracts one
from \(d\bmod4\) and gives exactly
\[
 x=-2t,\qquad 0\le t<(M+1)/3 .
\]
The length is odd. For \(D(t)=\lfloor(g(-2t)+M/2)/M\rfloor\)
the two sums of \(D_0,D_1\) are **\(B_2,B_2+B_3\)**.
Only modulus \(4M\) is needed for this prefix.

## Computing the moments

At an arbitrary point \(x\), let \(a=g'(x)\)
and \(c=2/(16g(x)+3)^3\), the quadratic
coefficient from the [implicit derivatives](prime_norm_half_lottery_sections.md).
For increments divisible by \(m/2\), all terms
beyond the quadratic vanish modulo \(8M\).
Indeed the cubic coefficient is
\(-16ac/(16g(x)+3)\), of valuation five.
The fourth has valuation at least five by
the same recursion, and for higher terms the
bound of degree minus one suffices even at
\(m=4\). For the derivative the same estimates
allow the linear update modulo \(16m\).

* For stride \(2m\) the quadratic is \(4M i^2\)
  modulo \(8M\), hence \(4M i\). Recenter the
  rotated point at the first \(x=1+r\bmod2m\).
  The \(m\) quotients on that row are
  \(\lfloor((a+4m)i+b)/m\rfloor\bmod8\)
  with \(b\) obtained by dividing the centered
  intercept by \(2m\). Reverse the row to put
  the slope in class three modulo four. Four
  [concatenated floors](prime_norm_half_lottery_corners.md)
  recover the main output. The suffix on odd
  rows costs two more floors, for \(10m\) calls.
* For stride \(m\), put \(N=2m\) and start
  at \(x=1+r,\ 0\le r<m\). The quotient is
  \[
    d(i)=\lfloor(ai+b)/N\rfloor+3i^2\bmod8,
      \qquad b=\lfloor(g(x)+M/2)/m\rfloor\bmod8N .
  \]
  Here \(c/2=3\bmod8\) for **every** prefix.
  On odd rows \(I\) starts at \(l=\lceil(G-r)/m\rceil\).
  Replace \(i\ge l\) by \(i-N\), making one full
  period starting at \(s=l-N\). Then
  \(d(i-N)=d(i)-1\bmod4\). Pascal's identity
  gives \(a_2(d)+a_2(d-1)=d_0\) and
  \(a_3(d)+a_3(d-1)=d_1\). Thus one shifted
  complete row gives both corrections.

In general the shift by \(s\) changes the two
parameters to \(a+6Ns,\ b+as+3Ns^2\bmod8N\).
The slope modulo \(N\) stays the same. Generate
\(m/2\) rotated points from one initial root,
and for the other row use \(u=m/2\), ordinate
\(g(x)+au+cu^2\bmod8M\) and derivative \(a+2cu\).
Only \(c\bmod64\) and \(a\bmod32m\) are needed
before this half step. Recenter each origin as
above. The half step changes the slope by a
multiple of \(N\), so one centered Euclidean
descent handles both rows and both possible
additional starts. The [15-bit moment transform](prime_norm_half_lottery_corners.py)
is linear on ascent after adding its boundary
terms. XOR the two finished main states before
their common readout, and likewise the two
shifted states.

The derivative difference has valuation two
plus the input difference valuation. The main
slopes modulo \(N\) therefore visit each residue
one modulo four exactly once per pair census.
The earlier algorithm visits those three modulo
four. Negation interchanges the censuses. In a
centered Euclidean step it gives the same absolute
remainder, hence identical lengths. The even
and odd row costs also match since residues
\(1,5\bmod8\) go to \(7,3\bmod8\) respectively
(for \(N=8\) the two slopes are also distinct).
Thus the shared divisions agree at every depth.
The reorientation simplifies the input arithmetic.

## Exact telescoping on the rotation

Use either the preceding \(q=8M\) and six
weights, or \(q=2M\) and the [quarter square](prime_norm_half_lottery_unpaired.md)
\(1\le x\le q/4,\ 0\le y<q/4\) for \(A_2\).
All sums in this section are XORs. The two
reflections and rotation are
\[
 \begin{aligned}
 R_\sigma(x,y)&=(x',y+\sigma(x-x')),\quad
 x'=(x+8\sigma y+c_\sigma)/7,\quad (c_+,c_-)=(1,-2),\\
 A=R_+R_-&:\quad (x,y)\longmapsto
              (-47x-16y-11,12x-47y-17)/49 .
 \end{aligned}
\]
Start at the fixed point of \(R_-\) given by
\(56y_*^2+21y_*+2=0,\ y_*=0\bmod2,\ x_*=-(4y_*+1)/3\).
The derivative is odd. The [doubling argument](prime_norm_half_lottery_sections.md)
makes \(P_i=A^iP_*\) one cycle at each precision,
with both coordinate differences of valuation
\(\nu_2(i-i')\) for distinct indices. In these
indices \(R_-\) negates and \(R_+\) sends \(i\)
to \(1-i\).

For \(T=2^k,\ 1\le k\le j/2,\ N=q/T\), let
\[
 \bar w(i)=\sum_{\lambda<T}w(P_{i+\lambda N}),\qquad
 b(i)=\bar w(i)+\bar w(1-i).
\]
At a multiple \(i\) of \(T\) apply the words
\((A R_-)^{e_1}(A^2R_-)^{e_2}\cdots
(A^{2^{k-1}}R_-)^{e_k}\) from right to left,
with binary exponents. Induction on \(k\)
gives the two sets of indices
\[
 i+[1-T/2,0],\qquad -i+[1,T/2].
\]
In the induction the new rightmost reflection
replaces \(i\) by \(T-i\) when doubling \(T\).
These images cover each residue modulo \(N\)
once as \(i\) varies. In particular the half
of the interval with negative orientation
pairs up with the positive half via \(R_+\).
The child weight equals
\[
   \sum_{a=0}^{T/2-1} b(i-a)=(1+E^{-1})^{T/2-1}b(i),
 \qquad E b(i)=b(i+1).
\]
The prior folding is \((1+E)^{q-N}\) on \(w\).
Both expressions follow by factoring at each
power of two in characteristic two.

A periodic primitive \(\Psi(i)+\Psi(i-1)=b(i)\)
exists since the complete sum of \(b\) vanishes.
It satisfies \(\Psi(-i)=\Psi(i)\) by reflection
and the common value at zero. Each child now costs
\(\Psi(i)+\Psi(i-T/2)\). Summing all children
and pairing opposite arguments leaves
\[
                    \boxed{\Psi(0)+\Psi(N/2)} .               \tag{3}
\]
Expanding this difference sums \(b\) from 1 to
\(N/2\). Reflection supplies exactly the other
half of \(\bar w\). The primitive's arbitrary
constant cancels. Its half-cycle difference is
the entire unknown parity. The streaming control
computes it at \(T=2\) using the actual reflected
images and both high lifts.

### Local windows

For the quarter square at \(T=2\) the folded
weight on the half graph is the original hit
test at full precision. A vertex inside the
square has exactly one possible matching lift.
The [isolated hit estimate](prime_norm_half_lottery_sections.md)
gives more than \(2^{.79j}\) hits with no
different hit within \(n=\lfloor j/12\rfloor\)
reflection steps, even through exterior points.
Put \(H=\lfloor(n-1)/2\rfloor\). Apart from at most
\(2(2H+1)\) exceptional centers satisfying
\(1-i-t=i\bmod N\) for some \(|t|\le H\),
such a hit yields \(b(i)=1\) surrounded by
\(H\) zeros on each side. Indeed \(A^t\) and
\(R_+A^t\) use at most \(2|t|+1\) steps.
Also discard the \(O(H)\) centers within
\(H+1\) of the index wrap. This allows any
positive dispatch period \(p\), even when
it does not divide \(N\). A rule for
\(\Psi\) using only a radius \(r\)
window of \(b\) and \(i\bmod p\) fails whenever
\(2r+p\le H\). The windows at \(i-r-1\) and
\(i+r+s\) are both zero, with \(0\le s<p\)
chosen to match the residues. The required
primitive values differ by one.

## No small common geometric primitive

Consider a bit given either by the original
quarter square or any nonzero binary linear
combination of the six weights. On the graph
modulo \(N=q/T\) permit a proposed primitive
to use the following data.

* Take any dyadic \(1\le T\le2^L\) and any
  fixed positive \(B\le2^L\), where \(L=\lfloor j/20\rfloor\).
  Choose a separate rule for each residue pair
  modulo \(B\) and the first \(p=\lfloor j/256\rfloor\)
  high bits of both ordinary coordinates modulo \(N\).
* In each chart permit arbitrary Boolean
  combinations of real polynomial sign tests
  with sum of degrees at most \(2^L\).
  Allow a free scalar constant on the right of
  the difference equation and up to \(2^{j/2}\)
  points where the equation can fail.

At both physical depths, even these rules cannot
satisfy the primitive equation. This concerns
a **common function on the graph**. Formula (3)
alone could still have a different direct
evaluation. A primitive whose value is defined
by the preceding endpoint convention can be
shifted by one iterate to write a forward
difference, but we avoid charging any such
shift to the rule. With the original convention,
sum the equations at times \(-\ell+1,\ldots,\ell\)
and evaluate the primitive at \(-\ell,\ell\).

### A central jump surviving every fold in range

Normalize by \(q\) and write coordinates
\(X,Y\bmod1\). Over a center the \(T\) aliases
are precisely the translations
\[
             (\lambda/T,a\lambda/T),\quad
                  a=g'(x)\bmod T,\quad 0\le\lambda<T.
\]
Indeed a change by \(N\lambda\) in \(x\) has
this linear effect modulo \(q\), since \(T^2\mid q\).
Fix the low coordinate classes modulo
\(\operatorname{lcm}(4,T)\). This fixes the odd
slope and the low bits of \(r\) used by the
mask. Away from distances \(2/q\) from the edges,
the six-weight mask has vertical cuts at
\(n/8,n/8+1/24\) and centered height \(1/8\).
The quarter mask has cuts at 0 and \(1/4\)
and height \(1/4\).

At \(Y=1/(128T)\), choose a vertical jump of
the unshifted mask. For the six coordinates,
the jumps at \(n/8,\ n=0,1,2,3\), with
\(r=0\bmod4\), are \(100100,000100,111000,010000\).
At 0 and \(1/24\) with \(r=1\bmod4\) they are
\(111111,000010\). These six vectors have rank
six, so one of these choices works for any
specified nonzero combination. Both classes
exist on the graph by permutation. Use 0 for
the quarter mask.

No other alias changes there. For the six
masks, different types of vertical edges
cannot coincide under a dyadic shift. For
the same type, any nontrivial coincident alias
moves \(Y\) by a nonzero multiple of \(1/8\)
because the slope is odd. The quarter mask uses
the identical argument with \(1/4\). Consider
the four centers differing by
\[
                   0,\quad U=(1,-1)/7,\quad
                   V=(1,1)/7,\quad U+V .
\]
The last three centers cannot meet a vertical
cut of any alias at the chosen jump, since
their horizontal offsets introduce a factor
seven in the denominator. The fourfold XOR
of the folded masks therefore changes by one.
At one side it is one. Centers displaced
horizontally by \(\pm1/(4096T)\) with square
neighborhoods of side \(2^{-14}/T\) work.
Unrelated vertical cuts are at least \(1/(168T)\)
from the jump and all horizontal edges are
at least \(1/(896T)\) from the chosen height
after the shifts. These follow by clearing
denominators, with the height's factor 128
excluding equality.

### Making the four paths agree in pairs

Write \(C\) for the linear part of \(A\), \(S\)
for that of \(R_+\). Take
\[
 \ell=1+\lceil\nu_7(B)/2\rceil,\quad
 D=\operatorname{lcm}(B,T,4),\quad J=7D49^\ell .
\]
There are integer vectors \(Z_-,Z_+\) divisible
by \(7\cdot49^{\ell-1}\) with
\[
 C^\ell Z_-=U,\qquad C^{-\ell}Z_+=V\pmod{\mathbb Z^2}.
\]
For both use \(7\cdot49^{\ell-1}z(1,0)\),
where \(2\cdot4^{\ell-1}z=1\bmod7\). Each
numerator matrix \(49C^{\pm1}\) has trace
four modulo seven and determinant zero there.
Apply Cayley–Hamilton to its first column.

Propagate the unwrapped vectors \(C^\ell Z_-\)
and \(C^{-\ell}Z_+\). Reduce modulo the integer
lattice only after applying \(C^i\) or \(SC^i\).
At all negative times through \(-\ell\),
the \(U\) difference is integral, both before
and after applying \(S\), since the denominator
is at most \(7\cdot49^{\ell-1}\) and divides
that number. At positive times through \(\ell\)
the \(V\) difference has the same property.
At time zero the reflected \(U\) difference
is still integral, since \(SC^\ell\) is the
linear part of \(R_-A^{\ell-1}\). Thus among
all ordinary and reflected terms only the
ordinary central term contributes to the
fourfold XOR.

For integral templates choose vectors \(E_\pm\)
satisfying, componentwise,
\[
 E_\pm=0\bmod D,\qquad
 E_\pm=-qZ_\pm\bmod 7\cdot49^{2\ell}.
\]
The congruences are compatible because
\(2\ell-1\ge\nu_7(D)\). Representatives have
size at most \(7D49^{2\ell}<2^{24+j/5}\).
Use displacements \(C^\ell(E_-+qZ_-)\) and
\(C^{-\ell}(E_++qZ_+)\), which stay integral
at all test times including the reflected
images. Their normalized errors are at most
\(4\max|E_\pm|/q\), using preservation of
\(3x^2+4y^2\). All four initial templates agree
on the fixed dyadic low bits. At the respective
matching endpoints the actual displacements
are \(E_\pm+qZ_\pm\), so the residues modulo
\(B\) agree after reducing modulo \(N\) away
from seams.

### From templates to actual conic points

Take an integral center in the chosen
neighborhood, in a compatible dyadic class
of a graph point modulo \(2^a\), where
\(a=\nu_2(D)\). Choose any lift to residues
modulo \(J\). Vary the center by multiples of
\(J\) in both directions. Every ordinary and
reflected iterate then varies by the corresponding
real linear transformation before wrapping,
and by integer multiples of \(D\) before
reduction. This holds for the affine shifts
because their denominators divide \(7\cdot49^\ell\).
It also holds independently for each displaced
center in its own class. Rounding to the
specified classes costs \(O(J/q)\) in normalized
coordinates.

Put \(\delta=2^{-\lceil .11j\rceil}\). Choose
the common variation away from all wrap and
mask seams at every test time, and away from
all chart and polynomial boundaries at the
two endpoints. To make the count explicit,
scale the variation by \(T\), in a square
of side \(2^{-14}\). All the linear parts
and inverses have norm at most two. Only
a bounded number of distinct alias cut lines
per direction meet this square per image.
Indeed the union of their locations has spacing
at least \(1/(24T)\) before scaling, with
\(O(1/q)\) changes from the integer convention.
At each endpoint there are at most nine wrap
choices and \(2^{2p}\) high cells per choice,
with low residues fixed on each wrap choice.
Counting the eight endpoints, both coordinate
cuts and all intermediate times, the total
degree including all lines is below
\[
             2^{40}+2^{14+2p}(2^L+1).
\]

For a degree \(d\) polynomial the area within
\(100T\delta\) of its zero set in a bounded
unit square is at most \(2^{20}dT\delta\)
here. Drop constants and repeated factors.
Use a generic square mesh of side \(100T\delta\)
on a slightly larger square. Each grid line
has at most \(d\) intersections. A component
wholly inside a cell has a leftmost point where
both the polynomial and its vertical derivative
vanish. Generic rotation and squarefreeness
allow Bézout's bound \(d(d-1)\) on these points,
including singularities. Counting the cells
at each crossing and a two-cell halo gives
the displayed bound since \(dT\delta\ll1\).
The sum of excluded areas is below \(2^{-28}\).
The integer check reserves 130 bits of margin
in \(\lceil .11j\rceil-2L-2p\). The template
rounding and the small \(E_\pm\) errors also
fit inside this allowance.

Now sample independently in the four boxes
of side \(\delta\) in the original normalized
units, with the indicated residues modulo \(J\).
The [rescaled completion bound](prime_norm_half_lottery_sections.md)
gives main count \(q\delta^2 2^a/J^2\)
with error at most \(2^{70+j/2+a/2}\).
In detail the dyadic class leaves a permutation
of length \(q/2^a\). Its derivative difference
valuation gains \(a\), costing at most \(2^a\)
in the [complete sum bound](prime_norm_half_lottery_unpaired.md).
The two odd conditions cost the square of
the odd part of \(J\) in the main count.
Writing \(c=\log_2(B/2^{\nu_2(B)})\) gives
\(\log_2 J\le a+2c+16\) with \(a,c\le L\).
The log ratio of main term to error therefore
exceeds
\[
 j/2-2\lceil .11j\rceil-3L/2-4L-110>553{,}540
\]
at all four precisions. The log main count
exceeds \(j/2+60\). Within each box reduction
modulo \(N\) is injective on the graph because
the first-coordinate width is less than \(N\).
Each iterate permutes the reduced graph.
Consequently all shifted exceptions together
remove at most \((2\ell+1)2^{j/2}\) choices
per box. Select four remaining actual points.

Sum their primitive equations over the
specified times. The two endpoint sets cancel
in pairs in the chosen charts. Any common
constant cancels fourfold. The right side
has XOR one by the central jump and the
matched paths, a contradiction. The same proof
applies directly to the forward convention by
using times \(-\ell,\ldots,\ell-1\).

## Replay and cost

Use the [local replay](prime_norm_half_lottery_primitives.py).
The final run used one low-priority Apple M4
thread with cached dependencies offline.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_primitives.py
~~~

| Exact check | Quarter | Six moments |
|---|---:|---:|
| Local children | 29,118 | 116,478 |
| Reflection words before high lifts | 86,856 | 348,432 |
| Individual lifted terms | 669,888 | 3,028,992 |
| Complete endpoint comparisons | 33 | 39 |
| Wrong local answers omitting high lifts | 5,188 | 38,874 |
| Wrong totals from normalized lower endpoint alone | 18 | 39 |

The original two branch tables confirmed all
43,680 in-window masks. Omitting the shear
changed 41,348 and omitting the cut changed
5,465. The inverse affine rows independently
checked 43,680 terms. Dropping the quadratic
correction changed 21,840 quotients. The
full-period variant checked 252 main and 126
shifted periods, or 65,520 terms, against
independent Newton lifting. Direct quadratic
evaluation at \(4M\) checked 14,562 negative
prefix inputs. Omitting its last term changed
the correction pair at five of the six depths.

The six totals in order at \(h=5,7,\ldots,23\)
were \(000010,111001,010101,111100,001101,
101010,101111,000101,111100,011010\). The
prime-researcher independently reproduced
the first eight using dyadic lifts and scalar
floor sums. The augmented rank reached seven
at 19, excluding a fixed affine relation
across this set. This rank measures identities
among moments on small prescribed instances.

For the geometric result the control checked
4,224 mixed jumps, 128 ranks at all odd slopes
through \(T=64\), 24 central displacements and
the physical inequalities. For a small actual
counterexample take \(q=1024,\ T=2\) and the
two paths modulo 512
\[
 \begin{aligned}
 (190,189)&\to(435,356)\to(344,423),\\
 (148,179)&\to(489,418)\to(366,429).
 \end{aligned}
\]
The low bits and first three high bits agree
at both ends. The two forward sums of \(b\)
are 1 and 0. Omitting the reflected term gives
1 and 1. The hit test substitutes the small
representatives into the full equation modulo
1024.

| Output and method | First call, CPU ms | Three warm calls, median CPU ms |
|---|---:|---:|
| First bit, \(h=15\), terminal interval | .217 | .178 |
| First bit, \(h=15\), streaming endpoints | 13.742 | 13.289 |
| Six, \(h=13\), previous shared | 17.677 | .324 |
| Six, \(h=13\), inverse ordinary | .605 | .583 |
| Six, \(h=13\), inverse shared | 18.086 | .342 |
| Six, \(h=13\), streaming endpoints | 16.148 | 16.912 |
| Six, \(h=23\), previous shared | 40.154 | 15.055 |
| Six, \(h=23\), inverse ordinary | 35.407 | 35.389 |
| Six, \(h=23\), inverse shared | 33.340 | 11.839 |

The timer includes the initial lift, all
recenterings and the final output. Clear the
moment and transform caches before the first
call, with imports already complete. At 23
the ordinary version used 20,480 floor calls
and 506,175 divisions. Both shared versions
used 6,388 centered levels and 25,548 divisions.
The two earlier warm depth-23 comparisons
were 13.686 versus 11.264 and 13.737 versus
12.279 ms. Timing differences on small integers
give no physical speed estimate. The final
run used 2.33 CPU seconds and 2.42 wall seconds.
Four runs used 7.94 CPU seconds, 8.28 summed
wall seconds and 86,360,064 bytes peak RSS.
Small in-memory derivations and independent
controls were untimed. No GPU or cloud use.

### Consequences for discovery

At \(h=110730997,166096015\) the paired
calculation alone takes \(2^{55365497}\) or
\(2^{83048006}\) pairs. Each needs a rotation,
an inversion, signed updates and a descent with
two or four intercepts, even before the remaining
label work. No prime labels or measured enrichment
came from this calculation.

Keep two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 positions with possible overlap,
zero prior exclusions, the conditions at two and
three and the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md).
The latter charges prime generation, reductions,
2,048 starts per prime and strikes. Under Dirichlet
GRH the supply per slope and position exceeds
\(2^{221461753}\) or \(2^{166096735}\) proof-eligible
prime starts. The [full accounting](prime_norm_half_lottery_strands.md)
charges 110,730,897 or 83,048,388 input bytes,
10,800 seconds setup, four .001-second actions
per position, a 4,194,176-byte bitmap, selection,
output and 75 reserve days. Proof and independent
signed replay each need 553,654,609 or 498,289,591
squares plus 996,578,221 or 830,483,167 linear
steps at .0066899224 and 0–.001 T4 seconds
respectively. The .52667404 and .52470821
conditional floors require exact acquisition,
including screening, calibration, final labels,
retries and handoff, within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds. Neither
implementation fits.

The [direct estimate](prime_near_precision.md)
of 50,775,841–58,204,067 days is **139,017–159,354
years for 50%** on one M4 thread and one T4
at pilot rates, with independent final survivors,
proof and replay. The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 threshold requires
a distinct prime of at least 100 million decimal
digits, earliest verifiable UTC proof, reproducible
deterministic verification, public methods and
code, hardware and timing records, unrestricted
redistribution, independent checking and
publication after EFF-approved refereed review.
No qualifying discovery.

## Next experiment

The two odd corrections are now ordinary bits
of a fixed function on \(0\le t<K_h=(2^h+1)/3\).
Use \(K_{h+2}=4K_h-1\) and split the new interval
by its high input bits. Taylor expansion controls
the resulting translations of \(g(-2t)\).
Test whether combining full permutation sums
with the shorter final interval closes a bounded
recurrence for the actual two bits. Track the
extra top bits of every unfinished interval,
including the removed last point. Test the
same transfers on \(A_2,A_3\) and the remaining
joint outputs. Charge the growth of the required
state and any high-precision initial conditions.

### First two-level test before replay

Write \(U=M/2,\ v(t)=(g(-2t)-1)/2,\ z=\lfloor v/U\rfloor\).
Split \(K_{h+2}=2U+K_h\) into two whole
permutation periods and one shorter tail.
Predict that the first two periods cost
only the full three-low-bit histogram of \(z\),
while the tail requires bits two and three of
\(z\) over the old prefix. Test \(h=5,7,\ldots,15\)
by direct lifting and all odd \(h\) through
23 by affine rows. Check every translated
quotient at small depth. Test whether the
old corrected prefix pair alone, or that pair
plus the full two-period contribution, determines
the new pair by a depth-independent map. Check
whether the full term alone works after the
known constant. Retain the first collision per
rule. For stronger closure test whether the
same low data can determine the next pair for
all analytic maps with these translations.
Distinguish that uniformity question from the
single prescribed graph.

### After the first collision

The transition at 9 and 13 had old pair 2
and full term 2, with different outputs even
at the same depth modulo four. Check a stronger
statement about the cost of answering a range
of starting heights. Apply the same vertical
translation \(v\mapsto v+c\) on the same graph
at every subsequent depth. For \(k=1,\ldots,4\)
and \(h=5,7\), try obtaining every sequence of
\(k\) future pairs at fixed first low bit using
\(c=8U b,\ 0\le b<2^{2k-1}\). Verify the original
old data for every shift. A general argument
must distinguish free access to the input from
precomputing an autonomous state.

## Two additional depth bits

Represent a pair by the integer with those
two bits, least significant first. Let
\[
 P_h=\bigoplus_{t<K_h}\left(\left\lfloor
       \frac{v(t)+U/2}{U}\right\rfloor\bmod4\right).
\]
This is precisely \((B_2,B_2+B_3)\) by the
negative prefix identity. The function \(v\)
is a dyadic permutation because the differences
of \(g\) have the same valuations as the input
differences. Its derivative is
\((1-24t)/(16g(-2t)+3)=11+8t\bmod16\).
So for \(0\le t<U\) and \(i=0,1,2\),
\[
 v(t+iU)=v(t)+iU(11+8t)\bmod16U .
\]
The quadratic coefficient is \(4/(16g(-2t)+3)^3\)
and \(16\mid U\), so all higher terms drop out.
Write \(z=z_h(t)=\lfloor v(t)/U\rfloor\bmod16\).
The first two intervals of length \(U\) give
\(\lfloor(z+2)/4\rfloor\) and
\(\lfloor(z+5)/4\rfloor+2(1+t)\bmod4\).
The extra high bit sums to zero over the full
interval. The third interval of length \(K_h\)
gives \(2+\lfloor z/4\rfloor\bmod4\) at each
position. Its length is odd. Consequently
\[
 \begin{aligned}
 C_h &=\bigoplus_{t<U}
 \left(\left\lfloor\frac{z+2}4\right\rfloor
 \mathbin{\oplus}\left\lfloor\frac{z+5}4\right\rfloor\right)
                                                        \bmod4,\\
 R_h &=\bigoplus_{t<K_h}\left\lfloor\frac z4\right\rfloor,\\
 P_{h+2}&=2\mathbin{\oplus} C_h\mathbin{\oplus} R_h .       \tag{4}
 \end{aligned}
\]
The first summand mask has period eight in
\(z\), since adding eight toggles bit one in
both floors. The remaining \(R_h\) uses the
two higher, uncentered bits on the shorter
prefix. The third interval cannot be inferred
from \(P_h,C_h\) alone.

For an efficient independent check take
\(U=m^2,\ t=r+mi\). After removing the low
digit the quotient is
\[
 z=\left\lfloor\frac{v'(r)i+\lfloor v(r)/m\rfloor}{m}\right\rfloor
                 +12i^2\bmod16 .
\]
Indeed the quadratic coefficient is 12 modulo
16, and higher terms vanish after scaling.
The correction is zero on even \(i\) and 12
on odd \(i\). Eight scalar floors per half row
give \(C_h,R_h,P_h\) together. This test still
uses \(m\) initial roots and \(16m\) floors.

The replay checked 58,242 translated terms
through \(h=15\) directly and 8,184 half rows
through 23, comparing the outputs to the
earlier shared reader through 25. Dropping
\(R_h\) failed on five of ten transitions.
At 7 and 9 the input pair was 2 and the next
pair was 2 and 0 respectively. At **9 and 13**
both \((P_h,C_h)=(2,2)\), yet \(R_h\) was 0
and 3, with next answers 0 and 3. These two
depths also agree modulo four.

### A bound for varying the initial height

Keep the same graph and change the origin of
the vertical mask, replacing \(v(t)\) by
\(v(t)+c\) at all subsequent depths. Take
\(c=8U b,\ 0\le b<2^{2k-1}\). All these cases
have identical old data even if the entire
list \(v(t)\bmod8U\) is free. They realize
**all \(2^{2k-1}\) possible histories** of
\(k\) future pairs with fixed first low bit.

Indeed for two different choices write the
valuation of the difference of their shifts
divided by \(U\) as \(2i+e,\ e=0,1\). Then
\(1\le i\le k\). The first \(i-1\) future
quotients are identical modulo four. At the
\(i\)-th depth every quotient changes by an
odd multiple of \(2^e\), so bit \(e\) flips
in every summand. Its XOR flips since the
length is odd. This proves injectivity. The
first low bit is fixed because the shift is
divisible by \(8U\). The direct check verified
340 histories across \(h=5,7\) and \(k=1,\ldots,4\).

A state predicting all these outputs without
further input needs at least \(2k-1\) bits
in this family. The proof permits efficient
algorithms reading shifts as needed and says
nothing about compressibility of the one
sequence at \(c=0\).

The extension used one full run and one focused
replay of the two new functions. It added 3.57
CPU seconds and 3.97 wall seconds. In the full
rerun the old and inverse shared methods at
depth 23 had warm medians 15.174 and 14.720 ms
and cold times 39.771 and 43.005 ms. All six
runs together used **11.51 CPU seconds**,
12.25 summed wall seconds and 86,360,064 bytes
peak RSS. This extension gives no discovery
credit.

### Next decisive experiment

Target the unshifted residual \(R_h\) directly.
Pair equal low residues of \(v(t)\) after
changing the real input interval by one third.
Test whether the maps induced by multiplication
by three on the low coordinates can replace
the real cut by whole permutation sums. Track
the exact quotient at each endpoint and any
new unknown weighted sums. Compare against
(4) and both original branches. Require the
absolute answer with the cost of constructing
the permutation or its aggregate.
