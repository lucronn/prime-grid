# Repeated diagonal projections of the prescribed conic

## Protocol · 2026-12-20

Continue the [half-modulus reflection](prime_norm_half_lottery_unpaired.md).
The actual calibration bit is the parity of points
\(1\le x\le q/4,\ 0\le y<q/4\) with
\[
 F(x,y)=18x^2+3x+24y^2+9y+1=0\bmod q,\qquad
 j=h+1,\quad q=2^j .
\]
The two physical values of \(j\) are 110,730,998
and 166,096,016. The proposed shortcut is to
replace each projection by a smaller conic and
carry a compact description of the residual intervals.

1. Reapply the projection through every possible
   level on exact small grids. Use a section with
   \(x\) divisible by \(T=2^k\). Track all ordinary
   boundaries, including \(x=q/4,\ y=0\). Compare
   the graph on the reduced modulus \(H=q/T^2\),
   all recovered points, every local parity and
   the final bit against direct polynomial inversion.
   Include an independent calculation that lifts
   the four parents of each child. Check whether
   retaining only the two reflected roots works
   below the first stage.
2. Combine the \(T\) high lifts of each sequence of
   reflection choices using a single affine orbit
   in a \(T\)-by-\(T\) grid. Try to cut the amount
   of work per sequence without listing its lifts.
   Check which orbit parities cancel or duplicate
   after the real endpoints are imposed. Count
   the remaining directions after combining the
   translations and all sequences. Seek a lower
   bound on actual graph samples even if an
   alternative arrangement uses arbitrary real
   slopes, free Boolean combination and separate
   rules on different residue classes. Distinguish
   a formal direction count from a proof that a
   direction is needed on the prescribed graph.
3. Test two reflections directly on the original
   square. Use \(x+y\) and \(x-y\), allowing division
   modulo \(q/2\). Compare the number of isolated
   points, loops and accessible points when both
   reflections are allowed. Test a stronger version
   that can traverse exterior points before returning.
   Require a physical bound before retiring this
   approach. Count both orientations and allow any
   choice of which endpoint to pair first.

Use all even \(j=4,6,\ldots,14\), every depth
including the final modulus one, and an additional
panel at \(j=16\) if affordable. Use signed unit
increments in the diagonal slopes. For the jump
test use a small exact lift of both directions
modulo powers of seven, with all branches through
three steps. Compare the first three projected
conics and include an explicit boundary failure
control. Reject a proposed identity on a single
counterexample. Price the unknown calibration and
all remaining acquisition against the existing
packet plans. No production-sized input, prime
prediction or large search. Use one low-priority
Apple M4 CPU thread, no accelerator and no cloud.

### Before the replay

For \(k\ge3\) predict one ordinary floor sum of
length \(T/2\) per reflected branch at each child
point. Test this against every individual lift and
the two original interval floors. Check the
predicted fourfold repetition of the slopes from
\(1\bmod4\) and the change under a half turn.
At \(k<3\) use the literal lifts. Include the
last depth \(H=1\) and the entire sequence of
local parities at each depth.

Two independent derivations suggest a lower bound
on affine cuts via a small circle in a single
residue class, and a bound on short reflection
walks by two simultaneous choices modulo powers
of seven. For the first, use signed charts,
\(k=2048\), and allow arbitrary Boolean rules
per residue pair modulo the full product of
the reduced reflection denominators. Test the
order of every normal and the possible additional
denominator three on the small charts. For the
walks, compare the full reflection graph with
a single path and verify a proposed isolated
fraction by exact rational area calculations.
Test whether even walks leaving the square
for up to \(\lfloor j/12\rfloor\) steps must
miss exponentially many occupied vertices.

### Before the final checks

The first depth-three itinerary test at \(j=18\)
selected 729 residue pairs but none of its 68
central hits. Increase just that check to \(j=22\)
and test both walks on actual selected points.
For the affine lower bound grant a free dispatch
by any one fixed integer modulus through
\(2^{\lfloor j/20\rfloor}\) in both coordinates
and by their first \(\lfloor j/128\rfloor\) high
bits. Aim for a lower bound of \(2^{2044}\)
straight cuts in one of the resulting charts.
For a separate scalar evaluation use the terminal
section \(T^2=q\) through \(j=24\). Compare its
direct low-coordinate version with the earlier
paired floors and charge every input and division.

### Before testing the shortened terminal interval

At the final section use \(m=\sqrt q/2\) and
one rotated point per \(m/2\) classes. Pair the
affine progressions at a distance \(m/2\), then
test reversing both axes and exchanging the
coordinates of **one common slope problem**.
Use a single inverse of the product of the two
unit derivatives to get slope and inverse slope.
Choose the shortest signed distance modulo
\(2m\) after the exact symmetries and pay for
every binary correction. Include an alternative
with no exchange or reversal, and the previous
paired floors. Count both interval length and
Euclidean divisions. Test all unit slopes one
modulo four through \(m=64\), every intercept,
and every actual pair through \(j=24\) against the
unshortened sum. Keep the simplest procedure
if the gain disappears when setup is charged.

### Before checking the shortest-interval distribution

The shortened intervals at \(j=24\) totaled
431,813 versus 4,299,271 with the old reader.
Investigate whether this saving can change
the exponent at the physical depths. Reduce
each of the four choices further modulo \(m\)
for a lower bound. Predict nearly uniform
individual distributions of the signed distances
up to reflection on the unit circle. For the
reversal, replace the quotient by its smooth
phase and split the low input at two thirds of
its bits. Test the second-order expansion and
the exact distribution of its quadratic coefficient
on both inverse graphs. Require a bound without
independence of the four distances. Target total
residual length at least \((1/32-2^{-20})m^2\).
Use each actual representative through \(j=24\),
then separate complete low-residue checks for
\(d=\log_2m=15,18\). Keep the distinction between
interval support, Euclidean cost and actual time.

### Before checking early Euclidean termination

Bound the division saving itself by comparing
each shortened sum to the complete ordinary
Euclidean descent on its slope. Exchange of
coordinates replaces a unit by its inverse.
Test the length difference predicted by reversing
the continued fraction. Track how early the
integer count can vanish using the residual
moduli and the actual shortened length. Use a
degree-\(2^{96}\) Fourier cutoff and interval
padding \(2^{-44}\) to control the smallest tails.
Aim for a saving below two parts per million
in the **number of Euclidean divisions** at
the physical depths. Check all odd slopes through
modulus 16,384 and every shortened terminal
interval in the previous grid. Leave arithmetic
cost per division separate.

## Result

Repeated diagonal projection is exact all the way
to modulus one. Each step has four parents. Their
contributions can be collected into one floor sum
per reflection sequence, including all high lifts.
The first-bit calculation at the end can use one
initial conic solve, one inversion per pair and
one ordinary floor sum per pair. The simpler
rotated implementation with no shortening of
the floor interval was fastest on the small tests.

Three restrictions on extending this result hold at
both physical inputs.

* At depth 2,048 an exact description of the
  reduced parity by affine comparisons needs
  at least \(2^{2044}\) distinct boundaries in
  one chart, with the free residue and high-bit
  information specified below. This holds on
  the actual graph after all cancellations.
* Even allowing paths through exterior points,
  more than \(2^{.79j}\) hits are isolated from
  other hits by every sequence of at most
  \(\lfloor j/12\rfloor\) of the two original
  diagonal reflections.
* Reversal and transposition gave 21% fewer
  Euclidean divisions at 24 bits. At either
  physical depth the reduction in division
  count against the previous paired reader is
  below **two parts per million**. The proof
  charges the loss of early termination as
  precision grows. The arithmetic cost of each
  division can vary.

The results concern a single calibration bit.
The target still requires all the other bits
and the actual candidate labels.

## The recursion and its high lifts

Write \(y=g(x)\) for the dyadic solution of
\(F(x,y)=0\) and \(G=g^{-1}\). Each is a
permutation at every dyadic precision by odd
divided differences. The implicit equation gives
\[
 g'=-\frac{12x+1}{16g+3},\qquad
 g''=\frac4{(16g+3)^3},\qquad
 G''=\frac4{(12G+1)^3}.
\]
For either graph \(\nu_2(f'(x)-f'(x'))=2+\nu_2(x-x')\)
by subtraction of the ratios. The derivative
is one modulo four. At every center the Taylor
coefficient of order \(i\ge1\) has valuation at
least \(i-1\) by the quadratic recursion with
unit linear coefficient.

At step \(k\) use \(T=2^k,\ H=q/T^2\). Let
\(C=g(0),\ u=g'(0)\). Choose \(c_k=C\bmod4^k\)
centered and \(b_0=0\). Set
\(b_{k+1}=b_k+2^k e_k\) with \(e_k=\pm1\)
so that \(\nu_2(b_{k+1}-u)=k+1\).
The two signs give the two even differences
after the next division, exactly one of which
is twice an odd unit. In particular \(|b_k|<T\).
For the current \(b=b_k,\ c=c_k\) set
\[
  x=TZ,\quad y=c+TbZ+T^2R,\qquad
  F_k(Z,R)=F(x,y)/T^2 .
\]
The coefficient of \(Z\) is
\((3+(48c+9)b)/T\), an odd integer. The coefficient
of \(R\) is \(48c+9\), also odd. The quadratic
part is \(18Z^2+24(bZ+TR)^2\).
Thus these are again dyadic permutations, with
\[
      f_k(Z)=\frac{g(TZ)-c-TbZ}{T^2},\qquad R=f_k(Z)\bmod H.
\]
The derivative difference has precisely the
same valuation as for \(g\) since
\(f_k'=(g'(TZ)-b)/T\). The first three pairs
\((b,c)\) are \((-1,-1),(1,-1),(-3,-17)\).
For example the second reduced equation is
\[
     42Z^2+192ZR+384R^2-9Z-39R+1=0\bmod q/16 .
\]

### Four parents, then one full orbit per word

Modulo four the equation forces
\(R=e_kZ+l_k\) with \(l_k=(c_{k+1}-c_k)/T^2\).
Indeed in \(F_k\) the square coefficient of
\(Z\) is two modulo four, so the square
contributes just \(2Z\) there. The choice of
sign makes the resulting slope \(e_k\).
For the child \((z,r)\), set
\(R=e_kZ+l_k+4r\) in \(F_k\). The quadratic
and linear coefficients \(A,B\) in \(Z\) are
both two modulo four. The difference at two
roots factors as \((Z'-Z)(A(Z'+Z)+B)\).
The roots modulo \(H/2\) are \(2z\) and
\(-(B/2)/(A/2)-2z\). The two additional lifts
add \(H/2\) to each root, with the same
substitution for \(R\). These four parents
are distinct. Each child has a unique even
root modulo \(H/2\), so the construction
partitions the graph. Carry the XOR of all
four parent weights to the child.

For an equivalent description let \(S_b\) be
reflection along \((1,b)\) in the original
coordinates, fixing \(y-bx\). Write \(O=(-1/12,-3/16)\)
for the real center. Then
\[
 S_b(X)=O+P_b(X-O),\qquad
 P_b=\frac1{3+4b^2}
 \begin{pmatrix}4b^2-3&-8b\\-6b&3-4b^2\end{pmatrix}.
\]
The affine translation is
\(-(1+3b)(1,b)/(2(3+4b^2))\), integral at two
for odd \(b\). For \(b=b_i\) and \(2^{i-1}\mid x\),
\[
        x+x'=-\frac{1+3b+16b(y-bx)}{2(3+4b^2)} .
\]
Here \(y-bx-C\) has valuation at least \(2i-1\)
by Taylor expansion. The numerator has valuation
\(i\) since \(1+(3+16C)b=(3+16C)(b-u)\).
The reflection therefore exchanges the two
halves of that low class. Iteration partitions
the original graph by the \(T\) words
\[
          S=S_{b_1}^{\epsilon_1}\cdots S_{b_k}^{\epsilon_k},
              \qquad \epsilon_i\in\{0,1\},
\]
applied from right to left. A word maps the
class \(T\mid x\) isometrically onto one class
of \(x\bmod T\), since its first matrix row
has an odd first entry and even second entry.

At one child sample \((Z,R)\), the original
points from that word are exactly the following
\(T\) lifts modulo \(q\), with \(P\) its linear part.
\[
     S(TZ,c+TbZ+T^2R)+\lambda(q/T)P(1,b),
                       \qquad 0\le\lambda<T .                  \tag{1}
\]
Indeed \(Z+\lambda H\) gives the same \(R\bmod H\)
and exhausts the lifts. This derivation accounts
for both choices of representatives at every step.
It works with signed or least representatives.

### One floor sum for the whole translated orbit

Let \(U,V\) denote the two coordinates before
the \(\lambda\)-translation in (1), and put
\[
 (A,B)=P(1,b)\bmod T,\quad a=B/A\bmod T,\quad
 u_*=\left\lfloor\frac{V}{q/T}\right\rfloor-
          a\left\lfloor\frac{U-1}{q/T}\right\rfloor.
\]
Both components of the vector are odd. The
subtraction of one implements the horizontal
edge exactly. The slope \(a\) is \(g'(U)\bmod T\)
by differentiating the conic identity and using
\(g'(TZ)=b\bmod T\). Hence for \(T\ge4\) all
slopes one modulo four occur four times by
the derivative valuation.

For \(T\ge8,\ n=T/4\), reindex by the first
translated bin, which permutes every residue.
The desired parity is
\[
 V_a(u_*)=\sum_{i<n}[ (ai+u_*)\bmod4n<n]
         =\sum_{i<2n}\left\lfloor
                      \frac{ai+u_*-n}{4n}\right\rfloor\bmod2. \tag{2}
\]
In the second half of the sum, translation by
\(n\) adds \(an=n\bmod4n\), with a constant
integer quotient repeated an even number of
times. Subtracting the two original interval
floors proves (2). Smaller \(T\) can use the
literal points. There are \(HT=q/T\) floor
calls if every child and word is visited.
Equation (1) also provides a separate control
for each four-parent step.

## Why an affine description still grows

The following is a representation bound for
the XOR of (1) on the actual section graph.
Fix \(k=2048\) and either physical \(j\). Give
an algorithm the residues of both \(Z,R\) modulo
any one fixed positive integer \(m_0\) up to
\(2^l,\ l=\lfloor j/20\rfloor\), and the leading
\(p=\lfloor j/128\rfloor\) bits of both standard
representatives. In each resulting chart permit
an arbitrary Boolean function of signs of real
affine forms in the two coordinates. Some chart
requires **at least \(2^{2044}\) distinct lines**.
This counts the entire representation. It gives
no such lower bound on the length of an adaptive
evaluation path or on computing the aggregate
without forming the per-sample weights.

### Distinct directions

Every word has odd diagonal entries at two.
For a product of an odd number of the reflections
the off-diagonal valuations are three and one,
by the displayed matrix formula and addition
modulo the next bit. For two distinct words of
the same parity consider \(P Q^{-1}\), removing
their common prefix up to conjugation. At the
first disagreement \(i\) there is one factor
\(P_{b_i}\) and an odd number of later factors.
All later slopes equal \(b_{i+1}\bmod2^{i+1}\),
so their matrices equal \(P_{b_{i+1}}\bmod2^{i+2}\).
Because each squares to the identity, the product
reduces to \(P_{b_i}P_{b_{i+1}}\) or its inverse
at that precision. Its lower left entry has
valuation exactly \(i+1\). Indeed the difference
of the lower left entries of the two factors
has that valuation by subtracting
\(-6b/(3+4b^2)\), and the diagonal differences
have strictly higher valuation. Conjugating a
plane norm rotation by an isometry preserves it
or inverts it. Neither off-diagonal is zero.
Thus all \(2T\) row directions, counted without
sign, are distinct, including both rows within
each word.

Put
\[
 D=\prod_{i=1}^k\frac{3+4b_i^2}{\gcd(3,b_i)} .
\]
It is coprime to six, clears all linear matrices
and satisfies \(\log_2D\le k^2+3k\).
All row norms lie between \(1/2\) and 2 by
preservation of \(3x^2+4y^2\). Two different
directions therefore have sine separation at
least \(1/(4D^2)\) by the integer determinant.
This also holds for their perpendiculars.

### A surviving change at each of many rays

Use signed representatives and restrict
\((TZ,c+TbZ+T^2R)\) to agree with \(O\) modulo
\(D\). This specifies one residue pair since
\(T\) is invertible there. All transformed
points before the translations in (1) are
integral away from three. At three every matrix
has lower left divisible by three, and upper
left \(1\) or \(-1\bmod3\), according as
\(3\nmid b_i\) or \(3\mid b_i\). Thus the second
coordinate is integral. For at least half the
words the first coordinate is also integral,
since the upper-left signs multiply and a
nontrivial sign character has equally many of
each. The remaining words have denominator
exactly three in the first coordinate. Their
modular representative differs from the real
one, in units of \(q\), by \(1/3\) or \(2/3\)
modulo one. In particular its translated first
coordinate stays at least \(1/(3T)\) from the
two cuts at the real center, up to the fixed
center displacement \(O(1/q)\).

In the real plane
\[
     W=\big((TZ,c+TbZ+T^2R)-O\big)/q
\]
take the circle of radius \(\rho=2^{-6-k-p}\).
Set \(\alpha=1/(1024D^2)\), \(\delta=\rho\alpha^2/16\).
For each word with integral image use the ray
where its first row vanishes on \(W\) and the
second row is positive. Take two points on
the circle at angles \(\pm\alpha\) from this ray.
Around their preimages in \((Z/H,R/H)\) place
squares of side \(\delta\). The linear map to
\(W\) has rows \((1/T,0),(b/T,1)\), so the
displacement is below \(2\delta\). The origin
shift and the unit endpoint convention cost
less than \(2/q\) in the transformed plane,
negligible against \(\rho\alpha\) by the
precision inequality below.

At \(\lambda=0\) this word changes the answer
between the two boxes. Its other lifts with a
vertical boundary at the circle must have
first displacement \(1/4\) modulo one. At that
lift the second displacement is \(1/4\) or
\(3/4\), since both direction components are
odd. The positive second coordinate excludes a
change from that lift. A second-coordinate cut
for the same word has constant sign between
the boxes. All other words have separate
directions with sine gap at least \(256\alpha\).
Their cuts at the center therefore have constant
sign between the boxes. The remaining cuts are
separated by the lift spacing or by the extra
third. Thus the full XOR has opposite values
on the two boxes, even after all high lifts.

### Actual graph samples and free dispatch

Write \(m_0=2^a m_1\) with \(m_1\) odd and
\(N=\operatorname{lcm}(m_1,D)\). Extend the
specified odd residue pair to one pair modulo
\(N\). Fix \(Z=0,\ R=f_k(0)\bmod2^a\). On
dividing these last classes by \(2^a\) after
subtracting the origins, the resulting graph has
length \(H'=H/2^a\). It is still a permutation
and the derivative difference valuation increases
by \(a\). The [residue-pair completion](prime_norm_half_lottery_unpaired.md)
therefore bounds the error on each box by
\(2^{14+a}(j+1)^2\sqrt{H'}\). In its primitive
complete sum the number of possible stationary
classes increases by at most \(2^a\). All
interval Fourier estimates apply to the
rescaled signed intervals as before.

The main count is \(H'\delta^2/N^2\), up to
rounding already allowed in the completion.
A sufficient inequality for strict positivity,
using \(\log_2N\le\log_2D+l-a\), is
\[
        j/2>130+3k+10(k^2+3k)+2l+2p .                         \tag{3}
\]
The two margins are 551,477 and 21,832,404 bits.
Hence each box contains an actual graph sample
in the same signed residue pair.

The chords joining those pairs lie between
radii \(\rho(1-2\alpha^2)\) and
\(\rho(1+2\alpha^2)\), by the cosine bound and
the allowed displacement. Different chords are
separated by more than \(200\rho\alpha\). One
straight line meets this annulus in at most two
pieces each shorter than \(6\rho\alpha\), by
the squared radii difference. It can meet at
most two of the chords. Both signed chart
coordinates in units of \(H\) have magnitude
less than \(2^{-p}\) because \(|b|<T\).
Discard chords crossing either sign axis, at
most four altogether. The remaining chords
occupy at most four dispatch charts, since
conversion to standard representatives adds
the same modulus within each sign choice.
Some chart has at least \(T/8-1\) such chords.
Each joins different Boolean answers, so a
line must meet it. Rounding up gives the claimed
\(T/16\) lower bound. The argument also works
at growing \(k\) subject to (3), giving growth
faster than any polynomial along that sequence.

## Two diagonal reflections and exterior walks

Let \(L=q/4\). On the full graph modulo \(2L\)
take the two reflections
\[
 R_\sigma(x,y)=(x',y+\sigma(x-x')),\qquad
 x'=(x+8\sigma y+c_\sigma)/7,\quad c_+=1,\ c_-=-2 .
\]
Here \(\sigma=\pm1\). Their product \(R_+R_-\)
is
\[
             (-47x-16y-11,\ 12x-47y-17)/49 .
\]
Its linear part is the identity modulo four and
both displacements are odd. Doubling a step
multiplies the displacement by the identity plus
the previous linear power, which is twice a
matrix equal to the identity modulo two. Thus
the displacement after \(2^r\) steps has valuation
\(r\) in both coordinates. The product is a
single cycle through the \(2L\) addresses.
The plus reflection swaps parities. In cycle
coordinates a reflection acts by \(i\mapsto b-i\)
since it inverts the product. The two constants
are consecutive, so the minus reflection has
two fixed vertices. The undirected graph with
loops removed is a single path.

A hit is an address in the specified square
satisfying the full equation modulo \(4L\).
For two internal points a common diagonal modulo
\(2L\) is also an ordinary common diagonal, by
the interval bounds. Hence an internal image of
a hit still satisfies the full equation by
factoring the difference along that diagonal.
The minus reflection need only be used as an
edge when the endpoint changes.

### Isolated vertices in the occupied path

Scale the square to unit side. For each sign
the two image coordinates, up to \(O(1/L)\),
are
\[
      (x+8\sigma y+a,\ 6\sigma x-y-\sigma a)/7
\]
with an even integer \(a\). Each choice costs one
line condition modulo seven. For the two signs
together these conditions are independent, so
each joint polygon costs density \(1/49\).
Clip the unit square by the four inequalities
per sign. Summing the areas for the plus and
minus images separately and dividing by seven
gives \(1/3\) each. For the joint calculation
the positive rows use \(a=-6,-4,-2,0,2,4\) and
columns \(b=2,4,6,8,10,12\). The first three
rows before division by 49 are
\[
 \begin{pmatrix}
 0&0&1/94&11/141&0&0\\
 0&1/24&37/188&44/141&605/4512&0\\
 1/94&37/188&13/24&1031/1504&44/141&11/141
 \end{pmatrix}.
\]
The other three follow by reversing rows and
columns. The [replay](prime_norm_half_lottery_sections.py)
uses rational line intersections and signed
polygon areas. The joint fraction is
\(5861/55272\), giving isolated fraction
\[
             1-2/3+5861/55272=8095/18424
                              \quad\text{(about 43.94%)} .     \tag{4}
\]
For the finite error, use the earlier square
mesh of \(P=2^{\lfloor j/8\rfloor}\) bins per
side. Each polygon has at most eight new
boundary lines. At most \(200P\) boundary boxes
and \(P^2\) completion errors per polygon suffice.
There are at most 81 offset pairs and 18 single
offsets. As before \(P^2\Delta/q<2^{-12}/P\)
for \(\Delta=2^{14}(j+1)^2\sqrt q\).
Including the two possible loops and division
by the hit count, the error in (4) is below
\(2^{20}/P\) at either physical depth.

### Allowing arbitrary intermediate vertices

There is a lower bound even for a jump between
hits by **any** word of length at most
\(n=\lfloor j/12\rfloor\), allowing every
intermediate point outside the square. A reduced
word must alternate the signs, so there are
two starting directions.

In the original square take a central box of
side \(L/16\). Follow both paths from its center
using unwrapped real coordinates. At each step
add \(2La\) to the first numerator and
\(-2\sigma La\) to the second, with \(a\) an
integer. Choose three consecutive values placing
the new first coordinate between \(17L/16\)
and \(31L/16\). The spacing is \(2L/7\), and the
interval length exceeds three times that spacing.
Point differences preserve \(3x^2+4y^2\).
Thus for every point in the central box the
difference from the central first coordinate
is at most \(\sqrt{7/3}\,L/32<L/16\).
All intermediate first coordinates stay strictly
between \(L\) and \(2L\).

For any choice of both itineraries the condition
of integrality through step \(n\) specifies
one residue pair modulo \(7^n\). To see this,
the linear numerator matrix modulo seven is
\((1,-\sigma)^{\mathsf t}(1,\sigma)\).
The first row after \(i\) alternating steps
before division is \(2^{i-1}(1,\sigma_0)\bmod7\)
where \(\sigma_0\) is the starting sign. The
two rows for the two starting signs are independent.
They specify exactly the two new digits at each
step. Integrality of the first coordinate gives
the second by the fixed diagonal. The three
allowed choices are distinct modulo seven, so
first divergence gives disjoint classes. There
are \(9^n\) classes in all.

By the uniform residue-pair estimate each class
has at least
\[
          \frac{q}{4096\cdot49^n}-\Delta
                     >\frac{q}{8192\cdot49^n}
\]
hits in the box. The strict inequality uses
\(49^3<2^{17}\) and \(j/2-83>17n/3\).
Multiplication by \(9^n\) and \((49/9)^2<2^5\)
gives **more than \(2^{.79j}\) isolated hits**.
The allowed lengths are 9,227,583 and 13,841,334.
The full path is connected, so a scheme knowing
arbitrary distant occupancy ranks has a different
cost question.

## Terminal evaluation with one inversion per pair

Set \(m=2^d=\sqrt q/2,\ d\ge3\). One may sum
the terminal words by low coordinate instead of
forming the products \(P\). Combine two low
classes first. For \(1\le x_0\le m\) and
\(0\le i<m\) take \(x=x_0+mi\). If \(y_0=g(x_0)\)
then the Taylor formula gives
\[
       y=y_0+m s i\bmod q,\qquad s=g'(x_0)+2m\bmod4m .
\]
Indeed the quadratic coefficient is two modulo
four, and \(i^2=i\bmod2\). The required \(y\)
interval gives \(V_s(b)\) in (2) with \(n=m\)
and \(b=\lfloor y_0/m\rfloor\). A sibling a
distance \(m/2\) away has slope \(s+2m\bmod4m\)
by the derivative valuation.

Use the [rotation](prime_norm_half_lottery_lifts.md)
on the limiting target at precision \(4q\).
Its first \(m/2\) points cover every class of
\(x\bmod m/2\) once. At a point \((x,y)\)
put \(A=-(12x+1),\ B=16y+3\). Invert \(AB\)
once modulo \(8m\). Multiplying by \(A^2\) and
\(B^2\) gives \(D=g'(x)\) and its inverse.
Add \(2m\) to both modulo \(4m\) to get
\(s\) and \(t=s^{-1}\). The sibling displacement is
\[
       y'=y+D(m/2)+6(m/2)^2\bmod q .
\]
Here \(-(18+24D^2)/(48y+9)=6\bmod16\), and
the cubic remainder vanishes even at \(m=8\).
Return both origins to the interval \(1,\ldots,m\)
by taking
\[
 b=\lfloor y/m\rfloor-s\lfloor(x-1)/m\rfloor,\qquad
 c=\lfloor y'/m\rfloor-(s+2m)\lfloor(x+m/2-1)/m\rfloor
                                                      \pmod{4m}.
\]
The floor with \(x-1\) includes the end column.

The binary identities used in the replay are
\[
 \begin{aligned}
 V_{s+2m}(c)+V_s(c)&=\lfloor(s+c)/2\rfloor\bmod2,\\
 V_s(c+2m)+V_s(c)&=c\bmod2,\\
 V_s(c)&=V_s(s-1-c)=V_t(-tc).
 \end{aligned}                                                \tag{5}
\]
For the first identity use the last sum in
(2). The integer halves of the index sum to
an even number. On odd indices the remaining
change is the parity of
\(\sum_{i<m}\lfloor(si+\lfloor(s+c-m)/2\rfloor)/m\rfloor\).
Permutation of the low residues and \(s=1\bmod4\)
give the formula. For the second identity add
the two floors using their difference by half
a period and permute residues modulo \(2m\).
The last two alternatives reverse both coordinates
of the \(m\)-square or exchange them. The reversed
intercept is \((1-s)(m-1)-c=s-1-c\bmod4m\).

After charging the first correction in (5),
use the two endpoints \(b,c\) or \(-tb,-tc\)
at the corresponding common slope. Optionally
reverse the second endpoint. A turn of \(2m\)
changes the bit by the endpoint parity, so
choose the shortest signed distance among all
four alternatives modulo \(2m\). If \(B\) is
the lesser adjusted endpoint and \(l\) the
distance, the change is
\[
        l+\sum_{i=0}^{l-1}
              \left\lfloor\frac{-t(B+1-m+i)}{2m}\right\rfloor
              \pmod2,                                       \tag{6}
\]
using the inverse of the chosen slope. At a unit
increase of the endpoint exactly one index
modulo \(4m\) crosses, and it contributes precisely
when it lies in the first half. This proves (6)
for both orientations. The simple version uses
the forward distance modulo \(4m\) without
choosing among the alternatives.

## How far shortening can go at physical precision

Let \(l_r\) be the length after the best of the
four choices, over the \(m/2\) pairs. At both
physical depths,
\[
             \sum_r l_r>(1/32-2^{-20})m^2 .                   \tag{7}
\]
The count of Euclidean levels admits a much
stronger relative comparison below. No model
of independent endpoint positions is needed.

### Four individual distance bounds

Use distance **modulo \(m\)** as a lower bound
for the distance modulo \(2m\). For the first
orientation use \(r=1,\ldots,m/2,\ f=g,\ o=0\).
For the exchanged one use \(r=0,\ldots,m/2-1,\ f=G,\ o=1\).
This reindexing works because the two low
ordinates differ by \(m/2\bmod m\), and the
lower representatives cover each pair once.
If \(y_0=g(x)\bmod m,\ 1\le x\le m\), then
\(G(y_0)=x-mt b\bmod m^2\).
Thus the exchanged intercept \(-tb\bmod m\)
is \(\lfloor(G(y_0)-1)/m\rfloor\bmod m\),
including \(x=m\). Swapping which sibling
comes first can only negate a direct distance.
The reversal uses a symmetric sum of the two
intercepts.

Set \(D=f'(r),\ b=\lfloor(f(r)-o)/m\rfloor\),
and use \(c\) for the corresponding quotient
at \(r+m/2\). If \(w=((f(r)-o)\bmod m)/m\),
Taylor expansion gives
\[
       c-b=(D-1)/2+m/2+\lfloor 2w\rfloor\bmod m.              \tag{8}
\]
Both second-order coefficients are two modulo
four. The derivative valuation shows that
\((D-1)/2\) runs over the even residues modulo
\(m\) exactly once. Thus the fraction of direct
distances at most \(tm\) is at most \(2t+4/m\).

For the reversal, the circular variable
\((D-1-b-c)/m\) differs modulo one by less
than \(1/m\) from
\[
        \theta(r)=\frac{D-1}{2m}-\frac12
                                  -\frac{2(f(r)-o)}{m^2}.     \tag{9}
\]
Indeed the difference is \(\{2w\}/m\).
Evaluate dyadic residues to sufficient precision
before dividing by powers of two in this formula.

### Cancellation in the smooth phase

Put \(a=\lceil2d/3\rceil,\ N=2^{d-a-1}\).
Write \(r=u+2^a i\), using the first \(2^a\)
arguments as \(u\) and \(0\le i<N\). Up to an
arbitrary constant and linear term, (9) modulo
one is exactly
\[
                -C(u)i^2/N^2,\qquad C(u)=f''(u)/4 .
\]
Indeed \(2a\ge d+1\) removes the quadratic
remainder of \(D/(2m)\), and \(3a\ge2d\)
removes the cubic remainder of \(2f/m^2\).
The range of \(u\) is a multiple of \(N^2\)
in length. Since \(f\) permutes residues and
inverse cubing permutes the odd units, \(C(u)\)
is uniform on one class modulo 16 for \(g\)
or modulo four for \(G\), reduced modulo \(N^2\).

For each \(1\le n\le2^{96}\) let \(S_n\) be
the normalized exponential sum of \(n\theta\)
over \(r\). Cauchy's inequality on \(u\), then
squaring the inner sum over \(i\), gives
\[
             |S_n|^2\le\frac{1+32(1+\log N^2)}{N}.             \tag{10}
\]
For lag \(1\le l<N\) the varying term of the
difference is \(-2nlC(u)i/N^2\). Its denominator
after removing powers of two is
\(Q=N^2/2^{\nu_2(2nl)}>16\).
The residue is nonzero and has density at most
\(16/Q\) on the full grid. The geometric sum at
residue \(z\ne0\) is bounded by
\(Q/(2\min(z,Q-z))\). Its mean absolute value
is at most \(16(1+\log N^2)\). Summing the two
signs of all lags and the diagonal proves (10)
regardless of the linear term.

For a finite discrepancy bound use a Fejér kernel
of order \(K=2^{96}\), normalized to integral
one. Its mass outside distance \(\delta=2^{-44}\)
is at most \(1/(2K\delta)=2^{-53}\) by
\(|\sin\pi x|\ge2\|x\|\). Enlarge the interval
of radius \(t\) by \(1/m+\delta\) and convolve.
On the original event the convolution is at
least \(1-2^{-53}\). The mean of this convolution
is bounded above by
\[
      2t+2/m+2\delta+2K\sqrt{(1+32(1+\log N^2))/N}.
\]
At both physical depths \(\log_2 N>432\) and
the numerator in (10) is less than \(2^{32}\).
After division by \(1-2^{-53}\) the bound is
at most \(2t+2^{-42}\) for \(0\le t\le1/2\).
The same bound covers the two direct distances.

Use a union bound on the four choices. Then
\(\Pr(l_r/m\le t)\le8t+4\cdot2^{-42}\) for a
uniform pair. Integrating the complementary
bound from zero to \(1/8\) proves (7).
This probability refers to the empirical
distribution over the entire prescribed panel.

### Early termination saves fewer than twenty levels on average

Let \(n=2m=2^w\). For a unit slope \(s\bmod n\),
let \(L(s)\) count the ordinary Euclidean steps
starting at \(n,s\bmod n\), **plus** the possible
last floor iteration with modulus one. Each
iteration of [the floor routine](pell.py)
performs three divisions. The complete lengths
satisfy
\[
       |L(s)-L(-s)|\le1,\qquad |L(s)-L(s^{-1})|\le2 .
\]
Complementing the continued fraction changes
its initial quotient and inserts or removes a
leading one. More explicitly, for a fraction
\([0;a_1,a_2,\ldots]\) with \(a_1>1\) its
complement starts \([0;1,a_1-1,a_2,\ldots]\).
Merge a final one if necessary. Reversing
the quotient sequence preserves the denominator
and gives numerator \(\pm s^{-1}\bmod n\)
by the determinant of the convergent matrix.
The possible terminal one and complement cost
at most two levels together.

For the floor sum of length \(l_r\), write
\(n_i\) for the successive Euclidean moduli,
\(l_i\) for its remaining counts. Then
\[
      |l_{i+1}-(n_{i+1}/n_i)l_i|<1,\qquad
      |l_i-n_i l_r/n|<4 .
\]
The first inequality follows directly from the
reduced intercept. In the accumulated error,
two successive modulus ratios have product
less than \(1/2\). If \(l_r>0\) and the count
first vanishes at a positive modulus, that
modulus is below \(4n/l_r\).
Put \(b_r=\lceil\log_2(m/\max(1,l_r))\rceil\).
The remaining modulus is below \(2^{b_r+3}\),
so at most \(2b_r+6\) iterations can be lost,
including the possible last step. This also
covers a zero initial count.

The preceding probability estimate, summed at
\(t=2^{-i}\) for \(0\le i<d\), gives
\[
       \mathbb E b_r\le4+\sum_{i\ge4}8\cdot2^{-i}
                              +4d\cdot2^{-42}
                         =5+4d\cdot2^{-42}.
\]
Before transposition the slopes of (6) are the
negatives of inverse slopes, covering all units
three modulo four once. After transposition
the selected slope is its inverse modulo \(n\).
Thus the shortened procedure loses fewer than
18.001 levels on average from the complete
negative-inverse census. The [earlier reader](prime_norm_half_lottery_sines.md)
uses slopes one modulo four once each. Negation
costs at most one additional level. Its actual
lengths are bounded by its complete lengths,
so the reduction averages below 19.001 levels.

For completeness, a direct lower bound on
the full census is
\(\mathbb E(L-1)\ge(3w-2)/16\).
For successive positive remainders \(n_i,r_i\)
write \(r_i=k_i s\bmod n\) with signed integer
coefficients, starting at 1 after a preceding
zero coefficient. The determinant and alternating
signs give \(n_i|k_i|+r_i|k_{i-1}|=n\).
Absolute coefficients increase strictly except
possibly at the initial quotient one. Thus for
a threshold \(x>2\), a ratio \(n_i/r_i\ge x\)
requires \(r_i\le n/(x|k_i|)\), with at most
one occurrence per \(|k_i|\) per input.
At most \(2B\) residues of \(s\) give nonzero
centered distance of \(k_i s\bmod n\) at most
\(B\), by counting multiples of the common
divisor and their preimages. Negation splits
the odd solutions equally between the two
classes modulo four. The mean number of such
ratios is at most \(4(1+\log n)/x\).
The log ratios telescope to \(w\) in base two.
Integrating the excess above 16 contributes at
most \(4(1+\log n)/(16\log2)\), proving the bound.

In particular the shortened mean length exceeds
\((3w-2)/16-18.001\). At \(w=55{,}365{,}499\)
and \(83{,}048{,}008\), 19.001 divided by even
this smaller denominator is below \(2\cdot10^{-6}\).
The bound concerns these ordinary Euclidean
loops. It leaves the cost of preparing slopes
and the bit complexity of each division separate.

## Reproduction and measurements

Run [the replay](prime_norm_half_lottery_sections.py)
on one low-priority Apple M4 CPU thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_sections.py
~~~

* Direct permutation, four-parent substitution and
  the reflected words agreed on 29,123 local bits,
  669,920 high lifts and 21,336 one-floor tests.
  There were 2,004 distinct-direction checks summed
  over levels and panels. At \(j=16\) the successive
  weights were 4,101, 2,715, 1,643, 483, 139, 29,
  7, 3 and 1. Keeping only the first two parent
  roots failed on 1,940 local bits. At \(j=4\)
  the terminal input has four parents
  \((0,0),(1,1),(2,2),(3,3)\) with weights 0110.
  Keeping just one high lift per word failed
  on 4,228 local bits.
* Every smaller graph was one product cycle
  with two minus loops and no plus loop, across
  43,688 vertices. Of 4,101 actual hits at
  \(j=16\), 458 had both neighbors and 1,765
  were isolated. At \(j=22\), 1,074 central
  hits gave 196, 42 and 9 examples in the
  exterior classes at lengths one, two and
  three. All 9, 81 and 729 residue pairs were
  checked by integer substitution on both paths.
  This larger control followed the empty
  depth-three sample at \(j=18\).
* The terminal comparisons used 21,760
  slope-intercept inputs and 2,044 actual pairs,
  4,088 transposed roots, 4,088 smoothed phases
  and 10,240 quadratic coefficients. All 16,380
  odd slopes through modulus 16,384 passed the
  length tests. Of the shortened pairs 1,841
  stopped before the complete bound. In the
  first diagnostic I counted only the ordinary
  Euclidean quotients. A remaining nonempty
  interval at modulus one triggered an extra
  floor iteration. The complete length in the
  proof and replay includes that iteration.

The three columns in each group compare the
[earlier paired reader](prime_norm_half_lottery_sines.md),
the rotated reader with forward intervals and
the rotated reader with the four choices in (5).

| \(j\) | Bit | Old length | Forward | Short | Old divisions | Forward | Short |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 59 | 53 | 7 | 33 | 39 | 33 |
| 10 | 0 | 181 | 233 | 23 | 81 | 93 | 63 |
| 12 | 1 | 871 | 903 | 119 | 210 | 219 | 132 |
| 14 | 0 | 4,305 | 4,109 | 439 | 501 | 498 | 363 |
| 16 | 1 | 16,799 | 16,999 | 1,707 | 1,083 | 1,098 | 711 |
| 18 | 1 | 61,243 | 66,785 | 6,597 | 2,451 | 2,457 | 1,782 |
| 20 | 0 | 245,369 | 267,509 | 25,523 | 5,295 | 5,382 | 3,915 |
| 22 | 1 | 1,072,375 | 1,067,633 | 101,531 | 11,595 | 11,526 | 8,745 |
| 24 | 0 | 4,299,271 | 4,113,597 | 431,813 | 24,792 | 24,792 | 19,497 |

The final three-repeat medians including inputs
and all corrections at \(j=24\) were **10.835,
4.022 and 5.044 ms** in that order. The two
previous completed timing comparisons gave
13.434, 6.359, 6.776 and 15.134, 6.551, 7.436 ms.
The forward reader was fastest in all three.
The old code lifts each prefix and stores the
prefix list. The new readers stream one rotated
point per pair. The division columns count only
the instrumented Euclidean loops, with three
divmod operations per visited level and a skip
at an initially empty interval. The timed
floor routine makes one pass on such an input.
Both conventions satisfy the bound above.
Preparing the old input
uses \(m\) root lifts and both the slope and
its inverse per row. For the new input charge
one initial lift, \(m/2-1\) rotations, \(m/2\)
product inversions and the sibling arithmetic,
including the modular products and endpoint
reductions. Both new versions are implemented
in `terminal_bit`. Use `shorten=False` for the
simpler forward version. Small timings give
no measured physical throughput.

Six timed runs including development used
**12.87 M4 CPU seconds**, 15.44 summed wall
seconds and 72,138,752 bytes peak RSS. The
final replay used 2.55 CPU and 2.74 wall seconds.
Separate in-memory controls were untimed. Two
prime-researchers supplied independent derivations
of the section and direction arguments, the
reflection paths and the distance estimates.
No GPU, cloud, large labels or prime ranking
were used.

## Discovery calculation

The new calculation still needs \(m/2=2^{55365497}\)
or \(2^{83048006}\) pairs for one bit. Even at
\(10^{18}\) pairs per second it fails both budgets.
An absolute bit alone also leaves the other
calibrations and actual final labels to acquire.
There is no measured enrichment.

Keep two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 positions with possible overlap,
zero prior exclusions and the conditions at two
and three. Charge the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md)
including prime generation, reductions, 2,048
starts per prime and all strikes. Under Dirichlet
GRH the supply per slope and position exceeds
\(2^{221461753}\) or \(2^{166096735}\) proof-eligible
prime starts.

Use [the same cost model](prime_norm_half_lottery_strands.md)
for 110,730,897 or 83,048,388 input bytes,
10,800 seconds setup, four .001-second actions
per position, a 4,194,176-byte bitmap, selection,
output and 75 reserve days. Deterministic proof
and independent signed replay each cost
553,654,609 or 498,289,591 squares plus
996,578,221 or 830,483,167 linear steps at
.0066899224 and 0–.001 T4 seconds respectively.
The conditional .52667404 and .52470821 floors
need exact acquisition in 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds including
screening, calibrations, final labels, retries
and handoff.

The [direct model](prime_near_precision.md)
gives **139,017–159,354 years for 50%** on
one M4 thread and one T4 at pilot prices with
independent final survivors, proof and replay.
The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 award requires a
distinct prime of at least 100 million decimal
digits, earliest verifiable UTC proof,
reproducible deterministic verification, public
methods and code, hardware and timing records,
unrestricted redistribution, independent
checking and publication after EFF-approved
refereed review. No qualifying discovery.

## Next decisive experiment

The reflection product is a cyclic permutation.
Try choosing the successive reflections in its
orbit coordinates so the \(2^k\) words form a
single interval or a product of binary differences.
Test whether the real cut and all high lifts then
telescope by a discrete primitive available at
the two endpoints. Include the price of the
primitive and the constant around the full
cycle. A formula requiring the same number of
occupied ranks or Euclidean pairs fails the test.
Check transfer to the remaining calibration
outputs before using any gain in the packet model.
