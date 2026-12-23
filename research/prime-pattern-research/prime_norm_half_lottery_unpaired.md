# Pairing distinct points of the prescribed quarter square

## Protocol · 2026-12-20

The [moving-boundary calculation](prime_norm_half_lottery_boundary.md)
leaves one absolute parity even after all common shifts.
Test whether rational affine changes of both coordinates
can pair the points from different slopes. Use the
[quarter-square formula](prime_norm_half_lottery_corners.md)
for the actual prescribed bit. Write
\[
 j=h+1,\quad q=2^j,\quad L=q/4,\quad
 F(v,t)=18v^2-3v+24t^2+9t+1.
\]
Count integer points with \(-L\le v<0,\ 0\le t<L\)
and \(F(v,t)=0\bmod q\). Their parity is \(A_2(T_h)\).
Allow exact rational affine changes of the representatives
with the output required to be another integer point.
Permit arbitrary choices of the map by point, and
the whole map collection free of construction cost.
Keep modular reduction of a rational image separate
from its ordinary equality with an integer point.

1. Eliminate \(v\) on the conic. Bound the exceptional
   roots for a nonzero polynomial of degree at most
   four by its integer height. Include singular maps,
   zero slopes, equivalence up to scale, identical
   pairs and the possibility of varying the map for
   every point. Aim for an exponential upper bound on
   the fraction covered by all nonidentical polynomial
   substitutions of small affine height.
2. Classify the maps preserving the quadratic exactly.
   With \(X=24v-2,\ Y=16t+3\) the positive norm
   \(W=X^2+3Y^2=32F-1\) is fixed. Test the necessity
   of a split prime of the reduced denominator dividing
   \(W\). Count the points avoiding all such primes
   using finite inclusion-exclusion with explicit
   error at each prescribed depth. Seek more than
   \(2^{j-70}\) unpaired points for all rational affine
   changes of height through \(2^{\lfloor j/1024\rfloor}\).
   A failure of this approach would leave the shortcut
   open. A loss of points to odd-prime divisibility
   must be measured on the actual dyadic graph.
3. On complete grids at \(j=4,6,\ldots,16\) construct
   the graphs by elementary polynomial permutation.
   Compare the quarter counts with the earlier conic
   lift. Test residue frequencies through odd modulus
   31 against the completion calculation. Test exact
   rational isometries on the integer points, signed
   slopes, both determinant signs, the first admissible
   denominator and the known modular rotation as a
   negative control for integral equality. Enumerate
   small integer affine maps at a low depth. Test
   the eliminant, degeneracies and its root bound
   directly. Reject any proposed guarantee on one
   disagreement. Check physical constants by integer
   inequalities. Avoid large arrays at the physical
   depths. Use a single low-priority M4 CPU thread,
   no large candidate, GPU or cloud computation.

### Before adding maps of arbitrary isometric height

For a split prime in a larger denominator, the
integrality condition puts \(v\) on one line
modulo that prime for each \(t\). Test a uniform
estimate for one such line, valid for arbitrarily
large odd moduli, by Fourier completion with
shifted real frequencies. If it holds, try
allowing another \(2^{\lfloor j/1024\rfloor-80}\)
directed exact isometries of unlimited height.
Include preimages when counting both ends of
a pairing. Check all line slopes and intercepts
for odd moduli through 31 and individual Fourier
bounds at small precision. The full dyadic rotation
with free modular wraps remains a separate test.

### After the first small grids

The real pair restriction has an exact unconstrained
control. Collect the points by the ordinary integer
value of \(F\), pairing as many as possible inside
each class. Check explicitly that any two distinct
members of a class can be connected by a rational
rotation, and compare the minimum unmatched count
to the result with the original denominator cutoff.
Record the first denominator that actually moves
an integer point inside the square. Keep any claim
about this unrestricted control on the measured
panels unless proved separately.

## Result

At either physical depth let \(k=\lfloor j/1024\rfloor\)
and \(B=2^k\). Give the pairing algorithm all of
the following moves at zero cost.

* Every rational affine map in \(v,t\) with six
  signed numerators and one common positive
  denominator bounded in magnitude by \(B\).
* Every exact rational isometry of the centered
  norm with reduced norm-coordinate denominator
  at most \(B\).
* An additional \(2^{k-80}\) exact rational
  isometries of any height, chosen after seeing
  the points.

Even with a different choice at each point,
**more than \(2^{j-65}\) points** have no edge
to any other point of the prescribed square.
Both ends of an edge are charged. The proof
uses ordinary integral images. Division by
an odd denominator in the dyadic residue ring
opens additional edges, exhibited below.

This bound rules out paying for the unpaired
points individually in this scheme. The parity
of all the points is still just one bit. A
separate identity could sum many remaining
points together.

## Removing maps that fail to preserve the conic

Write a move as \((U/D,V/D)\), with \(U,V\)
affine integral forms of height at most \(B\)
and \(1\le D\le B\). Put
\[
 Q=D^2 F(U/D,V/D),\quad c(t)=24t^2+9t+1,\quad
 18Q-[v^2]Q\cdot F=P(t)v+R(t).
\]
Here the bracket extracts the coefficient of
\(v^2\). The degrees of \(P,R\) are at most one
and two. On every valid edge both \(F,Q\) vanish
modulo \(q\), even if \(D\) is even. Consequently
\[
        E(t)=18R^2+3RP+c(t)P^2=0\bmod q.                       \tag{1}
\]
This step uses multiplication alone. In the
coefficient absolute-sum norm,
\[
 \|P\|\le[18(2\cdot42\cdot2+12)+3\cdot42] B^2,\qquad
 \|R\|\le[18(42\cdot4+24+1)+42\cdot34] B^2 .
\]
Both are below \(8192 B^2\), so \(\|E\|<2^{32} B^4\).

If \(E\ne0\) its degree is at most four. A nonzero
constant here has no roots modulo \(q\).
For positive degree \(l\), factor over an algebraic
closure of the dyadic field. If the leading
coefficient has valuation \(w\), each integral
solution lies within valuation distance at least
\((j-w)/l\) of one of the roots, meaning that
the valuation of the difference reaches that
threshold. For each root all such integers are
in a single class modulo \(2^{\lceil(j-w)/l\rceil}\)
by the ultrametric inequality. Put
\[
                 u=\lceil(j-4k-32)/4\rceil.
\]
Each map can touch at most \(4q/2^u\) sources
because each \(t\bmod q\) has a unique \(v\).
There are at most \(B(2B+1)^6<2^{7k+10}\)
descriptions. Even counting both ends, the total
fraction of \(q\) is below \(2^{7k+13-u}\).

If \(E=0\) identically then \(P=R=0\). Indeed
\(F\) is strictly positive on the real plane by
\(32F=W+1\). A nonzero \(P\) would give a real
root \(v=-R/P\) for all but at most one real
\(t\). Thus \(F(U/D,V/D)\) is a scalar multiple
of \(F\). The scalar must be positive, so quadratic
parts force the linear map to be invertible.
The minimum value of \(F\) on the plane is
\(1/32\), forcing scalar one and preservation
of the center. This includes all degeneracies
in the preceding alternatives.

## Exact isometries and split primes

In \(X,Y\) coordinates the remaining maps have
the form
\[
 (X',Y')=\frac1d(aX-3\epsilon bY,\ bX+\epsilon aY),
 \quad a^2+3b^2=d^2,\quad (a,b,d)=1,\quad \epsilon=\pm1.      \tag{2}
\]
The first column has norm one and the second
is one of its two perpendiculars of norm three.
An even \(d\) forces \(a,b\) odd by reduction
modulo four. Then \(X\) even and \(Y\) odd
make the first numerator odd. A multiple of
three in \(d\) would force three in both
numerators of the multiplier by its norm.
Every odd prime \(p\mid d\) is therefore split,
\(p=1\bmod3\), since \(-3\) is a nonzero square
there. Both \(a,b\) are units modulo \(d\) at
these primes.

For \(d=1\) only independent sign changes are
possible. The conditions \(X=-2\bmod24\) and
\(Y=3\bmod16\) allow only the identity. For
\(d>1\) an integral image requires
\[
            aX=3\epsilon bY\bmod p,\qquad p\mid W .           \tag{3}
\]
Square the first equality and use \(a^2=-3b^2\)
modulo \(p\). The same argument works modulo
\(d\) when it is odd. For a map originating in the
height-\(B\) family, the coordinate change between
\(v,t\) and \(X,Y\) only introduces factors of
two and three in denominators. Thus for every
usable isometry from that family \(d\mid D\).
The case \(d=7\) actually moves integer points.

## Uniform counts in the quarter square

Let \(\mathcal S\) denote the prescribed points.
For every odd positive integer \(r\) the number
in one residue pair modulo \(r\) differs from
\(q/(16r^2)\) by at most
\[
                    \Delta=2^{14}(j+1)^2\sqrt q .             \tag{4}
\]
For a line \(v=\lambda t+c\bmod r\) the same
error applies to \(q/(16r)\), uniformly in \(r\),
including \(r>q\). The prime-researcher supplied
the line extension. The uniformity matters for
the last family of moves.

Here are the details. Use \(v=f(t)\bmod q\) as
in the [previous calculation](prime_norm_half_lottery_boundary.md).
Both coordinates permute the full residues. Write
\(e_N(x)=\exp(2\pi i x/N)\). For nonzero frequencies
\(a,b\bmod q\) and \(s=\min(\nu_2 a,\nu_2 b)\),
\[
 \left|\sum_{t\bmod q} e_q(af(t)+bt)\right|
                              \le8\sqrt{q\,2^s}.               \tag{5}
\]
Remove \(2^s\), leaving modulus \(2^l,\ l=j-s\).
Split the argument into low \(\lceil l/2\rceil\)
and high \(\lfloor l/2\rfloor\) bits. Taylor
expansion is linear in the high part. Its sum
vanishes unless the derivative of the primitive
phase vanishes modulo \(2^{\lfloor l/2\rfloor}\).
For \(l\ge2\) the coefficient of \(f\) must
then be odd. Derivative differences have valuation
exactly two plus the input-gap valuation, by
the denominator change in the implicit slope.
Thus at most four low classes modulo
\(2^{\lfloor l/2\rfloor}\) qualify. This proves
(5), allowing for odd \(l\) and the trivial
case \(l=1\). A frequency pair with exactly
one zero has sum zero by permutation.

Impose the residue condition by averaging
characters. For a pair use independent phases
\(\alpha=i/r,\ \beta=k'/r\). For a line take
\(\alpha=i/r,\ \beta=-\lambda i/r\).
Complete the interval functions multiplied by
these phases modulo \(q\) on their specified
integer representatives. For one coordinate
the normalized Fourier magnitude at \(a\) is
at most
\[
       \frac{2}{1+\operatorname{dist}(q\alpha-a,q\mathbb Z)}
\]
by the geometric sum. The zero-zero contribution
is the number in the ordinary square satisfying
the congruences divided by \(q\). Counting by
rows gives the stated main term to within two.

At each level \(s\), sum the second-coordinate
magnitudes over \(2^s\mid b\). A nearest point
and the two harmonic tails on the circle give
at most \(8(j+1)\) for every phase. In the first
coordinate sum over \(2^s\mid a,\ a\ne0\), then
average over \(i\). As \(i,a\) vary, \(qi-ra\)
runs without repetition through a subset of the
nonzero multiples of \(2^s\bmod qr\). Thus this
average is at most
\[
 \frac4r\sum_{u=1}^{\lfloor qr/2^{s+1}\rfloor}
       \frac{1}{1+2^su/r}
 \le \frac{4}{2^s}\log(1+q/2)\le\frac{4(j+1)}{2^s}.
\]
Multiplication, (5) and \(\sum_{s\ge0}2^{-s/2}<4\)
give (4) with room for the integer interval errors.

## Counting points protected simultaneously

For split \(p\le B\), the condition \(p\mid W\)
is the union of two lines through the centered
origin in the residue plane. Since \(p\ge7\)
the coordinate scales are units. Exactly \(2p-1\)
pairs are removed, of density \(g(p)=2/p-1/p^2\).
For a squarefree product \(r\) of such primes the
Chinese remainder theorem gives density
\(g(r)=\prod_{p\mid r}g(p)\) and at most
\(2^{\omega(r)}r\) residue pairs.

Use lower inclusion-exclusion through 191 factors.
The main density is within
\((\sum g(p))^{192}/192!\) of the full product
by the next Bonferroni bound, applied to independent
events of the given probabilities. For
\(\sigma=1+1/(8\log B)\), Euler's product and the
integral bound for the zeta series give
\[
 \sum_{p\le B}\frac1p
 \le e^{1/8}\log\zeta(\sigma)
 \le e^{1/8}\log(1+8\log B)<16
\]
at both values of \(k\). In fact \(e^{1/8}<8/7\)
and the logarithm is below 14. Thus the omitted
main density is below \(32^{192}/192!<2^{-192}\).
The full product over the split primes is
\[
 \prod(1-1/p)^2\ge
       \exp\left(-\tfrac52\sum_{p\le B}1/p\right)
                          >e^{-40}>2^{-60}.
\]
Here the log inequality is used only at \(p\ge7\).
All inclusion-exclusion moduli are at most
\(B^{191}\). Counting their residue pairs even
with the crude bound \(2^{191}B^{191}\) per
modulus costs at most \(2^{191+382k}\Delta\)
in the error term. No list of those primes,
moduli or points is generated at either depth.

Consequently the number with none of the forbidden
prime divisors is at least
\[
        \frac q{16}(2^{-60}-2^{-192})
                       -2^{191+382k}\Delta .                 \tag{6}
\]
They admit no nonidentity isometry from (2)
with \(d\le B\). This holds for both ends since
\(W\) is fixed.

For each additional isometry capable of moving
a surviving point, choose a prime \(p>B\) dividing
its denominator. By (3) its source is on one
line modulo \(p\) because \(24a\) is a unit.
The inverse gives the same estimate for destinations.
The entire extra list therefore costs at most
\[
                2^{k-79}\big(q/(16B)+\Delta\big).             \tag{7}
\]
Subtract this and the nonisometric bound following
(1) from (6). Since \(j+1<2^{28}\), the error
\(\Delta\) is below \(2^{70+j/2}\). The following
are lower exponents of the savings against \(q\)
for the three error terms indicated. The line
column includes the doubling for both ends.

| \(j\) | \(k\) | Nonisometric | Inclusion-exclusion | Line errors |
|---:|---:|---:|---:|---:|
| 110,730,998 | 108,135 | 26,817,649 | 14,057,668 | 55,257,373 |
| 166,096,016 | 162,203 | 40,226,359 | 21,086,201 | 82,885,814 |

Each error is below \(q/2^{90}\). The main term
in (7) is \(q/2^{83}\), proving the stated
\(q/2^{65}\) lower bound.

## The unrestricted real control

If the number and sizes of exact rational
isometries are both unrestricted, the optimum
number of unmatched points is the number of
ordinary levels \(F(v,t)\) of odd multiplicity.
Necessity follows from norm preservation. For
sufficiency, given two points \((X,Y),(U,V)\)
of the same norm, take
\[
 d=X^2+3Y^2,\quad a=UX+3VY,\quad b=VX-UY
\]
in (2) with positive sign and reduce the triple.
The rotation joins the points. Pair arbitrarily
inside each level. This control charges the
knowledge of every point and level. The argument
proving (6) allows only the stated number of
additional maps of unlimited height.

## Follow-up protocol for modular images

The real-image restriction leaves modular
division open. Use the [denominator-seven
involution](prime_norm_half_lottery_sharing.md)
on the quarter square with \(x=-v,\ y=t\).
Its fixed linear coordinate is \(s=x+y\).
Test whether halving the working modulus on
each diagonal brings **every** collision into
this one involution. Aim to compute the full
parity using one quadratic lift per admissible
diagonal, at most \(q/8\) lifts. Compare the
true integer pairs, full-modulus images,
half-modulus images and unrestricted equal-level
pairs on the same points. Check each projected
root and all multiplicities directly. Seek a
formula for the fraction of points removed by
the half-modulus involution, with a proof at
the prescribed depths. Count all necessary
diagonal visits, even at empty intersections.
A constant saving alone fails the annual test.

## Half the modulus pairs every repeated diagonal

In the coordinates \(x=-v,\ y=t\), take
\(1\le x\le L,\ 0\le y<L,\ s=x+y\).
The [earlier reflection](prime_norm_half_lottery_sharing.md)
is
\[
                  x'=(8s+1)/7-x,\qquad y'=s-x'.             \tag{8}
\]
It preserves the conic and the exact diagonal.
Once \(s\) is fixed, division in (8) can be
performed **modulo \(2L=q/2\)**. Two coordinates
in the required interval at this modulus still
give the correct congruence modulo \(q\).
Every possible distinct pair at fixed \(s\) is
obtained.

Indeed the equation at fixed \(s\) is
\[
  F(-x,s-x)=42x^2-(48s+6)x+24s^2+9s+1.
\]
The difference between two such values is
\(6(x'-x)(7(x+x')-8s-1)\). If the two arguments
have the same parity, the last factor is odd,
so equality modulo \(q\) forces equality modulo
\(2L\), hence equality in the interval. If their
parities differ, precisely (8) modulo \(2L\)
is required. Its numerator is odd, so this
involution has no fixed point.

The equation modulo four forces \(s=3\bmod4\).
Set \(s=4r-1,\ 1\le r\le L/2\) and \(x=2z\) for
the even lift. Divide by four to obtain
\[
         42z^2+(21-96r)z+96r^2-39r+4=0\bmod L .               \tag{9}
\]
The divided differences in either variable are
odd. Solve one quadratic per admissible diagonal
at precision \(L\). The second root is given by
(8) modulo \(2L\). Keep the XOR of membership
of the two roots in
\[
            I_s=[\max(1,s-L+1),\min(L,s)] .
\]
This is equivalently membership of the even root
in the symmetric difference of \(I_s\) and its
reflected image. There are exactly \(q/8\)
diagonal visits in this implementation. The two
roots can both miss the interval.

### Physical fractions of points canceled

Consider the same reflection with ordinary
division, division modulo \(q\), and division
modulo \(q/2\). The fractions of **points**
paired among the original quarter-square hits
differ from
\[
                    \frac3{28},\quad\frac16,\quad\frac13      \tag{10}
\]
by less than \(2^{16-\lfloor j/8\rfloor}\) at
either physical input. These fractions count
both points of a pair. They measure a cancellation
in one calibration bit.

To see this, write the partner numerator as
\(8s+1+aL\), and require divisibility by seven.
Use respectively the offsets \(a=0,\ a\in4\mathbb Z\)
or \(a\in2\mathbb Z\). The condition on \(s\bmod7\)
is a single line. Since both point sums lie
between 1 and \(2L-1\), equality of their
residues modulo \(2L\) or \(4L\) means equality
of the ordinary sums as well. Distinct accepted
offsets cannot give two different partners.

In the limiting unit square let \(u=s/L\) and
\(\ell(u)=\min(u,2-u)\). At fixed \(u\) the
available \(x/L\) interval has length \(\ell(u)\)
and center \(u/2\). Its overlap length with
its reflection is
\[
              \left(\ell(u)-|u+a|/7\right)_+ .
\]
The constant 1 in the numerator and endpoint
rounding are accounted for below. For even
\(a\) the absolute value has constant slope on
\(0<u<2\). The positive triangle has peak
\((7-|1+a|)_+/7\) at \(u=1\) and side slopes
of magnitudes \(6/7,8/7\). Its area, with the
\(1/7\) line density included, is
\[
                        \frac{(7-|1+a|)_+^2}{336}.
\]
For ordinary division the numerator is 36.
For the full modulus the numerators are
16, 36 and 4. At half modulus they are
4, 16, 36, 36, 16 and 4. Summing gives (10).

For an explicit error, split each side into
\(P=2^{\lfloor j/8\rfloor}\) equal bins. The
completion bound (4) works for arbitrary
subrectangles with the corresponding area
main term. For each offset the four straight
boundaries for the two new coordinates meet
at most \(100P\) boxes even allowing a one-cell
margin on either side for the finite intercept
and integer endpoints. Indeed each line meets
at most \(3P\) boxes by grid crossings before
enlargement, and one may also count by slabs
along its longer projection, with at most
five boxes per slab including the margin.
The displacement in scaled coordinates is
less than \(2/L\), below the bin width.
Use the unrestricted box estimate on boundary
boxes. Only \(|a|\le8\) is possible, so at most
nine even offsets occur. In units \(q/16\)
the error per offset is at most
\(200/P+32P^2\Delta/q\). The denominator of the
fraction in the same units differs from one by
at most \(16\Delta/q\). At the two physical
depths \(P^2\Delta/q<2^{-12}/P\), giving the
claimed bound including the division.

## Reproduction and measurements

Run [the control](prime_norm_half_lottery_unpaired.py)
on one low-priority Apple M4 CPU thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_unpaired.py
~~~

The graph was constructed by direct permutation.
The quarter input was compared term by term with
a Newton lift. For \(j\ge6\) the aggregate was
also compared to the preceding six-moment
procedure. The diagonal replay checked every
multiplicity, including empty diagonals, on
10,922 inputs. The three columns for (8) count
points with an internal partner. The last column
uses unrestricted ordinary equal-norm pairing.

| \(j\) | Points | Ordinary (8) | Modulo \(q\) | Modulo \(q/2\) | Unmatched by equal norm |
|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 0 | 0 | 0 | 2 |
| 6 | 4 | 0 | 0 | 0 | 4 |
| 8 | 13 | 0 | 0 | 4 | 13 |
| 10 | 56 | 6 | 8 | 14 | 46 |
| 12 | 267 | 34 | 46 | 98 | 209 |
| 14 | 1,042 | 124 | 182 | 372 | 802 |
| 16 | 4,101 | 480 | 726 | 1,386 | 3,083 |

* All 1,458 affine descriptions with six numerators
  in \(\{-1,0,1\}\) and denominator one or two
  were tested at \(j=8\). The identity alone had
  zero eliminant. There were 2,696 scaled congruence
  hits in the remaining cases. All satisfied (1),
  with 54 nontrivial degree and valuation bounds.
* The 275 nonidentity transformations (2) through
  denominator 127 gave 1,508,375 point-map checks,
  2,800 integral images and 760 internal directed
  moves between distinct points. The denominators
  used internally were 7, 31, 79, 103 and 127.
  At \(j=16\), 564 distinct points had an edge in
  this list. The unrestricted equal-level control
  verified 663 rotations over all panels.
* The different [denominator-49 rotation](prime_norm_half_lottery_lifts.md)
  gave 315 internal images by modular division
  where the ordinary image was nonintegral.
  It supplies a negative control for applying
  (3) to arbitrary modular moves.
* There were 76,384 residue-pair and line counts
  through odd modulus 31. The largest absolute
  line count error was below 59. A separate
  floating-point FFT control at \(j=4,6,8,10\)
  gave maximum primitive ratio \(2\) to \(\sqrt q\)
  within \(2\cdot10^{-15}\). The proof uses the
  integer character-sum argument. Physical
  margins were checked with integer inequalities.
  A second prime-researcher checked the eliminant,
  completion, inclusion-exclusion and numerical
  bounds independently.
* Four timed runs used **7.51 CPU seconds**,
  9.53 summed wall seconds and 63,569,920 bytes
  peak RSS. The final run used 1.81 CPU seconds
  and 2.10 wall seconds. No GPU, cloud, production
  candidate or prime labels. The physical bounds
  are proofs at the stated moduli, with no
  extrapolation from the small frequencies.

## Acquisition and discovery

Even the \(q/8=2^{h-2}\) diagonal visits cost
more than the [paired Euclidean calculation](prime_norm_half_lottery_boundary.md)
with \(2^{55365497}\) or \(2^{83048006}\) pairs.
Charge a lift of (9), a reflected coordinate and
two interval tests per diagonal. The cancellation
in (10) alone gives no speed multiplier against
that baseline. There is no measured prime enrichment.

Keep two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 positions, allowing overlap,
zero prior exclusions, conditions at two and
three and the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md).
Charge prime generation, reductions, 2,048 starts
per prime and all strikes. Under Dirichlet GRH
the two lower supplies per slope and position
exceed \(2^{221461753}\) and \(2^{166096735}\)
proof-eligible prime starts.

Use [the same prices](prime_norm_half_lottery_strands.md)
for input, setup, four passes, a 4,194,176-byte
bitmap, selection, output and 75 reserve days.
Deterministic proof and independent signed replay
each use 553,654,609 or 498,289,591 squares and
996,578,221 or 830,483,167 linear steps at
.0066899224 and 0–.001 T4 seconds respectively.
The conditional .52667404 and .52470821 floors
require exact acquisition in 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds, including the
screen, calibration, final labels, retries and
handoff. Neither method reaches this budget.

The [direct estimate](prime_near_precision.md)
is **139,017–159,354 years for 50%** on one M4
thread and one T4 at pilot prices, assuming
independent final survivors with proof and replay.
The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. A claim requires a distinct prime of
at least 100 million decimal digits, earliest
verifiable UTC proof, reproducible deterministic
verification, open methods and code, hardware and
time records, unrestricted redistribution,
independent verification and a published paper
with EFF-approved refereed review. No qualifying
discovery.

## Next decisive experiment

Equation (9) is again a dyadic permutation in
both coordinates. Determine how its symmetric
difference of two intervals transforms under
another diagonal projection. Seek a closed
recursion with fewer bits and only polynomially
many distinct residual regions. Require the exact
absolute parity including all edge terms, and
compare its complete work to the Euclidean
method. Reject a count reduction that still
requires one operation per surviving diagonal.
