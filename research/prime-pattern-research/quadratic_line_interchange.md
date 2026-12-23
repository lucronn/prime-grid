# Interchange and boundary terms on the sampled sphere

## Protocol · 2026-12-18

Use the [ordinary parity](quadratic_line_differences.md) on the
original line. For an odd-affine draw write each positive odd
representation as
\[
 X=(x,2y+d,2y-d),\qquad |X|^2=A^2,
 \qquad d=Z(t_0+18i).
\]
Keep the actual rank window, including every wrap. For an
orthogonal involution count interior pairs, fixed points and
the full boundary. Test whether this gives a cheaper joint
coefficient. Try the following limits before considering a
large search.

* For fixed equal-axis maps, allow any number of rotations or
  reflections preserving one common linear functional up to
  sign. Predict that the chance of **any** cross-label pair in
  all the sampled points, including sign representatives, is
  below \(2^{-14000000}\) for at most \(2^{23}\) draws. Use an
  injection from an arbitrary integral circle section into
  an imaginary quadratic norm equation and the odd-affine
  pair bound. Include sections of high height.
* For one fixed orthogonal map moving the slope off its axis,
  bound same-label returns by central sections and cross-label
  returns by direct images. Aim below \(2^{-67000000}\)
  for even one return. Test the role of the wheel and
  of the complete census at \(2^{26}\). For a map preserving
  the slope up to sign, test whether every nontrivial move
  needs a denominator dividing the label.
* Use the six [positive toy progressions](quadratic_line_fourth.md).
  Also use the larger samples \(A=255,511,1023\), with
  \(d=8(1+2i)\) and \(R=8,16,32\), respectively. Compare
  direct integer enumeration against orbit parity on the
  original positive representatives. Try swapping \(2y,d\),
  and reflections with normals \((1,1,1),(2,-1,3),(1,2,0)\).
  Include the signed images when testing for potential pairs.
  Test all first \(1,\max(1,R/2),R\) slots at three starts
  and odd strides \((0,1),(R-1,3),(R/2,5)\). Check each
  solution against the line and charge every inspected
  coordinate. Dropping boundary points must fail.
* Check the circle and central-plane maps directly at all
  sphere radii \(1\le A\le 32\), using the three normals
  above and the three coordinate axes. Check all signed
  solutions of the same-slope comparison on the toy lines.
  Include a reflection chosen **after** seeing a pair and
  require a genuine exchange there. Verify the pair
  inclusion argument on every odd-affine draw through
  period 16. Reject any failed identity or cost bound.

One low-priority CPU thread, tiny arithmetic, no large
target powers, prediction sets, GPU or cloud resources.

### Height refinement after the first pass

All four fixed normals gave only boundary points. Add
explicit reflections from the first two points of the same
label, the first two distinct occupied labels and a tangent
normal fixing the first point. Test their full positive
orbit counts and the central-plane equations for any signed
same-label returns. They may depend on the full toy line.

Try to allow arbitrary choice **after** seeing the sample
among all rational orthogonal maps with denominator at most
\(2^{34000000}\), or all rational involutions through
\(2^{45000000}\), still excluding slope-preserving moves.
Count matrices by primitive integer quaternions. For each
nonzero primitive tuple in \([-4,4]^4\) verify orthogonality,
the denominator lower bound, and the special case of
involutions. Check all primitive normals in \([-4,4]^3\).
Test the false stronger bound omitting dyadic cancellation.

## Where an involution must pay for the boundary

Use \(k=83048208,\ n=2k+1,\ A=2^n-1,\ R=2^{83388608}\).
On the [original parameter law](quadratic_line_cubes.md)
all labels \(N_i=A^2-2d_i^2\) are distinct and nonsquare,
above \(2^{4k+1}\), with every prime factor above \(2^{25}\).
Write \(S(I)\) for the positive odd-coordinate points
from the protocol at indices in \(I\). Their count modulo
two is the [ordinary coefficient](quadratic_line_fourth.md).
The signed set \(\widetilde S(I)\) also allows the eight
choices of signs of \(x,y,d\). For
\(\ell=(0,1,-1)\), the absolute value
\(|\ell\cdot X|=2d_i\) determines the index uniquely.

Let \(T\) be an involution on the ambient sphere. The exact
integer equality on the positive set is
\[
 |S(I)|=\#\{X\in S(I):TX=X\}
       +2\,\#\{\text{interior two-cycles}\}
       +\#\{X\in S(I):TX\notin S(I)\}.
\]
Nonintegral images contribute to the last term. Modulo two,
obtaining the fixed points alone leaves the entire boundary
parity unpaid. In particular, interchanging \(2y\) and \(d\)
negates the third Euclidean coordinate. The output slope
has valuation one, while every target slope has valuation
58048208. This makes the entire positive set boundary for
every draw. The [earlier dyadic argument](quadratic_single.md)
also treats signed permutations. The estimates below include
general odd denominators, and allow either sign orientation.

## Sparse returns on a wrapped draw

Preplan independent uniformly started odd-affine scans on the
index ring of length \(R\), with total lengths at most
\(W=2^{23}\). Let \(I\) be their union. All adaptive
subqueries of those scans are covered at once. A fixed label
appears with probability at most \(W/R\), and two distinct
fixed labels appear together with probability at most
\(W^2/R^2\). Apply the [exact rank-difference law](quadratic_line_stride.md)
within a scan and independence between scans, summing over
the ordered choices of scans.

By the norm count in \(\mathbb Z[\sqrt{-2}]\) the number
of signed points over any one label is at most
\[
        8\tau(N_i)\le 8\,2^{\Omega(N_i)}
              < 2^{13287717}=P ,
\]
since \(N_i<2^{2n}\) and all its primes exceed \(2^{25}\).
Here \(\Omega\) counts prime factors with multiplicity.

### Any prescribed moves, including nonlinear ones

Give every signed point a list of at most \(L\) possible
other endpoints. The lists may depend on the point and
on all the fixed line data. Fix them before drawing the
scans. Among at most \(RPL\) directed edges, each one
joining **different labels** survives with probability at
most \(W^2/R^2\). Thus
\[
 \Pr(\text{any cross-label return})\le LPW^2/R
                      = L\,2^{-70100845}.
\]
This counts potential endpoints even when a rule traverses
unselected intermediate points. A finite library can be
searched adaptively if all of its possible answers are
included in the list. A move chosen from the sample with
arbitrarily many possible endpoints needs a different bound.

### Entire circles with one fixed axis

Let \(v_*\ne0\) be fixed and allow **all** moves preserving
\(|v_*\cdot X|\). Each level consists of at most two plane
sections. A plane meeting the integer sphere in three points
has an integer normal. Indeed no three distinct points on
the sphere are collinear. For three such points \(X_0,X_1,X_2\)
take
\[
 w=X_1-X_0,\qquad v=w\times(X_2-X_0),\qquad
 D=|v|^2,\qquad h=v\cdot X_0 .
\]
Then \(0<D\le16 A^4,\ |w|^2\le4A^2\). The pair of integers
\(s=(v\times w)\cdot X,\ t=w\cdot X\) identifies a point of
the section because \(v\cdot X=h\) is fixed. Orthogonality gives
\[
       s^2+D t^2=|w|^2(D A^2-h^2)=m,\qquad
       0<m\le64 A^8 .
\]
In the maximal order of the imaginary quadratic field
\(\mathbb Q(\sqrt{-D})\) there are at most \(\tau(m)\)
ideals of norm \(m\), each with at most six generators.
This follows locally by allowing up to \(e+1\) choices at
each \(p^e\parallel m\). The algebraic integers
\(s+t\sqrt{-D}\) are distinct even for nonsquarefree \(D\).
This bounds the whole section independently of the size of
the original normal.

For a finite divisor bound write
\(\tau(m)/m^{1/25}=\prod_{p^e\parallel m}(e+1)p^{-e/25}\).
For \(p\ge2^{25}\) the factor is at most one. At
\(2^{13}\le p<2^{25}\) it is at most
\((e+1)2^{-e/2}\le2\). Below \(2^{13}\) it is bounded by
\((1-2^{-1/25})^{-1}<64\), using a geometric sum.
The [complete prime census](quadratic_line_supply.md) gives
2,063,689 primes including two through \(2^{25}\). Hence
each section, including the smaller cases of one or two
points, has size below
\[
 2^{3+2063689+6\cdot 2^{13}+\lceil(8n+6)/25\rceil}
           =2^{55263698}.
\]
Putting \(L=2^{55263699}\) gives a cross-label probability
below **\(2^{-14837146}\)** for the entire axis family.
Any fixed orthogonal map has a real eigenvector of eigenvalue
\(\pm1\) in dimension three. All its powers therefore obey
this estimate, even without a bound on the number of powers.
The estimate concerns different labels. A circle can contain
several points above the same label.

## Same-label moves

For a fixed real orthogonal \(T\) with \(T^{\mathsf T}\ell
\ne\pm\ell\), any return to the same label must lie on one
of the central planes with normals \(T^{\mathsf T}\ell\pm\ell\).
A central plane with two independent integer points admits an
integer normal \(v\). Otherwise its section has at most two
points. Take one point \(w\) on the section and write
\(D=|v|^2=\delta s^2\), with \(\delta\) squarefree. Then
\[
 ((v\times w)\cdot X)^2+D(w\cdot X)^2=D A^4 .
\]
Thus \(\delta s\mid(v\times w)\cdot X\). Dividing gives an
injection into the representations of \(A^4\) by
\(a^2+\delta b^2\), with at most \(6\tau(A^4)\) points.
All primes of \(A\) exceed \(2^{26}\) by the
[four-class census](quadratic_line_window.md). Since
\(4e+1\le 5^e\) and \(5^3<2^7\),
\[
           6\tau(A^4)<2^{3+\lceil 7n/78\rceil}
                      =2^{14906092}.
\]
The probability of **any** such return is below
\(2^{14906093}W/R=2^{-68482492}\).
Together with the one-endpoint bound on different labels,
the probability of a return anywhere in the signed set
for this \(T\) is less than \(2^{-68482491}\).

If \(T^{\mathsf T}\ell=\pm\ell\), it acts within one label.
Its action on the complementary plane is a rotation or
reflection. In \(z=x+2y\sqrt{-2}\) coordinates it sends
\(z\) to \(\lambda z\) or \(\lambda\bar z\). On any integral
return, \(\lambda=z'\bar z/N\) or \(z'z/N\), so the least
positive denominator \(Q\) of \(\lambda\) divides \(N\).
For \(Q=1\) a norm-one unit is \(\pm1\), leaving the same
positive pair. Otherwise writing \(\lambda=(a+b\sqrt{-2})/Q\)
in lowest terms gives \(a^2+2b^2=Q^2\). At each \(p\mid Q\)
this forces \((-2/p)=1\). Since all target prime divisors
also split for two, necessarily \(p=1\bmod8,\ p>2^{25}\).
Thus a nontrivial denominator identifies divisibility
information at the same label. This argument does not
exclude an efficient way to obtain such information.

## Choosing a rational symmetry after seeing the draw

Let \(H\) bound the least common denominator of the entries
of a rational orthogonal matrix in the Euclidean coordinates.
There are at most \(2^{11}H^2\) such matrices. To see this,
negate the matrix if necessary to obtain a rotation. Use
a primitive integral quaternion \((a,b,c,d)\) of norm
\(Q=a^2+b^2+c^2+d^2\). This rational parametrization follows
by taking the ratios of the three skew differences to
\(1+\operatorname{tr} T\) when the trace is different from
\(-1\), and taking a rational axis with zero scalar component
for a half turn. If \(M=QT\) is the integer numerator,
\[
  4a^2=Q+\operatorname{tr} M,\qquad
  4b^2=Q+2M_{11}-\operatorname{tr} M
\]
and similarly for the other two coordinates. Any odd
common divisor prime of \(Q\) and the entries would divide
all four coordinates. A primitive tuple has at least one
odd entry, so \(v_2(Q)\le2\) by reduction modulo eight.
Consequently \(Q\le4H\). Counting the encompassing box
gives at most \(2(4\sqrt H+1)^4\le2^{11}H^2\) matrices.

For an involution other than \(\pm I\) the matrix is
\(\pm(I-2vv^{\mathsf T}/|v|^2)\) with primitive integral
\(v\). Its denominator is \(|v|^2/\gcd(2,|v|^2)\), giving
at most \(2(2\sqrt{2H}+1)^3\le2^7H^{3/2}\) possibilities.
Union bounds over **all** maps moving the slope functional
off its axis give the following limits for a return between
any two signed sampled points, including fixed points.

| Maps available after sampling | Denominator ceiling | Upper probability |
|---|---:|---:|
| Rational orthogonal | \(2^{34000000}\) | \(2^{-482480}\) |
| Rational involutions | \(2^{45000000}\) | \(2^{-982484}\) |

Outside these exceptional draws, every positive point
contributes to the boundary for every indicated involution.
Sign choices or adaptive selection among the indicated
maps give no interior cancellation. Unrestricted choice
can exchange any two points of equal norm by the reflection
with normal their difference. Obtaining those two points
is itself an acquisition cost.

## Replay and decision

Use the [one-thread environment](quadratic_line_supply.md)
with [quadratic_line_interchange.py](quadratic_line_interchange.py).
There were 1,953 circle checks on 13,462 points and 128
central sections with 800 points. The 2,340 affine draws
gave 2,170 exact pair-frequency comparisons. For a fixed
unit step on 16 slots a two-slot draw contains the adjacent
pair \(0,1\) with probability \(1/16>(2/16)^2\).
The 5,856 primitive quaternion checks included 578 primitive
normals. Omitting the dyadic cancellation misstated 2,616
denominators.

On nine toy lines, 80,139 coordinate probes found 62 positive
points at 120 labels. There were 2,016 same-label ratio
checks including 1,024 ordered choices with different
absolute coordinates. The 75 wrapped queries used 301 point
occurrences. Each of the four original involutions gave
301 boundary terms, zero fixed points and zero interior
pairs. The 9,632 signed tests also gave zero returns.
Dropping the boundary changed 25 query parities per map.

The additional line-dependent reflections planted at two
occupied labels gave 17 interior pairs and 257 boundary
terms. Those planted within one label gave 26 pairs,
five fixed points and 234 boundary terms. The normal
orthogonal to the first occupied point gave 32 fixed
points and 269 boundary terms. The signed controls included
64 central-plane returns. Choosing the reflecting plane
from the sampled points themselves achieved 24 exchanges.

Building the toy lists used .01061 CPU seconds. The four
original orbit checks used .00123 CPU seconds on those
lists. The full low-priority M4 replay took .40 CPU seconds,
.42 wall seconds and 60,129,280 bytes peak RSS. The first
pass used .38 CPU seconds. No training, prediction holdouts,
large powers, GPU or cloud work entered the measurements.
These are exact checks and placement-independent sampling
bounds. They do not estimate the true number of target
representations.

The positive enumerator pays for at least \(2^{2k-2}\)
odd-\(y\) probes per target label, including misses.
Even the [faster section implementation](quadratic_line_fourth.md)
starts at \(2^{110730943}\) prefixes. The [six-scan schedule](quadratic_line_differences.md)
requires the parity in 8.914–10.369 days per call after
proof, replay, sampling and reserves. The orbit formula
leaves the original boundary sum to acquire. No speedup
is credited. A different calculation could cancel across
unselected states implicitly or evaluate a complete
boundary sum without enumerating its points.
