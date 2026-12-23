# Prescribing the entire odd part of a wheel address

## Protocol · 2026-12-19

The [point sampler](prime_norm_wheel_sampler.md) uses a
dyadic affine congruence after choosing the coarse norm
class. Instead specify every odd component of the requested
anchor lift and some additional low dyadic bits. This would
include both valuation tests at all guard primes. Keep the
same real shell and actual slot. The affine condition now
has a mixed modulus. Either coordinate coefficient can
vanish at some odd prime. Require a proof for every fixed
odd base point and any prescribed admissible lift.

Competing hypotheses are a loss exponential in the number
of primes from nonuniform odd slopes, or sufficient averaging
in the dyadic slope alone. Test an absolute Fourier
discrepancy by averaging over the unit numerators at each
frequency order. Check also an independent count of short
offset differences. Require the sampler bias to be below
\(2^{-150}\) before using its probabilities. Price the
remaining population, full-width arithmetic, number of
small residue tests and the cost of a requested address.

### Small controls

* Use odd moduli \(z=1,5,7,35,55\) and dyadic parts
  \(D=8,16,32\). In each, use odd dyadic slopes and every
  intercept. Include odd coefficients \((1,1),(0,1),(1,0)\)
  and, on the two-prime products, \((5,z/5)\) and its reverse.
  Measure every box count for side lengths \(D/2,D/4\)
  and \(D/4,D/8\) by a residue histogram. Compare maximum
  discrepancy averaged over dyadic slopes to the sum of
  absolute Fourier products and to the conductor bound.
  Check the conditional dyadic independence by counting
  both coordinates of every reduced frequency. Compare
  with the false assumption that each odd coefficient
  is invertible and include a nonprimitive negative control.
* Test a complete block on the [small wheels](prime_norm_wheel.py).
  Count every lift by slot, all residues modulo \(z\)
  and, where possible, two additional dyadic bits. Compare
  the linear lift filtered by this prescribed index to
  the independent counts on complete labels. Check both
  guards at each fixed odd residue and the number of remaining
  anchors, including a shorter last block. Use the exact
  high-offset affine solver on the first eight coarse pairs
  at \(h=6,7,8\), \(W=15,21,105\), \(N=31,127\) when
  coprime, for extra bit counts 0 and 2, tile origins
  \((0,0),(1,3)\) and tile side \(m/4\). For speed keep the
  first two allowed prescribed residues per case and include a
  lift chosen from an actual congruence hit when available.
  Compare the whole affine solution set with direct substitution
  of the two integer coordinates. Include at least one case
  with neither derivative a unit at the mixed modulus.
* Use the original physical wheel, bound
  \(z=W/3<2^{55025891}\), and test \(r=338000\)
  additional dyadic address bits. Check exact arithmetic
  for the largest even \(r\) admitted by the proposed
  high-box parameters at this conservative odd size.
  Charge any wasted setup and the remaining unselected bits.
  Do not construct production-size integers.

## The mixed lift

Write \(k=166096420,\ h=55535036,\ m=2^{2h}W\),
\(z=W/3,\ G=m/96=2^{2h-5}z\). This note uses the full odd
part \(z\). Fix the start \(a_0\) of a complete block of
\(G\) raw anchor indices, a slope and a slot. Let \(N\) be
the first label at that slot. Keep the same real shell
\[
              N\le Q(x,y)=4x^2+3y^2<N+mG.
\]
Prescribe \(a-a_0=c\bmod 2^r z\), for an even \(r\) in
the range below. This determines both guard tests since
all guard primes divide \(z\). Use a passing residue, or
the residue of an already accepted target. The labels are
now determined by the congruence
\[
        Q(x,y)=N+mc\bmod m',\qquad m'=2^r z m .
\]
One complete block has exactly \(G/(2^r z)\) such addresses.
The guard test admits all or none at a fixed residue.

Set \(h'=h+r/2,\ F=2^{h'}W,\ C=m/2^{640}\).
We have \(m'\mid F^2\) because \(z\mid W\). Take a positive
full tile of side \(C\) by the [same proposal](prime_norm_wheel_sampler.md).
Draw a uniform coarse pair \((x_0,y_0)\bmod F\) with
\(Q(x_0,y_0)=N+mc\bmod2F\). The congruence on the coarse
pair is independent of \(c\) since \(2F\mid m\). At fixed
odd classes the ratio \(t=x_0/y_0\bmod2^{h'}\) is uniform
odd. This follows from the two projected dyadic roots in
the sampler proof. The coordinates work in the positive
quadrant, with no further sign condition in the draw.

Write \(x=x_0+FU,\ y=y_0+FV\). Each offset has a consecutive
range of length \(C/F=2^{h-640-r/2}\). The exact remaining
condition is
\[
 4x_0 U+3y_0 V=\frac{N+mc-Q(x_0,y_0)}{2F}
                  \bmod 2^{h'-1}z .
\]
The residue \(v_0=V\bmod4\) is forced. Substitute
\(V=v_0+4V'\), divide by four, and translate both intervals
to start at zero. Their lengths differ by a factor four.

Take \(Z=55025891\), so \(z<2^Z\) by the
[wheel census](prime_shared_inverse.md). Set
\[
 D=2^{1536+2r+Z},\quad L=2^{h'-3}/D,\quad M=Dz .
\]
Choose \(U\bmod L\) uniformly, fixing \(V'\bmod L\)
by the odd coefficient of \(V'\). Subtract both low
parts and divide by \(L\), keeping the integer carry.
The high offsets satisfy
\[
 \begin{gathered}
               a j+b t_1=\beta\bmod M,\qquad
       a=x_0,\quad b=3y_0,\\
      0\le j<J_1=2^{899+r+Z},\qquad
      0\le t_1<J_2=2^{897+r+Z}.
 \end{gathered}                                             \tag{1}
\]
The factor \(L\) is a pure power of two. The low equation
does not preselect the odd part. The adjusted intercept
\(\beta\) includes the translations, both low parts and
the rest of the original target. Both coefficients are odd
and \(\gcd(a,b,z)=1\) since the label is a unit at every
prime of \(z\). Neither coefficient needs to be a unit
of the full mixed modulus.

The condition \(L\ge1\) is \(3r/2\le h-1539-Z\).
The largest even value under this conservative size is
**338,404**. At that value \(L=1\), \(D=2^{55704235}\)
and \(M<2^{110730126}\). At \(r=338000\) the low part
has 606 free bits. In either case
\[
                     J_1J_2/M=2^{260}2^Z/z\ge2^{260}.        \tag{2}
\]

## Why no uniformity at the odd primes is needed

For any fixed odd base residues the average over the dyadic
coarse pair satisfies
\[
 \mathbb E\sup_\beta
 \left|\#(1)-\frac{J_1J_2}{M}\right|<2^{62}.               \tag{3}
\]
Here \(\#(1)\) denotes the number of solutions to (1).
The estimate includes every possible dependence of the
intercept on the chosen residues.

Let \(S_J(\theta)=\sum_{j=0}^{J-1}\exp(2\pi i j\theta)\).
After orthogonality and removing the zero frequency, bound
the error by the sum over all nontrivial orders \(ds\mid M\),
\(d\mid D,\ s\mid z\), of
\[
 \frac1M\sum_{u\bmod ds}^{*}
     |S_{J_1}(u a/(ds))|\, |S_{J_2}(u b/(ds))| .             \tag{4}
\]
The star denotes the units. For a uniform unit \(u\),
condition on its component modulo \(s\). The two dyadic
components of \(ua,ub\) modulo \(d\) are independent
uniform odd residues. In fact \(ub\) becomes uniform
regardless of the coarse draw, since \(u\bmod d\) is
uniform among the units. Their ratio \(a/b=t/3\) is
independently uniform there. At \(d=1\) both components
are constants. The two odd components are fixed after
conditioning. Consequently the conditional expectation
of the product factors.

Choose one coefficient, say \(a\), that is nonzero modulo
\(ds\). Such a choice always exists by primitivity. Its
effective order \(R=ds/\gcd(ds,a)\) exceeds one and is
fixed even before the dyadic draw. As \(u\) varies, the
fraction \(ua/(ds)\bmod1\) ranges uniformly over unit
numerators of denominator \(R\). Using the geometric sum,
\[
 \mathbb E |S_{J_1}(ua/(ds))|
 \le \frac{R}{\varphi(R)}(1+\log R)
 <29(1+\log M).
\]
Here \(R/\varphi(R)\le m/\varphi(m)<29\) since the prime
support is contained in that of \(m\).

For the other kernel under the conditioning, its argument
is a translated grid of \(d/2\) equally spaced points
when \(d\ge2\). Remove the closest point and use
\(|S_J(\theta)|\le\min(J,1/(2\|\theta\|))\) on the rest.
The \(j\)-th closest distance for \(j\ge2\) is at least
\((j-1)/d\). Including the nearest point gives the uniform
bound \(4(1+\log d)+2J/d\), also valid at \(d=1\).
Use \(J=\max(J_1,J_2)\) to allow either choice of the
first coefficient. Average the first kernel over the
remaining odd component. Summing (4) now uses just
\[
 \sum_{s\mid z}\varphi(s)=z,\quad
 \sum_{d\mid D}\varphi(d)=D,\quad
 \sum_{d\mid D}\varphi(d)/d=1+\tfrac12\log_2 D .
\]
The absolute mean error is at most
\[
 29(1+\log M)\left(4(1+\log D)
     +\frac{2J_1}{D}(1+\tfrac12\log_2D)\right)<2^{62}.
\]
In the last inequality \(\log M<2^{27}\) and \(J_1/D\le2^{-637}\).
This proves (3) without requiring independence among the
odd coefficients. The numerical check uses the larger
interval in the conditional bound for both orientations.

## Exact sampling of a nonempty high box

The [small replay](prime_norm_wheel_mixed.py) uses two
forced residue classes. Let \(d_x=\gcd(b,M)\),
\(d_y=\gcd(a,M)\). These are coprime and divide \(z\).
Solve for \(j=j_0\bmod d_x\) and \(t_1=t_0\bmod d_y\).
Substitute the least residues plus the corresponding
multiples, and divide the remaining equation by \(d_x d_y\).
Both new coefficients are units modulo \(M/(d_xd_y)\).
This uses squarefreeness of \(z\). Floor differences count
the allowed pairs in a prefix of the first interval,
and bisection selects any uniform rank. The length of the
second interval is less than this new modulus, which is
at least \(D\). Empty intervals are allowed. This method
can take over 55 million prefix calls.

An independent prime-researcher argument gives a faster
option on almost every draw. Work before rescaling the
forced residues. A basis for homogeneous differences in
(1) is
\[
          (0,M/d_x),\qquad(d_x,-a(b/d_x)^{-1}\bmod M/d_x).
\]
Use the same first-coordinate residue and back substitution
to find a particular solution for the affine translate.
Since \(d_x\le z<\sqrt M\), the Euclidean remainder
construction in the [sampler](prime_norm_wheel_sampler.md)
again gives a nonzero basis vector of length at most
\(\sqrt{2M}\). It uses one sequence of divisions. The
predecessor remainder exceeds \(\sqrt M\) when the
first small remainder is reached. The determinant of
magnitude \(M\) then bounds the current first coordinate
by \(\sqrt M\), including a zero remainder.

For \(Y=\sqrt M/2^{93}<D\), any nonzero homogeneous
difference of length below \(Y\) has both coordinates
nonzero, of equal dyadic valuation \(j\). After dividing
out \(2^j\), the first coordinate must be a multiple of
\(d_x\) and the second is fixed modulo \(z/d_x\) for
each such first coordinate. Thus there are at most
\[
             \frac{4Y^2}{4^j z}+\frac{2Y}{2^j}
\]
possibilities. Each imposes a dyadic ratio condition
of probability \(2^{j+1}/D\). Summing gives
\[
 \Pr(\text{a difference shorter than }Y)
 \le 16Y^2/M+4(1+\log_2Y)Y/D<2^{-181}.
\]
Use the exact rank method if the Euclidean vector is
shorter than \(Y\). Otherwise reduce its companion by
nearest projection. Both basis lengths are then below
\(2^{94}\sqrt M\) and the sine of their angle is at
least \(1/\sqrt2\), by the determinant. Inverse-map the
four rectangle corners, sample integer coefficient pairs
in the enclosing intervals and reject points outside
the rectangle. Every solution occurs once. As
\(J_2\ge2^{129}\sqrt M\), interval lengths exceed
\(2^{35}\) in basis coordinates and the two side losses
from covering by fundamental parallelograms are below
\(2^{96}\sqrt M\) each. The area ratio before rounding
is at most \((4+1/4)\sqrt2\). The rounding and covering
terms therefore keep the expected trials below seven.

## Mass, bias and cost

At each full tile, the number of coarse pairs is
\(2F\mathcal G\), with \(\mu=\pi\mathcal G/(2\sqrt3)\).
Multiplying by \(L\) and (2) gives
\(4\mathcal G C^2/m'\). The mean absolute relative error
is below \(2^{-198}\) by (2) and (3). Draw the coarse
class and the low part uniformly, restart on an empty
high box, and choose a uniform high solution otherwise.
The same normalization and boundary-tile argument as in
the original sampler bounds the variation from uniform
points in this prescribed progression by \(2^{-160}\).
The number of points in it is
\[
              (1\pm2^{-166})\mu G/(2^r z).
\]
A final partial block is covered by sampling the extended
full block and rejecting addresses outside \(K\), as in
the original method. This is an overall bound when drawing
from the entire population and enforcing a fixed global
residue, since \(2^r z\mid G\). A draw confined to the
partial block would require its own acceptance calculation.

A fresh sample uses fewer than 20 tile proposals on average,
one large dyadic square root and CRT, and at most 5,631,900
small root proposals in expectation before reusing any odd
conic seed. The main new calculation is the Euclidean pass
on a modulus of up to 110,730,126 bits, two coordinate
translations, one norm and an exact division. The ordinary
Euclidean pass uses at most two divisions per bit since
successive positive remainders halve at least every other
step. These are operation counts with no physical timing.

At the largest tested \(r\) there are exactly
\(2^{110731663}\) accepted addresses per full block
for any passing prescribed class. A uniform independent
target among them is hit with probability exactly
\(2^{-110731663}\) by any sampler returning one address
independently in the same class. The prescription is
useful only for part of an address. If the target is
a prime its known single representation would give the
ideal point sampler a hit probability equal to the
reciprocal point count. A total variation estimate alone
does not imply that a particular prime is in the interior
tiles. No prime-density estimate for an adaptively chosen
suffix is assumed here.

## Checks

The [mixed replay](prime_norm_wheel_mixed.py) tested 657,216
intercepts, 180 conditional independence counts and 12
nonprimitive controls. The largest mean of the maximal
discrepancy was 1.6875 and the largest mean absolute Fourier
envelope was below 4.367. Requiring both coefficients to be
units would discard 672 tested slope and box combinations.
All 55,176 prescribed residues, including 18,392 on partial
blocks, matched the independent integer counts and guard
conditions. Of 1,402 affine boxes, 63 had neither derivative
a unit and included 29 true points. All 1,850 recovered
points matched direct substitution.

### Independent high-box replay protocol

Repeat the same 1,402 boxes by the faster Euclidean basis
procedure. Compare every mapped lattice point against both
the rank method and the direct integer labels. Use the integer
rectangle through the last included coordinate in each direction.
Use exact rounding for intervals in the inverse basis. Retain
zero remainders and empty rectangles. Check the determinant,
the homogeneous congruence and the sine bound at every call.
Small rectangles need not satisfy the physical seven-proposal
estimate. Check the short-vector probability by enumerating
all odd dyadic slopes on small mixed products for square
cutoffs 2, 4, 8 through \(\sqrt M\), including nonunit
odd derivatives. Price the fallback separately.

The basis pass visited 3,881 bounding-box candidates on the
1,402 examples and returned the same 1,850 points as both
other counts. All 531 empty boxes were recognized, including
39 handled by empty forced intervals before a rank call.
The original panel had no zero Euclidean remainders. Twelve
additional inputs with a common divisor exceeding the square
root of the modulus exercised that case, including five
empty boxes. All 143 short-vector bounds passed across
1,436 slopes, 180 admitting a short difference. The physical
fallback uses at most \(1+\lceil\log_2 J_1\rceil\) prefix
counts, with two floor sums in each, on a branch of probability
below \(2^{-181}\). These checks verify the small arithmetic.
The larger proposal and time estimates remain theoretical.
