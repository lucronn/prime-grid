# Summing a real height interval before reading a carry

## Protocol · 2026-12-20

Follow the [last affine carry](prime_norm_half_lottery_carries.md)
on the [two-packet law](prime_norm_half_lottery_runs.md).
Test whether counting a whole interval at once
removes almost all work, even after multiple
extra binary lifts. Compare true integer sites
to the intermediate counts. No prime prediction
is fitted. Keep the charged optional screen,
all proof and replay costs and both proof depths.

* Invert the first quadratic at each second
  coordinate. Use centered residues of width
  \(M=2^h\), high period \(N=4M\), and
  \(B=N2^q\) after \(q\) extra bits. For a fixed
  high second coordinate \(y\), compute a short
  list of high first-coordinate intervals from
  the two real roots at the extremal second
  degrees, including the axis and the last
  partial block. Compare exact floor differences
  at both endpoints, their binary high-bit form,
  the directed modular tests and the integer
  check. Combine overlapping bins only once.
  At \(h=1,\ldots,5\) take 0 through 63, 516,
  65 through 4,095 at step 197 and 24 planted
  signed sites on alternating branches drawn
  from \([-96,96]^2\) with seed 174. Deduplicate
  targets. Use \(q=0,1,2,5\). Compare to direct
  enumeration of the signed sets and independently
  count the positive norms. Test negative,
  empty, wrapped and multi-period intervals.
  Look for equal aggregate inputs with different
  new bits or exact integer parities. Count
  failures if only the preceding XOR is carried.
* Test whether one common change of endpoints
  and of \(y\) can handle extra bits, including
  the lifted intercepts and secants. Predict
  five bits per branch and three jointly before
  an affine fit to the curvature fails. At
  \(h=6,7,8,10\) use targets 0, 13, 516, 12345,
  both branches, and signed heights
  \(-19,-2,0,1,2,7,38\). Check the formula
  through \(q=h\), every low slope, the first
  coefficient that prevents an extra common bit
  and the parts needed after that bit.
* On a height with a single common magnitude
  \(x>0\), combine the four signed tests at
  \(\pm x\) on both branches by XOR. Test whether
  the result can vanish at almost every cell.
  Derive an edge description reflecting the exact
  low-branch translation. For full periodic grids
  at \(h=2,\ldots,6\) and the preceding four
  targets, test the first three lifts and the
  two child bits from every parent. Verify the
  collision moment under doubling, the unscaled
  edge formula, every signed source and the
  saturation of the four-point child identity.
  Compare fresh child information to an all-zero
  correction. Check short signed differences on
  a separate panel through 120 bits. Require
  proofs for all extrapolations.
* A whole-plane bound alone gives no estimate
  on the sampled arc. Use a smooth narrow annulus
  to transfer the folded-mask density to genuine
  common bins. Target at least \(2^{83048298}\)
  nonzero height contributions even after exact
  duplicate cancellation, for both physical splits
  through 27,682,573 and 64 extra bits respectively,
  with joint failure below \(2^{-65}\) over both
  packets. Include the cost of finding the intervals,
  unused columns and every final correction.
  Test the real inclusion and coalescing bounds
  directly on scaled grids before using the claim.
* Investigate what all upper-bin endpoints reveal
  about the anchor. Test a possible full-profile
  collision by comparing consecutive changes in
  the entire geometry. Compare sparse nonadaptive
  and adaptive queries with complete exposure.
  Check the Poisson estimates by deriving explicit
  constants, testing the radial Fourier expansion
  on small lattices, and separately measuring the
  finite prefix ambiguity. A small-range numerical
  result cannot certify a physical probability.

### Further controls fixed before replay

Use \(h=2,3,4\), coefficient radii \(2^7,2^9,2^{11}\)
in the scaled variables and two nearby start choices
for real height checks. Count repeated residue pairs,
including signs and actual arc wraps, and compare
the gridded lookup with direct solution substitution.
Use the exact detector sector \(\cos\theta>7/8\)
and width \(1/32\), allowing an extra \(1/64\)
for radius variation. Include both an exact and
a perturbed root at detector boundaries. At small
Fourier scales compare direct compact annular sums
to the dual formula with the first Bessel term.
Check at least two periods and two radial shifts,
and separately verify the angular means, signs,
reciprocal radii, interval length constants and
power exponents in the physical bounds. For full
geometry compare the common intervals to a threshold
sweep of the entire upper profile for scaled
\(R=8,16,32\), \(M=4,8\), both branches and
\(R^2\) starts at step \(1/8\) in scaled squared
radius from \(3R^2\). Count repeated low-prefix
collisions at 0, 2, 4 and 8 bits. For sparse
probes verify that a fixed list has at most one
more interval than threshold changes, and test
conditional adaptive probes by explicit bisection.

For the separate numerical Poisson check broaden
the bump to unit width. Use \(R=96,192\),
\(r/R=1.75,1.8125\), periods 1, 4 and 8, the
two angular weights below, and the constant,
a deterministic nonsymmetric and a folded
carry mask. Use shifted coordinates for the
full profile. Compare the leading wave through
frequency 6 with direct lattice summation. Report
the maximum absolute discrepancy, including
truncation, without using it as a proof. Check
the integer detector and annulus widths at their
original settings separately. For curvature
and secant tests take shifts 1, 2, 7, −8 and
\(2^{17}\), both signs of a second step including
\(2^{23}\), and targets 0, 1, 13, 516.

### Extension after the modular replay

The parent and child identities passed. The
edge relation suggests a sharper test using
the nonzero lag four in height. Require that a
single surviving point be followed four heights
later by zero, with the very same real intervals
at all five heights. Use a narrow angular sector
\(\cos\theta>511/512\) and the same radial width.
Compare the exact lagged factorial moment on
the existing small planes and check all five
real intervals on the scaled models. Improve
the wave bound by grouping frequencies in
bins of width \(1/R\) before squaring. Test the
extended depths 27,682,599 and 90, aiming for
\(2^{83048270}\) actual parity changes strictly
inside constant real runs after cancellations.
For the analytic profile check use a separate
degree-five weight in the diagonal direction,
and test its Fourier coefficients, the norm
multiplicity bound through 4,096 and the
two older weights by exact binomial arithmetic.

### Refinement after the first real check

The narrow detector first met 36 signed endpoint
exceptions on the small panels. Identify the
widths and add \(M=32\) at every radius. Use
the common-bin assertion only where its rounding
margin is proved. The first numerical bump was
a convolution of widths \(1/8\) in the direct
sum and \(1/4\) in frequency space. Change the
direct sum to the prescribed width \(1/4\).
Keep both discrepancies in the record. Chunk
the high histograms to reduce peak memory.

For partial geometry access take all slopes,
the first 20 million anchor bits at the low
end, and both screen residues. Compare a fixed
menu of \(2^{128}\) scalar endpoint probes with
one million adaptively chosen scalar probes.
Use one real plateau boundary or its inverse
at a time. Charge the exact total number of
contiguous answer cells. Test whether a selected
position can have probability above \(10^{-5}\)
of being prime in either model. Include an
opposite-parity construction on the surviving
progressions. Keep complete profiles separate.

### Extension after review of the duplicate count

Include horizontal reflection, simultaneous
half-period translation, and matches with bins
inside longer real intervals anywhere on the
ellipse. Count the entire union of signed real
bins at every height and both branches. Test
the necessary annular inclusion and use a
deliberately enlarged collision relation modulo
the half-period in both coordinates independently.
Count broad odd heights and five-height
single-to-empty witnesses unaffected by any
such collision with another height. Require the
lost fraction at the physical parameters below
\(2^{-38}\) by proof. For the partial endpoint
selector also give the proof-distance flags
at all positions and charge their partition.

## Result

Counting a whole first-coordinate interval needs
only two endpoint bits **per supplied low second
coordinate**. A common change of variables handles
five more carry bits on either branch. Even after
summing over all low inputs, both signs and both
branches, the true real intervals leave a large
number of separate odd answers.

On the [packet law](prime_norm_half_lottery_runs.md),
except with probability less than \(2^{-65}\)
jointly over both packets and every position,
the following hold.

* Through 27,682,573 extra bits at the shallow
  proof plan or 64 at the deep one, more than
  \(2^{83048298}\) odd height answers remain
  at each precision after matching duplicate
  residue pairs. The first level includes the
  complete affine carry and all its cancellations.
* At 27,682,599 and 90 extra bits respectively,
  there are still over \(2^{83048270}\) changes
  of parity **inside runs with identical real
  endpoints**. The proof locates single modular
  candidates followed by a zero four heights
  later. Almost all of these singletons are
  spurious. Merely merging consecutive answers
  or eliminating identical queries cannot produce
  the required savings.

There is also an information distinction.
A full upper endpoint profile at one position,
with 128 low bits of the start, determines the
entire start except on a set of probability
below \(2^{-68}\). A million adaptive scalar
endpoint queries with the stated extra observations
leave a prime chance below \(6.475\cdot10^{-6}\)
for a single proposal at either depth. The
latter bound concerns the information given to
the selector. In the actual search the full
input is already available.

## The endpoint calculation

Put
\[
 a_e(v)=6v^2+(6e-1)v+e,\quad g(t)=8t^2+3t,\qquad
 a_e(v)+g(t)=T,\quad \ell=96T+31 .
\]
Here \(e=0,1\), \(k=166096420\) and the proof
depth is \(d=110731001\) or \(166096019\).
Set \(b=d-4\) and use the [last split with
one row translation](prime_norm_half_lottery_carries.md)
\(h=(b+3)/2\). Let \(M=2^h,\ N=4M,\ B=N2^q\)
and write \(t=s+My,\ v=r+Mx\) with both residues
in \([-M/2,M/2)\). In this note \(B\) is the
high-coordinate period. The anchor stride
in the target is \(2^b=M^2/8\).

Clip each block of \(t\) at \(g(t)\le T-e\).
The minimum second degree is attained nearest
zero and the maximum at one of the two ends.
At these two degrees find the integer endpoints
of \(a_e(v)\le T-g(t)\) by rounding the real
roots inward. The minimum integer value of
\(a_e\) is \(e\) at zero. Each of the two root
ranges gives a high interval after taking
\(\lfloor(v+M/2)/M\rfloor\). Merge intersecting
or adjacent intervals and discard empty ones.
Retain the entire original \(s\) range as
padding when counting these bins. Exact
substitution removes every padded point. This
convention fixes the intermediate count.

On a supplied branch let \(F(t)=a_e^{-1}(T-g(t))\)
over the dyadic integers. It exists uniquely
by odd difference quotients. Write \(r_s\) for
the centered residue of \(F(s)\bmod M\), and
\[
 X_s(y)=(F(s+My)-r_s)/M.
\]
An interval \([l,u)\) at high height \(y\)
contributes, for each \(s\),
\[
 \left\lfloor\frac{X_s(y)-l}{B}\right\rfloor-
 \left\lfloor\frac{X_s(y)-u}{B}\right\rfloor .                 \tag{1}
\]
Use any common integer representative modulo
\(B\) for the two floors. For parity take the
XOR of bit \(2h+2+q\) of
\(F(s+My)+M/2-Ml\) and \(F(s+My)+M/2-Mu\),
counting bits from zero. This follows since
\(0\le r_s+M/2<M\). The calculation includes
negative endpoints and multiple wraps. To list
the sites, start at \(l+(X_s(y)-l\bmod B)\),
step by \(B\) and check the original equality.

### Extra precision in one formula

Let \(p=12F(s)+6e-1,\ Y=16s+3,\ L=-Y/p\).
Then \(4p^2+3Y^2=\ell\).
In the Taylor expansion of \(F\) at \(s\),
the linear coefficient is \(L\), the quadratic
coefficient is \(-(8+6L^2)/p\), and the cubic
is divisible by eight. The coefficient of
order \(j\ge1\) has valuation at least \(j-1\)
by induction using the implicit quadratic.
For \(U_s=X_s(0),\ V_s=X_s(1)-X_s(0)\) this gives
\[
 X_s(y)=U_s+V_s y+
           N D(V_s)\binom y2\pmod {N2^q},\qquad 0\le q\le h,
                                                               \tag{2}
\]
where
\[
 D(L)=-(4+3L^2)J(L),\qquad
 J(L)^2=(4+3L^2)/\ell,\qquad J(L)=L\bmod4 .
\]
In fact \(J(L)=1/p\). The secant absorbs the
linear part of the square at integer arguments.
The cubic and higher terms after division by
\(M\) vanish through this precision. Since
\(V_s=L\bmod2^{h+1}\), substitution in \(D\)
is valid. Its dependence is analytic on each
odd class modulo four.

For \(\epsilon=1\) or \(-1,\ L=\epsilon+4i\),
put \(J_0=J(\epsilon)\). Expansion gives
\[
 D(\epsilon+4i)=D(\epsilon)-36\epsilon J_0 i+
   16(c i^2+2A(i)),\quad
 c=-9J_0(2+3\epsilon^2)/(4+3\epsilon^2)\ \text{odd}.
\]
Here \(A\) is an integral restricted series, as
seen by expanding the power \(3/2\) in the
increment \((24\epsilon i+48i^2)/(4+3\epsilon^2)\).
Terms of degree at least three have valuation
at least five. The linear fit through \(i=0,1\)
therefore holds modulo 32. Its second difference
has valuation five, so the next bit fails. A
fit \(D(V)=A_0+A_1 V\bmod2^q\) turns (2) into
an ordinary affine lookup at
\(y'=y+N A_1\binom y2\), with both endpoints
translated by \(-N A_0\binom y2\).
The fitted coefficients are integral since
\(D\) preserves slope congruences. Lifted
intercepts and secants must still be acquired.

On a single branch the exact number of affine
parts needed for the curvature is
\(2^{\max(0,\lfloor(q-4)/2\rfloor)}\).
After removing the linear term and 16, the
second divided difference is odd. Apply the
[three-point bound and secant construction](prime_norm_half_lottery_carries.md).
The slope inputs cover the required class
modulo \(2^q\) by the scaled isometry proved
below. For the two branches together \(D\) is
odd as a function of \(L\) and
\(D'(1)-D(1)=-2J(1)\). Thus
\(D(L)=D(1)L\bmod8\) on both. The values at
\(1,-1,5\) prevent a common fit modulo 16.
These thresholds concern unrestricted heights,
since a particular \(\binom y2\) may supply more
divisibility.

### What passes between levels

At a real height with common high bins
\(\{-x,x\}\) for both branches, let \(Z_q(x,y)\)
be the integer count of the four impulses per
\(s\) at \(\pm X^0_s(y),\pm X^1_s(y)\bmod B\).
Here superscripts specify the branch. This
periodic definition includes multiplicity when
the residues coincide. Use distinct high
integers for the two signs on the real arc.
Odd difference quotients give
\(X_s(y+B)=X_s(y)+B\bmod 2B\).
For a canonical parent let \(P=Z_q(x,y)\bmod2\)
and \(C=Z_{q+1}(x,y)\bmod2\) at the unshifted lift.
Every child bit is
\[
      C\ \mathbin{\mathrm{XOR}}\ ((i\ \mathbin{\mathrm{XOR}}\ j)P)
     \qquad\text{at }(x+iB,y+jB),\quad i,j\in\{0,1\}.
\]
Thus one fresh bit per parent suffices. The
formula leaves the cost of that bit open.

A small counterexample to recovering the final
answer from just the first count and real endpoints
has \(M=2,\ y=0,\ T=31,47\). The targets agree
modulo 16, both branches have precisely
\([-1,0),[1,2)\) as high intervals, and the
combined first count is two in both cases.
Their exact signed parities **on this height**
are one and zero respectively.

## How often the folded count is odd on the whole plane

A single sign or branch is insufficient here.
The following estimates include both reflections,
the translation between branches and the full
set of low inputs. Use the uniform measure on
\((x,y)\bmod B\) **only in this section**.
The transfer to the actual heights is separate.

### Secants and short intervals

Take \(F\) on branch zero. The same derivative
calculation holds separately on either branch.
For any nonzero integer \(\Delta\), set
\[
 H_\Delta(s)=\frac{F(s+\Delta)-F(s)}{\Delta},\qquad
 U_\Delta(s)=(H_\Delta(s)-H_\Delta(0))/4 .
\]
The difference quotient is
\(-(16s+3+8\Delta)/(6(F(s+\Delta)+F(s))+6e-1)\).
Subtract at two arguments separated by \(w\).
The numerator changes by \(16w\). The denominator
changes by six times the sum of two increments
of \(F\), each \(w\) times an odd number in the
same class modulo four. The latter assertion
follows from the displayed quotient, since the
parity of \(F(s+w)+F(s)\) is that of \(w\).
Thus the change in the denominator has valuation
\(2+\nu_2w\). Hence
\[
            \nu_2(H_\Delta(s+w)-H_\Delta(s))=2+\nu_2w.       \tag{3}
\]
This proves the slope coverage used in (2)
by taking \(\Delta=M\). The Taylor bounds above
give integral restricted expansions for
\(U_\Delta\). In the linear term of the secant
the contribution from the quadratic has an
extra factor two, and coefficients of order
\(j\ge2\) before division by four have valuation
at least \(j\).

A uniform box estimate will also be needed.
For \(s\bmod M\) the joint distribution of
\(s,F(s),\tau U_\Delta(s)\bmod M\), with \(\tau\)
odd, differs from the uniform product on any
three intervals by at most
\[
                   D_h=600(h+3)^3 2^{-h/6}.                   \tag{4}
\]
Cyclic intervals are allowed. To prove this,
let \(p(s)=12F(s)+6e-1\), and write
\[
 F''/4=-\ell/p^3,\qquad
 U_\Delta''=F''K,\qquad
 K=\frac{(p(s)/p(s+\Delta))^3-1}{4\Delta}.
\]
The quantity \(K\) is odd and
\(\nu_2(K(s+w)-K(s))=3+\nu_2 w\).
Indeed
\[
 (p(s)/p(s+\Delta))^2-1
 =24\Delta(16s+3+8\Delta)/p(s+\Delta)^2 .
\]
The last quotient after the factor \(24\Delta\)
has differences of valuation \(3+\nu_2 w\),
since the numerator changes by \(16w\) and
the square in the denominator by 24 times a
difference of \(g\) at gap \(w\). Taking the
root in the class one modulo four costs one
bit, cubing preserves valuation of differences,
and division by \(4\Delta\) gives the claim.

Use a primitive phase \(V=As+CF+E U_\Delta\)
at conductor \(2^m\), absorbing the odd unit
in \(E\). Summing along translates by multiples
of \(2^{\lceil m/2\rceil}\) cancels except where
\(V'=0\bmod2^{\lfloor m/2\rfloor}\), by the
integral Taylor expansion. If \(C,E\) are even,
\(V'\) is odd. Otherwise \(V''=F''(C+EK)\).
For \(j=\lfloor m/6\rfloor\), the fraction with
\(\nu_2 V''\ge j\) is at most \(2^{5-j}\) by
the scaled isometry of \(K\), also valid when
\(C,E\) have different parity. On each other
depth-\(j\) cell, the linear term in the
increment of \(V'\) strictly dominates higher
terms. The fraction there obeying the derivative
condition is at most
\(2^{-\lfloor m/2\rfloor+2j}\le 2^{-j}\).
Small conductors can use the trivial bound.
The normalized complete exponential sum is
therefore at most \(66\cdot2^{-m/6}\) in
magnitude. For each normalized interval
transform on \(M\), the sum of absolute values
over the nonzero frequencies of conductor
dividing \(2^m\) is at most
\((h+1)2^{m-h}\) by the harmonic sum. The
zero coefficient is at most one. In the
product, at least one frequency is nonzero.
Sum over conductors using the geometric bound
to obtain (4). This derivation also covers
two coordinates and the modulus \(2M\).

### Counting pairs with arbitrary fixed offsets

First take \(B=N\). Write \(X_s=X_s^0\).
For a fixed sign and a fixed offset consider
impulses \(\sigma X_s(y)+a\) with \(r_s\)
in a centered subinterval \(I\), where
\(\sigma=\pm1\). The mean count at a cell
is \(|I|/N\). For two such components we
will compare their ordered coincidence count
to the product of their means. A second height
\(y+b'\) with \(b'=0\) or 4 is allowed.
The shifts in \(x\) can be arbitrary.

For equal orientations and distinct low
addresses use \(\Delta=s'-s+Mb'\), \(d_0=\nu_2(s'-s)\),
\(\tau=\Delta/2^{d_0}\). By (3) the difference
of the two high inputs, as a function of \(y\),
is a scaled isometry of scale \(2^{d_0+2}\).
It therefore takes any specified value in its
image on fraction \(2^{d_0}/M\) of the heights.
Writing \(L_0\) for the desired difference
of the high inputs, eligibility is exactly
\[
 \frac{r_{s'}-r_s}{2^{d_0}}
    =\tau H_\Delta(s)-(M/2^{d_0}) L_0\pmod{4M}.               \tag{5}
\]
This follows by setting \(y=0\) and multiplying
the congruence modulo \(2^{d_0+2}\) by \(M\).

Here is the interval count in (5). For \(d_0\le h-2\)
write the right side as \(\epsilon+4w\bmod4M\)
with \(\epsilon=1\) or 3 fixed and
\(w=\tau U_\Delta(s)+\mathrm{constant}\bmod M\).
For each \(r_s\in I\), requiring the left
side to come from an \(r_{s'}\in I'\) amounts
to a cyclic interval of \(w\) of length
\(|I'|/2^{d_0+2}\) up to one. Indeed the low
residue modulo \(M\) of
\(r_s+2^{d_0}(\epsilon+4w)\) already equals that
of \(r_{s'}\). The remaining condition selects
the centered lift in \(I'\) modulo \(2^{d_0+2}M\).
As \(r_s\) crosses a slab of width \(M/J\),
each interval edge moves by at most
\(M/(J2^{d_0+2})+1\). Use \(J=2^{\lfloor h/12\rfloor}\)
equal slabs, intersect each with \(I\), and
sandwich the moving interval by its inner and
outer constant bounds. By (4) the eligible
count at gap \(a=s'-s\) is
\[
 (M-|a|)\frac{|I|}{M}\frac{|I'|}{M}\,2^{-d_0-2}
             +O(M E_h),\qquad
 E_h=J D_h+4/J+6/M ,
\]
with absolute error at most \(M E_h\).
This includes the signed interval in \(s\) and
the shift of either endpoint. At \(d_0=h-1\)
the two centered differences are necessarily
\(\pm M/2\). Equation (3) bounds the eligible
count by two per signed gap, since the quotient
must take one of two fixed classes modulo \(4M\).

Multiply by \(2^{d_0}/M\) and divide by \(N\)
for coincidence at a uniform cell. There are
\(M/2^{d_0+1}\) positive gaps at each valuation.
The result for distinct \(s,s'\) is the product
of the means with absolute error at most
\(h E_h/4+2/M\), including the missing diagonal.
For opposite orientations the high sum has
scale two since both difference quotients are
in the same odd class modulo four. Its parity
eligibility uses the top bit of \(F(s)+M/2\bmod2M\)
on the prescribed \(r_s\) range. Each parity
half is an interval modulo \(2M\). Equation
(4) bounds its count error by \(2M D_{h+1}\).
The height shift by four preserves that parity.
Multiplying the two counts and allowing both
parity pairings gives the product rule with
error at most \(4D_h\) at the physical depths,
now including equal addresses.

All sums of up to 36 such errors below fit
\[
                 \varepsilon_h=2^{20}(h+3)^4 2^{-h/12}
                             <2^{-4600000}.                 \tag{6}
\]
For equal orientations the equal-address terms
will be accounted for separately.

### Folding the signs and branches

Put \(\delta=(-1)^h,\ t_*=\delta/3\bmod B\).
The exact conjugacy \(a_1(-v-1/3)=a_0(v)\)
gives
\[
 r^1_s=-r_s+(\delta M-1)/3-Mb_s,\qquad
 X_s^1=-X_s+b_s-t_*,\qquad b_s\in\{0,\delta\}.
\]
Call the centered ranges giving \(b_s=0,\delta\)
types A and B. The proportion of B is
\(\beta=1/3+O(1/M)\) by counting an interval.
An impulse pair at two positions is the binary
boundary of a path between them. In step \(t_*\),
use integer counts \(W(x,y)\) of edges starting
at \(x\), with the following starts for each \(s\).

* Type A has \(X_s,-X_s-t_*\).
* Type B has \(X_s-2t_*,X_s-t_*,-X_s,-X_s+t_*\).

Consequently \(Z_0(x,y)=W(x,y)+W(x-t_*,y)\bmod2\).
The mean of \(W\) is \(\lambda=(1+\beta)/2\).
For lag \(j t_*\) at \(0\le j<64\) the ordered
product moment is \(\lambda^2\) up to (6),
plus \(\lambda\) at zero or \(\beta/2\) at one.
These are the equal-address, equal-orientation
terms, obtained by comparing the listed edge
starts. Thus
\(\Pr(W\text{ odd})\ge\lambda-\lambda^2-\varepsilon_h\)
from \(1_{\rm odd}(n)\ge n-n(n-1)\).
The variance of the average of 64 consecutive
edge counts is at most
\((\lambda+\beta)/64+\varepsilon_h\).
Cantelli bounds the chance that the average
is at least one by \(9/73+O(1/M+\varepsilon_h)\).
If the first edge is odd but that average is
below one, some odd-to-even transition occurs
among the next 63 steps. By stationarity each
such transition has probability exactly half
the probability of a change. Hence
\[
 \Pr(Z_0\text{ odd})\ge
   \frac2{63}(2/9-9/73)-O(1/M+\varepsilon_h)>1/320.            \tag{7}
\]
The last inequality has slack above \(10^{-5}\)
before rounding the error bounds. The variance
calculation only needs the stated first and
second moments.

### Further lifts and actual changes

For the four signed impulses the same pair
calculation gives, at \(q=0\),
\[
   \mathbb E Z_0(Z_0-1)=1\pm\varepsilon_h,\qquad
   \mathbb E Z_0(x,y)Z_0(x,y+4)=1\pm\varepsilon_h .
\]
At lag zero the factorial moment removes the
diagonal, and the two same-orientation impulses
for the same address have a nonzero separation
of valuation zero or one. At lag four the
individual high input moves by an amount of
valuation two. This cannot equal zero or
either separation modulo \(N\).

At all larger \(B\), the same difference and
sum isometries still hold, so eligibility is
unchanged and the probability over \(y\) of
every possible pair match divides by \(2^q\).
A second factor \(2^{-q}\) comes from the
choice of \(x\). This scaling is exact, including
for the lagged moment. Thus with \(p=2^{-q}\)
the mean of \(Z_q\) is \(p\), and each displayed
moment becomes \(p^2(1\pm\varepsilon_h)\).
In particular
\[
 \begin{aligned}
 \Pr(Z_q=1)&\ge p-(1+\varepsilon_h)p^2,\\
 \Pr(Z_q(x,y)=1,\ Z_q(x,y+4)=0)
     &\ge p-2(1+\varepsilon_h)p^2 .
 \end{aligned}                                                \tag{8}
\]
Use \(n-n(n-1)-nm\) for the lower indicator
of \(n=1,m=0\). From \(q=3\) onward the second
bound exceeds \(p/2\). It is important that
the same horizontal coordinate is used in
both terms.

## From the plane to the actual rounded ellipse

### Fix the periodic data before varying the radius

Set \(R=2^\rho,\ \rho=k-h-21\), and write
\(z=(T+31/96)/M^2,\ r=\sqrt z\). At a fixed
position and slope the [packet construction](prime_norm_half_lottery_runs.md)
has
\[
 401408\cdot 2^{2k-59}\le T<434175\cdot2^{2k-59},
 \qquad 1.7R<r<1.9R .
\]
The number of equally likely starts is
\(K=2^{2k-63-b}=R^2/2^{18}\). Each step advances
\(z\) by \(1/8\). Condition on the low \(5+q\)
bits of the start. The step in \(T\) is now
\(MB\), fixing the full lifted plane, and the
step in \(z\) is \(S=4\cdot2^q\). At any one
precision the disjoint intervals \([z,z+S)\)
have total length \(K/8\) in this conditional law.

| \(h\) | \(\rho\) | \(\log_2(R/N)\) | \(q_{\max}\) |
|---:|---:|---:|---:|
| 55,365,500 | 110,730,899 | 55,365,397 | 27,682,599 |
| 83,048,009 | 83,048,390 | 379 | 90 |

In each case \(\rho-\log_2 N-2q_{\max}=199\),
and \(R/B\ge 2^{289}\) throughout.

Use scaled polar coordinates
\[
 \tau=\sqrt{6x^2+8y^2},\qquad
 (\cos\theta,\sin\theta)=(\sqrt6 x,\sqrt8 y)/\tau .
\]
Let \(u^2\in[z,z+S)\). Then \(|u-r|<1/64\).
Use a radial width \(\delta=1/32\), so every
point within \(\delta\) of \(u\) satisfies
\(|\tau-r|\le3/64\). Completing the squares
at \(t=M(y+j)+s\) gives the roots
\[
 \frac vM=-\frac{6e-1}{12M}\ \pm
 \sqrt{\frac{r^2-8(y+j+(s+3/16)/M)^2}{6}} .
\]
On \(\cos\theta>7/8\) take \(j=0\). On
\(\cos\theta>511/512\) take \(0\le j\le4\).
Both roots lie within .4 of the respective
\(\pm x\), for both branches and every \(s\).
Indeed the absolute derivatives of the square
root in radius and ordinate are
\(1/(\sqrt6\cos\theta)\) and
\(\sqrt{8/6}|\tan\theta|\) at the starting point.
They remain below .48 and .65 respectively
along the first displacement and .48 and .0735
along the second. The changes of the scaled
coordinates are at most \(3/64\) and
\(.5+3/(16M)\) or \(4.5+3/(16M)\). Their
effect on either angular ratio is below \(100/R\).
Rounding inward costs at most \(1/M\) more.
Thus the two high bins on each height are
precisely \(\{-x,x\}\). This uses the large
physical \(M\), with a rounding margin checked
separately on the small panels.

### A weighted lattice count

Choose a periodic binary function \(A(x,y)\)
of mean \(\mu\) on the fixed plane.

* At \(q=0\) use the odd-count indicator and
  at \(q=1,2\) the singleton indicator. By
  (7) and (8), \(\mu\ge 2^{-q}/512\).
* At \(q\ge3\) use the simultaneous singleton
  and lag-four zero in (8), with
  \(\mu\ge 2^{-q}/2\).

For the first case take \((a,n)=(7/8,9)\)
and for the second \((511/512,1023)\). Put
\[
 P(\theta)=(\cos\theta-a)((1+\cos\theta)/2)^n .
\]
Its Fourier coefficients have absolute sum at
most two. The constant coefficient is
\(\binom{2n}n4^{-n}(n/(n+1)-a)\), respectively
greater than \(2^{-8}\) and \(2^{-16}\).
Let \(w\) be the eightfold convolution of
the uniform probability density on
\([-1/8,1/8]\). Its support is \([-1,1]\),
its supremum at most four, and its transform
is \(\operatorname{sinc}(\xi/4)^8\), with
\(\operatorname{sinc}(v)=\sin(\pi v)/(\pi v)\).
Use the detector
\[
  \mathcal S(u)=\sum_{(x,y)\in\mathbb Z^2}
       A(x,y)\sqrt{R/\tau}\,P(\theta) w((\tau-u)/\delta).
                                                               \tag{9}
\]
Set terms outside the annulus to zero. Each
positive term is at most eight. There is at
most one positive term at each \(y\), since on
the positive sector \(\partial_x\tau=\sqrt6\cos\theta>2\).
The zero frequency in Poisson summation is
\[
 m(u)=\frac{2\pi}{\sqrt{48}}\mu\,\overline P
       \int \sqrt{R\tau}\,w((\tau-u)/\delta)\,d\tau .
\]
Here \(\overline P\) is the constant coefficient.
Since \(\tau>R\), this exceeds
\(\mu R\delta/2^9\) and \(\mu R\delta/2^{17}\)
in the two respective cases.

### Oscillatory terms and explicit errors

Use the normalized discrete Fourier coefficients
of \(A\), choosing the positive sign in their
exponential. Parseval gives
\(\sum_{\bmod B}|\widehat A|^2=\mu\).
Poisson summation on each residue class gives
a dual vector \(\xi=(i/\sqrt6,j/\sqrt8)/B\)
with coefficient \(\widehat A(i,j)/\sqrt{48}\).
Write \(t=|\xi|\) and \(\alpha=\arg\xi\).
A spatial shift in the lattice contributes a
unit complex phase. The radial factor in (9)
makes the leading angular integral especially
simple. For \(0<t<R\) the two leading waves
together are
\[
 \frac{\widehat A(i,j)}{\sqrt{48}}\,\delta\sqrt{R/t}\,
 \widehat w(\delta t)
 \left[e^{i\pi/4-2\pi iut}P(\alpha)
      +e^{-i\pi/4+2\pi iut}P(\alpha+\pi)\right].              \tag{10}
\]
In particular each amplitude is at most
\(2\delta\sqrt{R/t}\,|\widehat A|\min(1,(64/t)^8)\).

For details, angular mode \(m\) gives
\(2\pi(-i)^m e^{im\alpha}J_m(2\pi\tau t)\).
With \(D_m(v)=\sqrt{\pi v/2}J_m(v)\),
\[
 D_m''+D_m=(m^2-1/4)D_m/v^2 .
\]
Use the usual fixed-order cosine asymptotic
and its derivative at infinity. Variation of
constants bounds the supremum on \([v,\infty)\)
by one plus \((m^2+1)/v\) times that supremum.
For \(v\ge2(m^2+1)\) the supremum is at most
two and the error from the leading cosine is
at most \(2(m^2+1)/v\). Here \(|m|\le1024\)
and \(t\ge1/(\sqrt8 B)\). Inserting the cosine
gives (10), with absolute error per vector below
\[
  2^{26}\delta R^{-1/2}|\widehat A|\,t^{-3/2}.
\]

For \(U\le t<2U,\ BU\ge1/4\), there are at most
\(256(BU)^2\) vectors. Counting copies of each
residue gives squared coefficient sum at most
\(256(1+U)^2\mu\). Cauchy bounds the absolute
coefficient sum by \(256BU(1+U)\sqrt\mu\).
Sum the dyadic errors up to \(R\), using
\(\sum(U^{-1/2}+U^{1/2})\le16\sqrt R\).
Their total is below \(2^{40}\delta B\sqrt\mu\).

For the rest, integrate eight times along the
dual direction, allowing a measure in the last
derivative. The variation of \(w^{(j)}\) is
at most \(8^j\) for \(0\le j\le8\), by
differentiating separate convolution factors.
In polar coordinates a directional derivative
is a sum of a radial derivative times a cosine
and an angular derivative times a sine divided
by the radius. At step \(j<8\) the angular
degree is at most \(1024+j\) and the absolute
inverse power in the amplitude at most \(j+1/2\).
Including the choice of differentiating the
bump costs below \(2^{11}\) per step in the
sum of coefficient magnitudes, with bump
derivatives charged separately. The integrated
variation is below \(2^{125}R\delta\,\delta^{-8}\)
including polar area. This also gives absolute
summability for Poisson inversion. The tail
\(t\ge R\) is below
\(2^{136}R\delta\,\delta^{-8}B^2/R^6\)
by summing \(t^{-8}\) in dyadic annuli. Together
the two errors are smaller than \(\mu R\delta/2^{19}\),
since \(B/(\mu R)\le2^{-198}\).

### Keep the dependence on the mask density

Group the signed frequencies of (10) in
intervals of length \(1/R\). Write \(L_j\)
for the sum of absolute amplitudes in bin \(j\).
On \([1.5R,2R]\) majorize the integration
weight by a triangle of height two, center
\(1.75R\) and radius \(R/2\). With measure
\(du/R\) its transform is bounded by
\(\min(1,(R\Delta)^{-2})\) at difference
\(\Delta\). The same and adjacent bins cost
at most three in each row, and the other bins
at most \(2\sum_{l\ge1}l^{-2}\). Thus the
normalized integral of the squared wave sum is
at most \(16\sum_j L_j^2\).

Each bin has at most \(512Bt\) vectors for
any included magnitude \(t\). After scaling
by \(B\), pack their disjoint fundamental
rectangles of area \(1/\sqrt{48}\) and radius
less than .28 into the annulus \(Bt\pm.3\).
Here \(Bt\ge1/\sqrt8\). Similarly for any one
residue the number of its copies through
radius \(v\) is at most \(\pi\sqrt{48}(v+.28)^2\).
Consequently the sum over these copies of
\(\min(1,(64/t)^{16})\) is below \(2^{19}\),
counting through 128 and then doubling the
radius. By Cauchy within each bin and Parseval,
\[
 \frac1R\int_{1.5R}^{2R}|\text{wave sum}|^2du
 \le 16\cdot512\cdot8\cdot2^{19}\delta^2 RB\mu
 =2^{35}\delta^2 RB\mu .                                    \tag{11}
\]
The eight includes both signs and the squared
amplitude factor. Bounding each coefficient
individually by the mean would lose the benefit
of this estimate.

If (9) is below half its main term, the wave
magnitude exceeds \(\mu R\delta/2^{19}\).
If the anchor has too few actual heights,
this must happen **throughout** its interval
of length \(S\) in squared radius, since the
geometric inclusion holds for every \(u\)
there. The change \(d(u^2)=2u\,du\le4R\,du\)
and total length \(K/8\) cost at most \(2^{23}\)
on top of (11) and the squared threshold.
Hence the probability of fewer than
\[
                         R\,2^{-q-27}                       \tag{12}
\]
distinct detected heights is at most
\(2^{100}B/(\mu R)\). The threshold follows
by dividing half the corresponding main term
by eight. The bound is uniform in the
conditioned low word, position and slope.

For \(q\ge3\) sum this failure probability
over the precisions by a geometric series with
ratio four, costing less than twice the last
term. There are fewer than \(2^{26}\) positions
across both packets. The resulting exponent is
at most \(100+1+26+1-199=-71\).
The three earlier levels together cost less
than \(2^{-230}\) by \(R/N\ge2^{379}\).
This proves the stated joint \(2^{-65}\)
allowance for either proof plan. No independent
sampling of heights or positions is assumed.

## Even matching individual real bins

A match elsewhere could undo a local odd answer.
For each height take every high cell in the
rounded intervals of either branch, including
the partial blocks. Adjoin the reflections
\((-x,y)\). Count a coordinate only once.
Allow arbitrary translations by multiples of
\(c=B/2\) separately in each direction when
looking for possible matches. This includes
ordinary duplicates, sign exchange and the
simultaneous half-period translation from the
child identity. Independent half shifts need
not preserve the answer. They enlarge the
set we discard.

Every cell has \(|\tau-r|\le5\). Indeed a
continuous root between the two extremal
degrees comes within one integer of a value
in its bin. After completing the squares the
coordinate errors are bounded by \(1/2+2/M\)
and \(1/2+1/M\). Reflection preserves \(\tau\).
Surround the scaled lattice points by their
disjoint centered rectangles of area \(\sqrt{48}\)
and radius \(\sqrt{14}/2\). Each fits inside the
annulus of half-width eight about \(r\).
For a nonzero translation of length
\[
 \lambda=c\sqrt{6j^2+8l^2}\le2r+16,\qquad D=R/c,
\]
the number of pairs times \(\sqrt{48}\) is at
most the intersection area of that annulus
with its translate.

Take coordinates \(u,v\) parallel and transverse
to the shift, measured from the first center.
Subtracting the squared radii gives
\(|u-\lambda/2|\le16r/\lambda\).
At a given \(u\), the allowed \(v^2\) interval
has length at most \(32r\).

* For \(\lambda\le r\) we have \(|v|\ge r/2\)
  at the physical scales, so the total transverse
  length is at most 64. The area is at most
  \(2048r/\lambda\).
* For \(\lambda>r\) the area is at most
  \(32\cdot2\sqrt{32r}\le512\sqrt R\).
  If \(g=2r-\lambda\ge512\), then
  \(v^2\ge(r-8)^2-(r-g/2+16)^2\ge rg/4\),
  improving the area bound to \(2048\sqrt{r/g}\).

For \(\lambda\le r\) the shell
\(nc\le\lambda<(n+1)c\) contains at most
\(9n\) shifts by packing disjoint unit disks
after dividing by \(c\). For \(\lambda>r\)
each shell of width \(c+16\) contains at most
\(32D\) by the same area calculation. Summing
the first bound and then the second for
\(mc\le g<(m+1)c,\ m\ge1\), using
\(\sum_{m\le2D}\sqrt{D/m}\le3D\), costs
below \(2^{20}D^2\) pairs altogether.
For \(2^{80}\le g<c\) the contribution is
at most \(2^{-23}D\sqrt R\).

In the remaining shell \(-16\le g<2^{80}\)
the integer \(n=3j^2+4l^2=\lambda^2/(2c^2)\)
is within \(2^{84}R/c^2<1/2\) of \(2r^2/c^2\).
There is at most one such \(n\). The Eisenstein
norm count below gives at most six times the
divisor count of \(n\) representations. For
primes \(p\ge16\) use \(a+1\le p^{a/4}\).
For the six smaller primes use
\(a+1\le4p^{a/4}\). Since \(n<8D^2\) there
are fewer than \(2^{16}\sqrt D\) shifts here.
Thus the total ordered pairs are below
\[
             2^{20}D^2+2^{-23}D\sqrt R+2^{25}\sqrt{DR}.          \tag{13}
\]
Relative to (12) the three terms are at most
\(2^{-56},2^{-47},2^{-100}\), since
\(\rho-2\log_2 N\le-105\) and \(D\ge2^{290}\).
This accounts even for matches with cells
inside longer intervals. It also permits
discarding any five-height witness touched
by a match, at a cost of at most five starts
per affected height.

At \(q_{\max}-26\) the exponent of (12) is
83,048,299, and it increases at earlier levels.
At \(q_{\max}\) it is 83,048,273. Each surviving
five-height witness starts with a singleton
and ends with zero, so somewhere inside is
an adjacent change. Each change can serve at
most four starts. Equations (12) and (13)
give the two counts in the result. The
[divisor bound for the actual sites](prime_norm_half_lottery_carries.md)
is below \(2^{k/4+1024}\). Thus even at the
last depth nearly all singleton candidates
still fail integer substitution. These results
price algorithms that visit the surviving
bins or the individual runs of constant parity.
They leave open a direct sum that never visits
those objects.

## How much does the geometry reveal?

### A complete upper profile

Fix the position, slope and one branch. For
each positive high column \(x\), give the largest
positive \(y\) for which the rectangle contains
an integer point **inside or on** the ellipse,
with zero for none. This is the inverse of the
positive outer boundary. In the first quadrant
the left and lower ends of the two blocks
minimize the degree. Thus the exact threshold
for \(x,y\ge1\) is
\[
 6(x+\xi)^2+8(y+\eta)^2\le z,\qquad
 \xi=-1/2+(6e-1)/(12M),\quad\eta=-1/2+3/(16M).
                                                               \tag{14}
\]
The complete profile changes monotonically
whenever a threshold is crossed.

Put \(L=2^{125}\). Except with probability
below \(2^{-68}\) there is a threshold in
**each** of \((z-L,z)\) and \((z,z+L)\).
Then the full profile and 128 low start bits
determine the start uniquely, since a change
preserving those bits moves \(z\) by at least
\(L\). The individual strike residues for
primes 5 through 131 would also suffice in
place of the low bits, since their product has
166 bits and the label step is invertible
modulo each. A list of strike flags need not
supply those residues.

To prove the threshold estimate use the
shifted lattice in (14) and (9) with \(A=1\),
period one, \(\delta=L/(32R)\) and
\[
      v=(\cos\theta+\sin\theta)/\sqrt2,\qquad
      P=(v-3/4)(1+v)^4 .
\]
The positive region is strictly inside the
first quadrant. The angular mean is \(7/32\)
and the Fourier absolute sum is four, by
expansion before rotating the angle. For each
side use \(u^2\in z\pm L/2+[0,1/8)\). The
annulus lies strictly inside that side's open
interval in squared radius since
\(2u\delta+\delta^2<L/4\). Absence of a
threshold implies \(\mathcal S(u)\le0\)
throughout this window. The main term exceeds
\[
       m_0=(2\pi/\sqrt{48})(7/32)R\delta>R\delta/16.
\]
As the start varies these windows tile a
single interval in \(u\) of length
\(R/2^{23}\le\omega\le R/2^{22}\) on each side.

Here \(t=\sqrt{n/24}\) with \(n=4i^2+3j^2\).
Use (10) through \(t=R^2\). The angular degree
is five, so the same eight directional derivatives
cost at most \(24\) per step before the bump
variation. The integrated variation is below
\(2^{75}R\delta\,\delta^{-8}\). Thus the tail
is below \(2^{85}R\delta\,\delta^{-8}R^{-12}<1/4\).
The Bessel error is bounded per vector by
\(2^{14}\delta R^{-1/2}t^{-3/2}\). The same
annular lattice count gives total error below
\(2^{25}\delta\sqrt R<1/4\). After normalizing
by \(m_0\), each leading amplitude per sign is
at most
\[
   \frac4{2\pi(7/32)}(Rt)^{-1/2}\min(1,(A_*/t)^8),
      \qquad A_*=2/\delta=64R/L .
\]

Bound the multiplicity \(r(n)\) of each norm
by \(6\rho_E(n)\), with
\(\rho_E(n)=\sum_{d\mid n}\chi_{-3}(d)\).
Indeed \(2i+j\sqrt{-3}\) lies in the Eisenstein
integers. Unique factorization there gives six
units, one choice at the ramified prime, one
at an inert prime of even exponent and none at
odd exponent, and \(a+1\) at a split prime of
exponent \(a\). Summing the character against
\(\lfloor X/d\rfloor\) gives
\(\sum_{n\le X}\rho_E(n)\le X\) by the alternating
nonzero signs. Coefficientwise
\(\rho_E^2\le\rho_E*\rho_E\) for Dirichlet
convolution, since at split primes
\((a+1)^2\le\binom{a+3}3\) and the other
prime powers satisfy the same comparison.
Consequently
\[
 \sum_{n\le X}r(n)^2\le36X(1+\log X),\qquad
 \sum_{t\le U}\frac{r(n)^2}{t}
       \le1728 U(1+\log(24U^2))
\]
by partial summation in the second bound.
The squared amplitude constant for both signs
together is below 18. Grouping identical
frequencies before squaring therefore costs
at most \(2^{44}U/R\) for \(1\le U\le R^2\)
before the decay factor, since \(18\cdot1728<2^{15}\)
and \(1+\log(200R^4)<2^{29}\).

Distinct signed frequencies through \(U\)
are spaced by at least \(1/(48U)\), with at
most \(48U^2\) values. Integrating the squared
sum over the interval of length \(\omega\)
and bounding off-diagonal rows by the harmonic
sum gives mean-square multiplier at most
\[
             1+96U(1+\log(200U^2))/\omega .
\]
Use the band \(t<2A_*\), then
\(2^j A_*\le t<2^{j+1}A_*\) for \(j\ge1\).
With \(U=\min(2^{j+1}A_*,R^2)\) the multiplier
is at most \(1+2^{66+j}/L\le2^{j+1}\).
The normalized root mean square of each band
is at most \(\sqrt{2^{52}/L}\,2^{-7j}\),
including \(j=0\). The triangle inequality
gives total mean square below \(2^{53}/L\).
After the two absolute errors, a miss requires
a wave of at least half the normalized main
lower bound. Its relative measure is below
\(2^{55}/L\). Converting to the discrete starts
costs at most \(32R\omega/K\le2\), and taking
both sides costs another two. This proves
\(2^{57}/L=2^{-68}\) as an upper bound at
the chosen position. Reading the entire
profile would itself require order \(R\)
scalar outputs.

### Sparse scalar access

Give a selector both slopes, independent coins,
the low 20 million bits of both starts, and the
starts modulo \(W=\prod_{5\le p\le X,\ p\ {\rm prime}}p\)
for \(X=2^{22}+1\). Also give the proof-distance
pass flags of every label. A scalar probe specifies
a packet, row, slot, branch, axis, high column,
one of its integer edges or center, and a root
sign. Return the rounded high bin on the other
axis, with a missing-root symbol. Include the
inverse with axes exchanged and the positive
outer boundary in (14). A probe uses a specified
fixed ordinate. A moving real input or the raw
unrounded root would convey different information.

Write \(A_0=\log_2 K=2\rho-18\) here. The
[screen bound](prime_norm_half_lottery_trace.md)
is \(\log_2W<8388631\). The proof cofactor
\((\ell+1)/2^d\) moves by six per start.
Testing its distance from \(2^d\mathbb Z\)
against a fixed cutoff makes at most
\(12K/2^d+4\) cuts per position, below
\(2^{30}(1+K/2^d)\) in total per packet.
These cuts fit in both counts below, since
\(A_0-d=\rho-120\) in the shallow plan
and 743 in the deep plan. Take those cuts
before choosing probes. In each interval all
the flags are fixed.

* **Fixed list.** A single fixed query is
  monotone after its domain boundary and has
  fewer than \(4R\) changes over the full start
  range. For a menu of at most \(2^{128}\)
  probes fixed from slopes, coins and the given
  residues, the joint refinement has at most
  \(2^{\rho+132}\) intervals per anchor. The
  selector may use the flags in reading this
  common menu across all flag intervals.
* **Adaptive queries.** Precut the scaled
  squared radius in steps \(H=2^{\lceil\rho/2\rceil}\).
  Include domain boundaries and all transitions
  for absolute output bins through \(H+2\)
  of every possible probe. There are fewer than
  \(2^{25}\) positions per packet, two branches,
  two axes, two signs, three column choices of
  edge or center and fewer than \(4R\) relevant
  columns per axis. Each has at most \(2H+10\)
  such transitions. The coarse grid, these
  transitions and the flags give fewer than
  \(2^{\lceil3\rho/2\rceil+40}\) intervals.
  On a remaining large-output component the
  absolute shifted root exceeds \(H\), so
  changing the squared radius by \(H\) moves
  it by less than one bin, by rationalizing
  the square root. A chosen query therefore
  splits a current cell in at most two. A
  million adaptive scalar probes add at most
  one million bits to the interval count.

Condition on both sets of residues, the slopes
and the coins. Each start is uniform on a
progression of length at least \(2^{A_0-20000000-8388631-1}\).
Refine by the auxiliary cuts even if the
selector does not see them. For a fixed value
of the other anchor, if the log interval count
is bounded by \(m\), discard cells with fewer
than \(2^J\) progression entries, where
\[
              J=A_0-20000000-8388631-1-m-66.
\]
This costs at most \(2^{-66}\) per anchor.
Adaptive transcripts with these cuts describe
rectangles on the two progressions, since
each answer tests one coordinate. A union
over short sides costs at most \(2^{-65}\).
Conditioning on a remaining rectangle and the
proposal fixes one progression of labels
with step \(6\cdot2^{d+20000000}W\).

Use the [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
and the [Rosser–Schoenfeld product estimate](https://doi.org/10.1215/ijm/1255631807)
as in the [earlier selection calculation](prime_norm_half_lottery_balls.md).
For a nonunit class there is no prime at these
sizes. For either selected packet the unconditional
ceiling including the exceptional cells is
\[
 \frac{2\cdot1.782\log X(1+1/(2\log^2 X))}{J\log 2}+2^{-65}.
\]

| Plan and access | \(m\) | \(J\) | Upper chance per proposal | Proposals needed for 50% |
|---|---:|---:|---:|---:|
| Shallow fixed | 110,731,031 | 82,342,051 | \(9.542706\cdot10^{-7}\) | 523,961 |
| Shallow adaptive | 167,096,389 | 25,976,693 | \(3.024889\cdot10^{-6}\) | 165,296 |
| Deep fixed | 83,048,522 | 54,659,542 | \(1.437565\cdot10^{-6}\) | 347,811 |
| Deep adaptive | 125,572,625 | 12,135,439 | \(6.474970\cdot10^{-6}\) | 77,221 |

The last column uses the unrounded ceiling
and the union bound along the all-failure
path when the only further response is a
binary success flag. These counts assume free
access to the observations and perfect tests.

There is a parity obstruction too. At a fixed
position and slope, under Dirichlet GRH there
are more than \(K/2^{27}\) proof-eligible
prime starts. Some occur on long cells, by
the short-side bound averaged over the initial
observations. On such a progression require
\(\ell=p\bmod p^2\) for each of the two known
primes \(2^{31}-1\) and \(2^{61}-1\).
Both are coprime to the progression step and
their squared product is less than \(2^{184}\).
The Chinese remainder theorem therefore gives
a composite in the same cell, preserving all
observations including the distance flags.
Its two valuation-one factors force an even
[signed count](prime_norm_half_lottery_trace.md),
whereas the prime has odd count. The composite
construction itself is unconditional. The
selection and collision statements apply
only to these observations. The actual search
can access all input bits.

## Checks and compute

[Replay script](prime_norm_half_lottery_plateaus.py),
seed 174 for planted sites. Run from the project
root on the Apple M4.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_plateaus.py
~~~

All 147 signed sites on 110 distinct targets
were recovered on every panel after integer
substitution. The signed sets matched direct
enumeration, and the totals per target agreed
with the positive norm check. The table lists
the intermediate candidates and the number of
targets whose parity would have been wrong
if stopping at that level.

| \(h\) | Candidates at \(q=0,1,2,5\) | Wrong parities at \(q=0,1,2,5\) |
|---:|---:|---:|
| 1 | 3,377 / 1,682 / 901 / 209 | 50 / 41 / 20 / 12 |
| 2 | 1,968 / 1,020 / 569 / 177 | 35 / 25 / 20 / 10 |
| 3 | 1,125 / 597 / 363 / 157 | 26 / 24 / 16 / 4 |
| 4 | 606 / 358 / 227 / 147 | 19 / 21 / 12 / 0 |
| 5 | 362 / 233 / 182 / 147 | 13 / 14 / 9 / 0 |

* All 750,800 endpoint bit evaluations and
  1,440 modular interval examples agreed with
  the integer counts. The table evaluates
  roots directly at every requested precision.
  The curvature formula through \(q=h\) was
  checked separately on 82,432 lifts with
  15,424 second differences, 432 affine parts,
  16 joint fits and 600 mixed secant and
  curvature checks through 120 bits.
* Against an independent complete inverse
  permutation, all 349,184 folded edge cells
  matched. Both unnormalized pair sums were
  invariant under the three doublings, as
  predicted by the factor \(2^{-2q}\) for the
  normalized moments. Of 7,332,864 parent
  cells, 1,004,416 needed a nonzero new bit
  at the first child. The four child counts
  satisfied the exact shift and splitting rules.
* The exact radial check covered 110,058 signed
  real cells. There were 1,554 stable detector
  observations, 432 odd, of which 410 remained
  after XOR of exact ordered duplicates in
  the sector. The 66 ordered pairs bound the
  loss. Among 138 stable narrow observations
  there were 16 singleton-to-empty witnesses.
  Under the enlarged half-period and reflection
  test against **all** heights, 81 odd heights
  and two whole witnesses were free of even
  a possible match elsewhere. These toy scales
  have far more repeats than (13) permits at
  the two physical splits. All 36 failures
  of the rounding margin occurred at \(M=4\).
  No failure occurred at \(8,16,32\) on this
  panel. The proof uses its explicit margin.
* In a separate small implementation, a
  prime-researcher enumerated the integer second
  coordinates in each block, rounded both roots
  separately and filled their high intervals.
  At \(R=64,256,1024,\ M=4,8,32,\ T=(7RM/4)^2\)
  or that value plus 23, the 41,072 signed
  cells had maximum radial error below 2.261.
  Across \(q=0,1\) the 336,100 ordered distinct
  pairs coinciding modulo \(B\) used 75,492
  occupied directed translations across panels.
  The largest ratio of observed pair area to
  the applicable intersection bound was below
  .029. This separate check used the full period.
* The full upper profile changed exactly at the
  predicted thresholds in all 5,376 observations.
  At 0, 2, 4 and 8 low bits the numbers of
  observations sharing their profile and bits
  with another start were 5,375, 5,356, 5,067
  and 32. All 36 fixed menus and 72 levels
  of binary adaptive bisection agreed with
  their interval bounds. The general adaptive
  scalar count is an analytic bound.
* In 24 numerical radial comparisons the first
  run gave a maximum difference of 11.83246.
  The direct bump used half the width of the
  dual bump. After matching the widths, the
  maximum absolute difference was .206687.
  These are leading-wave diagnostics through
  frequency six with the zero wave evaluated
  at the central radius. The proof uses the
  integral for the zero wave and explicit
  tail bounds. All 4,096 norm, divisor-square
  and partial-sum checks passed.
* Five timed low-priority local runs including
  development used **8.45 CPU seconds**, 16.59
  summed wall seconds and 142,999,552 bytes
  peak RSS. The last full replay took 3.51 CPU
  and 10.88 wall seconds with 119,898,112 bytes
  peak RSS. The separate small in-memory review
  was outside those process timings. No GPU
  or cloud search was run.

## Discovery model and decision

Keep the [two independent packets](prime_norm_half_lottery_runs.md)
of 1,024 rows by 32,767 distinct positions
each. Each start and slope is drawn uniformly,
with zero prior exclusions. Packets may overlap.
The [optional screen](prime_norm_half_lottery_sharing.md)
charges prime generation through \(2^{22}+1\),
reductions, 2,048 row starts per prime and
all strikes. Under Dirichlet GRH each position
at fixed slope has more than \(2^{221461753}\)
or \(2^{166096735}\) eligible prime starts.
The conditional success floors .52667404 and
.52470821 require the entire exact acquisition
in budget. The height calculation supplies
no measured prime enrichment.

Charge 110,730,897 or 83,048,388 input bytes
at 16–80 seconds per 41,524,201 bytes rounded
up, 10,800 seconds of setup, four .001-second
actions per position, a reusable 4,194,176-byte
bitmap, selection, output, 75 reserve days,
one deterministic proof and independent signed
replay. Each of the two proof paths uses
553,654,609 or 498,289,591 squares and 996,578,221
or 830,483,167 linear operations at .0066899224
and 0–.001 T4 seconds. The remaining acquisition
allowance is 15,375,589–17,368,916 or
16,448,608–18,109,703 seconds, including
preparation, lifting, endpoint location,
screening, memory, exact residuals, retries
and handoffs. Even at one visit per surviving
change the counts above exceed the allowance
by many orders of magnitude.

The [direct estimate](prime_near_precision.md)
is **139,017–159,354 years for 50%** on one
M4 thread plus one T4 at pilot prices, assuming
independent prime indicators on the final list.
The 75-day reserve and independent replay are
included. The range reflects two operation
prices. There is no qualifying discovery.

The December 20 [EFF award listing](https://www.eff.org/awards/coop)
and [official rules](https://www.eff.org/awards/coop/rules)
review is recorded in the [earlier note](prime_norm_half_lottery_balls.md).
The $150,000 tier covers at least 100 million
digits. Priority requires the earliest verifiable
UTC deterministic proof of a distinct integer.
A claim needs open methods and code, unrestricted
redistribution, hardware and timing records,
independent checking and the published citation
from an EFF-approved refereed review process.

**Next experiment.** Evaluate one scalar parity
against the entire rounded boundary. Compare
a signed sum of complete periodic waves with
moving a finite difference from the impulse
plane onto the real boundary before summing.
Use the actual conic intercepts, rotations
and offsets. Test whether the paired expression
can be propagated to the next bit exactly
without visiting individual height changes.
Check integer counts before reducing modulo
two, price any denominators and all omitted
waves, and seek equal summaries with divergent
lifted answers on complete small instances.
