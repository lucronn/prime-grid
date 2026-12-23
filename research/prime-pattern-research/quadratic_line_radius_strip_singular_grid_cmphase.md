# The two scale phases and their cancellation at even group slots

## Protocol · 2026-12-19

In the [quotient pilot](quadratic_line_radius_strip_singular_grid_cmnextdigits.md),
the first fourteen digits of \(E_8(0)\) and \(E_{32}(0)\)
agree, unlike those at gaps four and sixteen. The change
from gap eight to sixteen at starts zero through three
agrees exactly with the first fourteen digits of
\(z^2(1+z)(1/z+\gamma_i'/\gamma_i)\). This prediction
came from separating the two ordinary branch residuals
of an interior scale. Test it on a full set of sixteen
small starts and compare the two actual branch conditions
through exponent \(m\) at ratios \(m=16,\ldots,512\).
Also test the effect after summing the roots and taking
a group slot. Require agreement on even and odd addresses,
including nonunit overshoots at composite lengths.
Use \(n=7,9\), then \(11,13\), with a separate check
on the two production exponents after removing their
common initial power of \(z\). Include controls dropping
the logarithmic derivative or the \(1/z\) term. Reject
on a single mismatch in the stated range. No candidate
powers, training, GPU or cloud.

## Uniform phase law

Put \(Y=1+z,\ B=1+z+z^3,\ G_i=B^{-i}\gamma_i\).
Use the [normalized spectral roots](quadratic_line_radius_strip_singular_grid_cmslope.md)
and their continuous extension to two-adic integer
indices by the dyadic shift theorem. Write
\[
 E_L(i)=z^{2-4L}(G_{i+L}/G_i+1),\qquad
 D_i=z^2Y(1/z+\gamma_i'/\gamma_i).
\]
Here a prime denotes formal differentiation in \(z\).
For each fixed precision \(h\), for all sufficiently
large dyadic \(L\), **uniformly in \(i\)**,
\[
              E_{2L}(i)+E_L(i)=D_i\bmod z^h .                \tag{1}
\]
In particular the two subsequences indexed by the parity
of \(\log_2 L\) converge. Their difference is entirely
determined by the first derivative of the original
eigenvalue. Another consequence of the proof is that,
at each such precision, the index period of \(E_L\)
divides a power of two of size \(O(h+1)\). The threshold
on \(L\) in (1) is eventual. No rate of convergence
uniform in a growing output precision is used.

## From a whole tail to a single even slot

For odd \(n\ge3\) and dyadic \(L\ge4\), write
\[
 L_i(z)=\sum_{j\ge0} z^{(2j+1)n}
                   \operatorname{Tr}_{4/2}(\gamma_{i+j}^n),
 \qquad
 W_{i,L}=z^{-4L}\big(B^{-nL}L_{i+L}+L_i\big).
\]
For integral starts these are the actual
[determinant cuts](quadratic_line_radius_strip_singular_grid_cmcutpair.md).
The first possible order of \(W_{i,L}\) is \(n-2\).
Equation (1) gives, at every fixed precision as \(L\)
increases,
\[
                W_{i,2L}+W_{i,L}\longrightarrow Y L_i'.      \tag{2}
\]
Indeed the first variation of an odd power uses the
same quotient error, and its square has order at least
\(8L-4\) before division by \(z^{4L}\). In the derivative
of each summand the initial odd exponent contributes
\(1/z\). The trace commutes with multiplication by
binary series and with differentiation. More precisely
working modulo \(z^h\) in (1) gives precision at least
\(n+h-2\) in (2) for sufficiently large \(L\).

For an overshoot \(0\le x<n\), \(\xi=x/n\), put
\(F_x=z^{2x} L_\xi\), the
[fixed rational-index series](quadratic_line_radius_strip_singular_grid_cmrays.md).
Indeed \((1+z)^{n\xi}=(1+z)^x\) cancels the earlier
group translation. At every fixed dyadic width \(D\ge2\)
and every slot \(r\bmod D\), (2) implies
\[
 \boxed{\displaystyle
 [Y^r]\, z^{2x}(W_{\xi,2L}+W_{\xi,L})
     =(r\bmod2)[Y^r]F_x\quad\bmod Y^D+1}                       \tag{3}
\]
for all sufficiently large \(L\). The operator
\(Y\partial_Y=Y\partial_z\) descends to the cyclic
quotient since \(D\) is even, and kills the derivative
of \(z^{2x}\). Thus **the normalized differences
converge without alternating at every even slot**.
This includes the actual requested addresses. The
odd slots retain the bit of the original series.
The normalization precedes the cyclic reduction.
One cannot divide by \(z^{4L}\) within that quotient.

## Proof of the uniform law

Use the homogeneous polynomial equations and explicit
multiplier \(J\) of the [four-block proof](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
and the derivative expansion of the
[secant proof](quadratic_line_radius_strip_singular_grid_cmsecant.md).
Write \(T=X(1+X),\ I=i+L,\ N=4L,\ y=B^L,\ u=\gamma_i\).
Use \(P=P_i\) for the normalized old input vector.
Its coefficient at \(X^b\) has order at least
\(\max(0,b-2i)\). Write \(H_0,H_1\) for the affine
and other branch outputs, interleaved via \(H_0+H_1,H_1\)
in columns \(2j,2j+1\). At \(I\) a discrepancy
in the output of column \(b\) gains delay
\((d_b-2I-1)_+\), and one in its input gains
\((2I+1-d_b)_+\), with \(d_b=2\lceil b/2\rceil\).
All statements about ignored residuals below use
these scaled equations.

Take a power of two \(R\) with \(16(h+4)\le R<32(h+4)\).
It suffices to keep the equations through \(N+h\)
because solving the central scalar costs one digit.
Choose \(L\) large compared with \(R\).
An interior scale means a dyadic \(r\) with
\[
             R\le r\le L/16,\qquad m=L/r,\quad H=X^r .
\]
The key step is to show that **each such scale acts
as the same perturbation of the affine branch**.

### The residual at one interior scale

Use \(\sigma f(H)=f(1+H)\), the polynomials \(A_m,B_m\)
of (5) of the four-block proof and Hasse derivatives
in \(H\). For \(Z=z^2,\ v=Z^r\), the odd branch
identity at this scale uses
\[
 \begin{aligned}
 H_1(D(X^r)P)={}&D((1+H)(1+v+v^2+v^3))H_1(P)\\
        &+Z^{3r-1}D'(1+H)\mathcal D(P)
           \pmod {z^{6r+h+1}},
 \end{aligned}                                                \tag{4}
\]
where \(\mathcal D(X^j)=(j\bmod2)
(H_1(X^{j-1})+Z H_1(X^j))\), zero at \(j=0\).
For clarity on the extra precision, the sole positive
Mahler term in the kernel ratio with excess below
\(5r-1\) is \(xZ^{4r}\). The next contribution
from multiplying by the constant ratio costs another
\(r\), higher Mahler indices have excess at least
\(16r-2\), and two first-order factors at least
\(8r-2\). Applying differences and scaling subtracts
\(r\) from these excesses. The constant ratio uses
the same exponents \(7r,r\bmod8r\) as the secant proof.
Terms past \(v^3\) in the multiplier therefore start
at \(Z^{4r}\). Iteration on monomials is valid since
\(\mathcal D(X^rP)=(1+H)\mathcal D(P)\bmod Z^r\),
by its displayed formula. In the affine branch the
corresponding argument is \(H+Z^{3r}H^4\bmod Z^{4r}\).
The derivative terms from (4) are still a telescoping
sum of the \(A_m'\) times the **same entire**
\(\mathcal D(P)\), so only the two endpoints of
the interval survive. Contributions from \(B_m'\)
in that derivative term have an extra \(2r\) powers
of \(z\). The ordinary terms below \(N\) still cancel
by the multiplier induction, leaving the five terms
in (5) of the secant proof, now multiplying the full
branch outputs through the required fixed precision.

For the input mismatch use the two pairs of deficit
and offset in the four-block proof. Positive deficits
cancel down to the fixed final list. Negative deficits
at an interior scale cost at least \(N+r\). At zero
deficit the two negative offsets are \(-6r,-4r\),
from the coefficients at \(2m-6,2m-4\) of \(A_m,B_m\)
respectively, both one. They are even input shifts.
Converting them to common output multipliers by the
old homogeneous equations gives
\(z^N V,\ V=H^{m-3}+H^{m-2}\). The two positive
offsets \(6r,4r\) give the high inputs removed by
adding \(z^N P_*P\) to the trial vector, with
\(P_*=H^{2m+6}+H^{2m+4}\). The factor \(y^{\pm1}\)
is one at these relative precisions. Thus, leaving
the telescoping derivative at its endpoints, the
two residuals are \(z^N C_e(H)H_e(P)\), with
\[
 \begin{aligned}
 C_0&=H^4 A_m'+P_*+V,\\
 C_1&=\sigma\big(HA_m'+H^3 A_m^{[3]}+
                        HB_m'+H^2 B_m^{[2]}+P_*\big)+V.
 \end{aligned}                                                \tag{5}
\]

### Eliminating the two ordinary multipliers

The three functionals \([H^0],[H^m],\sum_{j<m}[H^j]\)
give respectively
\[
                   C_0:(0,1,0),\qquad C_1:(0,0,0).            \tag{6}
\]
For \(C_0\) use the two low powers \(m-3,m-1\)
of \(A_m\). For \(C_1\), \(\sigma A_m=A_m\) and
\(\sigma B_m=B_m+F(d)\) in the notation of that
proof. Both have order greater than three at zero
and \(\sigma P_*(0)=0\). At degrees \(m\) through
\(m+3\), \(\sigma A_m\) has digits \(0,0,1,1\),
and at \(m\) through \(m+2\), \(\sigma B_m\) has
\(0,1,0\). These follow by expanding \(F(a)\)
and \(F(b)+H^m\sigma d+H^m(1+H^m)(H^4+H^8)+F(d)\)
using binary binomial coefficients. Passing \(\sigma\)
through the four Hasse derivatives in (5) gives
contributions \(0,1,1,0\) at degree \(m\), respectively.
The sum at degrees one through \(m\) also gives
\(0,1,1,0\) by the five-term calculation in the
secant proof. Each pair in \(P_*,V\) cancels in
this sum after its indicated substitution. This
proves (6).

Subtract \(H^m+H^{2m}=T^L\) from \(C_0\), leave
\(C_1\) alone, and denote the results by \(R_0,R_1\).
For \(D_e=R_e\bmod H^m\), form the polynomial
\[
        K(H)=(1+H^m)D_0(H)+H^m D_1(1+H).
\]
It has degree below \(2m\). At zero and one its
jets through degree \(m\) are \(R_0,R_1\). Indeed
the extra coefficient at \(m\) is
\(D_e(0)+D_{1-e}(1)=0\), exactly the missing central
condition in (6). Add \(z^N K(X^r)P\) to the trial
input. Its input-side cost gains at least \(r-1\)
digits since \(\deg_X K(X^r)\le2L-r\). Its branch
outputs at the required precision simply multiply
by \(K(H),K(1+H)\) by (4) and the affine substitution.
Both remaining mismatches contain \(X^{L+r}H_e(P)\).
At output degree \(j\) each \(H_e(P)\) has order
at least \(\max(0,2i-2j-1)\) by the old homogeneous
equations. Together with the high-output delays at
\(I\), the extra shift therefore gains at least
\(2r-2\) digits. All three errors are invisible.

The sole surviving contribution of this interior
scale is now \(z^N T^L H_0(P)\) in the first branch.
At low precision the trial vector is \(T^L P\)
since \(J=T^L\bmod z^L\). It agrees with an exact
eigenvector at \(I\) to that precision, up to a
scalar unit, by the low and high equations. Thus
this surviving term is exactly the response to
multiplying the affine branch by \(1+z^N\), through
the last \(h\) digits under consideration. All
corrections used here are linear at those orders,
since the earliest scaled residual is within a
fixed distance of \(N\) and \(L\) is arbitrarily
large compared with that distance.

At fixed vector the affine branch has derivative
\(H_0/Y\), whereas the other branch has derivative
zero. Indeed the affine weight has odd exponent
and every other substitution and column scaling
in the unnormalized transfer uses \(z^2\). Changing
\(z\) to \(z+z^N Y\) therefore realizes this same
perturbation through order \(N+h\). It changes
the eigenvalue \(z^{2I+1}\gamma_I\) by the relative
amount
\[
                    z^N Y(1/z+\gamma_I'/\gamma_I).
\]
This follows either by differentiating the eigenvalue
or by substituting in the homogeneous equations with
even column scalings. The higher terms in the relative
change start at least at \(2N-2\). Normalizing by the
original \(z^{2I+1}\) and dividing by \(y\gamma_i\)
gives exactly \(D_i\bmod z^h\) in \(E_L\), because
\(\gamma_I/\gamma_i=y\bmod z^{4L-2}\) and \(y'=0\).

### Why the remaining coefficients stabilize at fixed start

Here are details of the precision bookkeeping when
the four-digit argument of the secant proof is used
at arbitrary **fixed** \(h\). Remove the identical
affine terms just counted. The remaining trial
residual can be represented as an output pair and
an input polynomial, each starting at order at least
\(N-6R\), before applying the column delays. Residuals
beyond the working precision in the scaled equations
can be discarded. The following list explains this
representation.

* The initial polynomial and \(m=8\) in the multiplier
  involve only a finite number of monomials with
  exponents proportional to \(L\). At these large
  scales the ordinary differences through \(N-1\)
  cancel by the multiplier induction, including
  cancellation across the boundary with the next
  scale. The derivative term in (4) starts at \(N-2\)
  for the terms of lowest possible order. At the
  two endpoints of the derivative telescope one
  has a fixed number of powers and their translates,
  times \(\mathcal D(P)\). At the initial scales
  zero-deficit low offsets are even and convert to
  common output multipliers at \(N\). Zero-deficit
  high offsets may instead be removed by adding
  the corresponding monomials at \(N\) to the input
  as above. An offset zero at that order can simply
  remain an input residual.
* At every scale use the two input pairs of the
  four-block proof, canceling positive deficits
  across successive scales before truncation.
  The final positive-deficit list has offsets of
  absolute value at most ten and raw order at least
  \(N-12\). Negative deficits at large scales have
  already vanished after delays. The remaining
  input terms from \(r<R\) have order at least
  \(N-6R\) in the original polynomial, as the
  corresponding substituted powers have either
  positive deficit already counted or exponent
  \(p\ge m\) in the second input pair. For \(p<m\)
  that second pair has positive deficit. The factor
  \(y^{-1}\) is one at the residual precision.
* At the finitely many \(r<R\), the two multiplier
  terms begin at \(N-6r\) and \(N-4r\). Only a
  bounded number of branch digits are needed.
  Their Hasse formulas involve fixed derivatives
  at zero and one, with fixed polynomial multipliers.
  The contributions below \(N\) already accounted
  for by cancellation may equivalently be subtracted
  at these scales. The corrections \(z^N K P\)
  eliminated above have no remaining endpoint term.

For fixed \(i\) all these sources are finite sums
of the elementary expressions of the secant proof,
namely \(X^{aL/D+b}(1+X)^{a'L/D+b'}\) times fixed
coefficients, with fixed dyadic denominators and
integer offsets. For example at a fixed small scale
use the displayed formulas for \(A_m,B_m\) themselves
instead of listing their growing supports. Truncating
off the finitely many positive-deficit exponents uses
only coefficients within bounded distance of \(m,2m\).
The old vector is used only to bounded precision.

Only \(6R+h+O(1)\) correction orders are needed.
At each order the delayed high inputs have bounded
offset from \(2I\), and low interpolation truncates
at \(I\) in the variable \(T\). The elementary
coefficient argument in the secant proof applies
to this fixed number of operations: leading jets
at \(I+c\) in \(T\) or \(2I+c\) in \(X\) stabilize
for every fixed \(c\). In detail, substituting
\(X(T)=\sum_{j\ge0}T^{2^j}\) reduces fixed Laurent
powers to the basis \(1,X\) over Laurent polynomials
in \(T\); a growing power \(X^{L/D}\) has only
boundedly many terms below \(I+O(1)\). For each
low interpolation \(X\Pi_I F+\Pi_I H\), translate
the truncated polynomials in \(T\) by their invariance
first, then at zero replace them by the untruncated
expressions with the bounded discarded top jet
subtracted. Derivatives and division by fixed powers
of \(T\) require a bounded extra jet. At high input
positions only the bounded top of each truncation
contributes. This induction works through every
one of the fixed number of digits. The correction
to the unit uses the same nonzero scalar derivative
at each stage. Thus the residual contribution to
\(E_L(i)\) after removing the interior count is
eventually constant. Doubling \(L\) adds exactly
one interior scale, proving (1) at every fixed start.

### Uniformity over the starts

Take \(s=16R\). The preceding representation before
delays also works when \(i\) grows. To compare it
under \(i\mapsto i+s\), use
\[
 \gamma_{i+s}=\gamma_i\bmod z^s,\qquad
 P_{i+s}=T^s P_i\bmod z^s .                                   \tag{7}
\]
For the vector statement use
\(H_e(T^sP)=T^s H_e(P)\bmod z^{2s}\).
An input shift by \(2s\) matches the output shift
by \(s\). The extra input shift by \(s\) gains at
least \(s-1\) by the input bound, and in fact at
least \(s\) on the low odd columns as well:
for \(b\le2i+2s\), \(d_b\le b+1\) and
\((2i+2s+1-d_b)+\max(0,b-s-2i)\ge s\).
The high inputs for this extra shift cost at least
\(s+1\). The additional output shift by \(2s\)
gains at least \(2s\) from the old low-column bound
and new high delays together. The central input
changes by \(p_{2i+s}=O(z^s)\), proving (7) by
the noncentral equations.

For the trial vector \(P^*\) after the explicit
corrections let \(u_*=y\gamma_i\). Denote its output
and input residuals from the list above by \(A_b,V_b\)
in interleaved and ordinary coefficients respectively.
Thus
\[
 B_b(P^*)+A_b=u_* z^{2I+1-d_b}(p_b^*+V_b)
\]
to the working precision **after scaling each column**.
Here the identical affine terms can be included in
\(A\). Both underlying polynomials have order at least
\(p=N-6R\). On shifting \(i\) by \(s\), the input
residual is multiplied by \(T^s\) in the input
variable and both output residuals by \(T^s\) in the
output variable, through \(N+h\). Indeed (7) suffices
on all sources in the list. The bounded branch
operations commute with \(T^s\) at these precisions.
So does \(\mathcal D\) by its monomial formula and
the vanishing derivative of \(T^s\). All canceled
positive-deficit input terms were canceled as
monomials before multiplication by \(P\). The
remaining input polynomial thus transforms by the
same rule. The trial vector itself at low precision
is \(T^L P_i\) and transforms accordingly. These
facts apply to the residual after ignoring the
high-delay errors separately at each start.

Solve for a correction \(Q\) to the input with
zero central entry, and a relative change \(\eta\)
to \(u_*\). The trial central entry has constant one.
The unit noncentral equations and the simple scalar
after division by \(z\) give \(v_z Q,v_z\eta\ge p-1\).
Equivalently subtract the trial equation from the
corrected one, writing
\[
 U_b=B_b(Q)+A_b,\quad
 Z_b=q_b+V_b+\eta(p_b^*+q_b),\qquad
 U_b=u_* z^{2I+1-d_b}Z_b .                                  \tag{8}
\]
Each side before the displayed column factor starts
at least at \(p-1\). Thus \(U_b\) gains the full
low delay and \(Z_b\) the full high delay, up to
the working precision.

At \(I+s\) try \(T^s Q,\eta\). For (8) its output
is the old \(U\) shifted by \(2s\) and \(4s\) in
column number, and its input is the old \(Z\)
shifted by \(2s\) and \(s\), by the commutations
just proved. The common \(2s\) shifts match exactly
to the required precision because the units agree
modulo \(z^s\). The extra shifts gain respectively
\(2s\) and \(s\) by adding the appropriate old and
new delays. For example the extra input uses old
column \(b-s\), and
\[
 (d_{b-s}-2I-1)_+ + (2I+2s+1-d_b)_+\ge s .
\]
Here \(p-1+s>N+h\). A possible change at the
central input is immaterial in the homogeneous
equations: the corrected central entry is a unit
and can be divided out. The central scalar therefore
gives the same relative correction through order
\(N+h-1\). Since \(G_{i+L}/G_i=1+\eta\), this proves
period \(s\) for \(E_L\bmod z^h\) at sufficiently
large \(L\), uniformly over the integer starts.
The derivative \(D_i\bmod z^h\) also has that period
by (7). Apply fixed-start stabilization to the
finitely many representatives and then continuity
to get (1) on all two-adic indices.

## Independent symmetry and finite controls

The [opposite-slope identity](quadratic_line_radius_strip_singular_grid_cmbilateral.md)
at \(\sigma z=z/Y\) gives a separate check on the
derivative. For the full eigenvalues,
\(\lambda_{-1-i}(z)\overline{\lambda_i(\sigma z)}=1\).
The operator \(Y\partial_Y\) commutes with inversion
of \(Y\) in characteristic two. Thus
\[
                D_{-1-i}(z)=Y^2\overline{D_i(\sigma z)} .
\]
On the other hand \(B(\sigma z)/(Y^2B(z))=1+O(z^6)\).
Taking the same identity on the two ends of a gap
and then dividing the quotient discrepancy by
\(z^{4L-2}\) gives the same reflection for \(E_L\)
modulo \(z^{2L+2}\), initially at \(-1-i-L\).
The period calculation in the
[finite census](quadratic_line_radius_strip_singular_grid_cmnextdigits.md)
allows the \(-L\) to be dropped.

The [replay](quadratic_line_radius_strip_singular_grid_cmphase.py)
verified the polynomial selectors and the eliminating
\(K\) at all six ratios. The first fourteen digits
of \(E_8+E_{16}\) matched the derivative at each of
sixteen starts. The earlier \(E_4+E_8\) failed at
offset two in all sixteen cases, as expected from
the pilot. These observed thresholds are specific
to the tested range. The power-first computation
checked 64 normalized rational tails with five
nonzero nonunit overshoots, eleven later-pair
contributions and the two production exponents
on short units. Omitting the \(1/z\) term failed
all 64. All 664 even slots showed the cancellation,
including 108 ones in the original series. Among
664 odd slots, 116 changed, exactly the predicted
ones. Independent paper reviews checked the increased
kernel precision, both zero-deficit corrections, the
two local jet eliminations, stability through an
arbitrary fixed number of digits, the affine derivative
and transport over all starting indices.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmphase.py
~~~

The derivative pilot and full replay cost .04 and
2.55 M4 CPU seconds, **2.59 CPU seconds** total,
2.69 summed wall, peak RSS 20,922,368 bytes.
The finite support calculations used in deriving
the selectors also used inline binary polynomial
arithmetic. No production powers, accelerator,
cloud, fitted predictor or new labels.

The [even section](quadratic_line_radius_strip_singular_grid_cmevengrid.md)
has a strictly differentiable normalized coordinate.
This cancellation removes a specific obstruction.
A construction of the full base value at target
precision and the complementary upper address bits
remains open.
