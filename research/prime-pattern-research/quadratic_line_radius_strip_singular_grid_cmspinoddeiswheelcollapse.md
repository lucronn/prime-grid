# Exact two-coordinate marginals and reflected guard windows

## Protocol · 2026-12-19

Use the [regular guard](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.md)
with the [polynomial moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md).
Try to sum whole sets of weighted slopes by a group-ring
identity. Test the stronger claim that every high extension
of two low slope coordinates gives the same marginal. Check
a third coordinate by a single point outside its prescribed
slope block. For the remaining physical sum, compare ordinary
translated guard totals, reflected totals and windows with a
linear offset weight. Keep the distinction between periodic
offsets modulo \(P\) and actual offsets in a longer slot.

All identities below are analytic. They use integer
multiplicities before reducing in a chosen accumulator.
No fitted labels or timing measurements enter the formulas.

## Setup

Take even \(j\ge8,\ P=2^j,\ k=j/2+1,\ m=k-3\),
\(T_j=3(j-2)/2\). The physical period in the address
\(g=(x-1)/4\) is \(J=R'/4\), a multiple of \(P\).
At production \(j=111490644,\ m=55745320\).
Use the [positive Fourier convention](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
with graph \(s=f(u)\), where \(u\) has three
coordinates. Write
\[
 \begin{aligned}
 \mathcal V_j&=\{0\}\cup
       \{v:0<v<P,\ v_2(v)\ {\rm odd},\ v_2(v)<j-1\},\\
 E_j(X)&=\sum_{v\in\mathcal V_j}X^v,\qquad
 \rho(t)=[P\mid t]-[t=P/2\bmod P].
 \end{aligned}
\]
The regular mask retains \(g=g_0+iJ+d v\) for selected
signed slots \(i\), odd \(d\), and \(v\in\mathcal V_j\).
For an input of the prescribed height, \(t=f(u)-s\)
has \(P\mid t\) at \(v=0\), and \(v_2(t)=v_2(v)\)
otherwise. This follows from the unit pivot derivative
and \(v_2(x+x_0)=1\) as in the moment calculation.
Thus \(\rho(t)=1\) on the true input and zero on all
other allowed offsets. Write \(W\) for any integer
mask weights on these inputs. All high extensions
below use the same \(W\).

## Exact two-coordinate collapse

Use the refined depths
\[
  \kappa_2=k,\quad\kappa_3=k+1,\qquad
  m_i=\kappa_i-3,\quad R_i=j-\kappa_i .
\]
Let \(a_0=[-\nabla f(0)]_8\), where brackets denote
least nonnegative residues. For supported slopes put
\(z_i=([\alpha_i]_P-a_{0,i})/8\) and define the low
labels \(b_i=([-\partial_i f(u)]_{2^{\kappa_i}}-a_{0,i})/8\).
Count actual inputs by their two labels,
\[
 H(Y,Z)=\sum_{P\mid f(u)-s}W(u,s)Y^{b_2}Z^{b_3},\qquad
 U_i(X)=2^{-R_i}\sum_{q=0}^{2^{R_i}-1}X^{2^{m_i}q}.
\]
For the full individual signed bins \(B_\alpha\) the
following is an identity of polynomials over
\(\mathbb Z[1/2]\),
\[
 \boxed{\displaystyle
    2^{1-T_j}\sum_\alpha B_\alpha Y^{z_2}Z^{z_3}
                              =U_2(Y)U_3(Z)H(Y,Z).}          \tag{1}
\]
Consequently, for **every** fixed full \(z_2,z_3\), the
sum over the first slope coordinate equals
\(2^{T_j-1-R_2-R_3}=2^{j/2-1}\) times the true count
at their low labels. At production the multiplier is
\(2^{55745321}\). All \(2^{R_2+R_3}\) copies agree
exactly. The identity covers arbitrary tabulated
weights in two coordinates, including signed weights.
Reducing the two variables modulo
\(Y^{2^{m_2}}-1,\ Z^{2^{m_3}}-1\) gives \(H\) directly.
Equivalently one can take only the lowest copy and
compensate for its multiplier.

### Why two coordinates work

Let \(C=\operatorname{Hess} f(u)/8\), with
\(C[w]=w^t Cw,\ C[a,b]=a^t C b\). Use any two
directions \(a,b\) that extend to a basis over
\(\mathbb Z_2\), with
\[
       C[a]\text{ odd},\qquad C[a,b]\text{ odd},
                   \qquad C[b]=4\bmod8                       \tag{2}
\]
at every base point on the chart. The pair \(e_2,e_3\)
works by the [third-axis valuation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md)
and the [common matrix modulo two](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md).
In this paragraph label the two axes by \(a,b\)
with depths \(k,k+1\) respectively. For a nonzero
displacement \(w=w_a a+w_b b\), put
\(d_*=\min(v_2(w_a),1+v_2(w_b))\). Then
\[
                        v_2(C[w])=2d_* .                    \tag{3}
\]
Indeed the integral binary form
\(C[a]A^2+C[a,b]AB+(C[b]/4)B^2\) at
\((A,B)=(w_a,2w_b)\) is one modulo two on every
primitive pair. This identity is uniform in the
point \(u\).

We also need the valuation of the difference
after the linear term at the other endpoint is
removed. Write the graph expansion at \(u\) as
\[
 f(u+w)=f(u)+\nabla f(u)\cdot w+4C[w]+16F(w).
\]
The integral restricted series \(F\) starts in
degree three. Modulo two only homogeneous cubic
terms can occur in \(F\). To verify this, write
the full parameter increment as \(Lw+e_4 r\)
with \(r=4C[w]+16F(w)\) and use equation (3)
in the graph calculation. The linear forms and
quadratic forms there satisfy \(4\mid l_A\)
and \(2\mid q_A,q_B\) coefficientwise by tangency,
the sum-zero plane and \(4\mid r\). All terms
of those last two groups vanish modulo 32.
In the quadratic part the only correction modulo
32 to the tangent term is \(4r(Lw)^t H_0e_4\),
which reduces to sixteen times a cubic.
Division by the unit pivot derivative gives the
claim.

For \(\mathcal D=\sum_iw_i\partial_{w_i}\), the
series \((\mathcal D-1)F\) is therefore even.
In particular
\[
 \begin{aligned}
 G(w)&=f(u)-f(u+w)+\nabla f(u+w)\cdot w\\
     &=4C[w]+32\,F_1(w),\qquad
                            v_2(G(w))=2+2d_* .               \tag{4}
 \end{aligned}
\]
Here \(F_1\) is integral of order at least three.
If \(l=\min(v_2(w_a),v_2(w_b))\), then \(d_*\le l+1\).
The last term has valuation at least \(5+3l\),
strictly above \(2+2d_*\), proving (4).

### Complete sums with the unused direction eliminated

For each direction use the projected slope
\(\alpha\cdot a\) or \(\alpha\cdot b\). For the base
pair these are just \(\alpha_2,\alpha_3\). At a
single mask point, fix the two full projected slopes
\(\beta_a,\beta_b\). Summing over the third direction
in the [block inversion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
restricts the displacement to the plane of \(a,b\).
The normalized point contribution is
\[
  P^{-2}\sum_{w_a,w_b\bmod P}
       \rho\big(f(u+w)-s+\beta_a w_a+\beta_b w_b\big).
\]
Write \(w_i=w_i^0+2^{R_i}q_i\) for the two depths,
where \(R_a=j-k,\ R_b=j-k-1\) and
\(0\le w_i^0<2^{R_i}\). All increments in \(q\)
are affine modulo \(P\). The diagonal quadratic
terms vanish by (2), the cross term is a multiple
of \(8\cdot2^{R_a+R_b}=P\), and the higher terms
are multiples of \(16\cdot2^{3R_b}\), divisible by
\(P\) for \(j\ge8\). Summation over \(q_a,q_b\)
therefore imposes
\[
  \beta_i=-\partial_i f(u+w^0)\bmod2^{\kappa_i},
            \qquad i=a,b,
\]
where \(\partial_i\) denotes the directional derivative.

For a nonzero \(w^0\) let \(r=R_a-d_*\), using
\(d_*\) for \(w^0\). This is at least one because
\(R_b=R_a-1\). The two residual high slope digits
can change the argument of \(\rho\) only by a multiple
of \(P/2^r\). A necessary condition is thus
\[
            f(u)-s=G(w^0)\bmod P/2^r.
\]
By (4) the right side has valuation \(j-2r<j-r\).
It is even in valuation. Every allowed offset other
than zero has odd valuation, and the true offset
has valuation at least \(j\). Hence only \(w^0=0\)
remains. It contributes \(2^{-R_a-R_b}\rho(t)\)
on the two prescribed low slopes. This proves (1)
and the corresponding identity for every basis
satisfying (2), using the projected slope origins
\([a\cdot a_0]_8,[b\cdot a_0]_8\).

### Other projections and the third-coordinate test

The same argument allows \(a=e_2+2l e_1,\ b=e_3\)
for any integer \(l\). A projection retaining the
first slope to all \(m\) low bits is also possible,
\[
                    a=e_1,\qquad b=e_1+e_2+2e_3.
\]
The first two conditions of (2) follow from
\(C\bmod2\). For the third use the tangent vector
\(Lb=(1,1,2,\eta)^t\) in the graph notation.
The slope table gives \(\eta=2\bmod4\).
For the graph matrices \(A,B\), at this vector
the respective quadratic forms are \(10\bmod16\)
and \(2\bmod8\), while \((Lb)^t BZ\) is odd.
The restricted Hessian before multiplication by
\(-1/(2g_4)\) therefore takes the value
\(10x-4y-2\bmod16\). This is eight in both cases
\((x\bmod8,y\bmod4)=(5,2),(1,0)\), as required.
These projections give separate two-coordinate
marginals. Joining their entries requires additional
information when projections have collisions.

The same uniform high-copy claim for **all three**
coordinates fails even for a single true point.
In its own refined block every bin equals \(+1\).
Indeed the block sum is \(2^{T_j-1}\), the number
of high extensions is \(2^{R_1+R_2+R_3}=2^{T_j-1}\),
and each bin at a point is at most one.

For an explicit off-block nonzero bin choose
\(\alpha=-\nabla f(u)+2^k e_3\bmod P\), outside
the depth \(k+1\) in coordinate three. In the
stationary formula its critical point is \(u+w\)
with \(w/2^m=-C^{-1}e_3\bmod2\). This follows by
inverting the normalized gradient, whose increment
at \(2^m v\) is \(2^m C v\bmod2^{m+1}\).
The change in the critical phase numerator from
the input evaluation equals \(-G(w)\), with
quadratic part \(-4C[w]\). Since
\((C^{-1})_{33}\) is odd, this change is an odd
multiple of \(P/4\) modulo \(P\). The terminal
even-level phase contributes \(+P/8\) or \(-P/8\),
so the signed bin is \(+1\) or \(-1\). Thus the
unused direction in (1) supplies actual cancellation.

## Weighted moments without a high-digit sweep

Suppose the accumulator is the odd ring
\(\mathbb Z/L\mathbb Z\), for example \(L=2^b-1\).
In (1) substitute \(Y=1+y,\ Z=1+z\), truncating
through total degree \(n\). The coefficients
of \(H\) are now the true sums of
\(\binom{b_2}{r}\binom{b_3}{s}\) for \(r+s\le n\).
Both factors \(U_i\) have constant term one and
are units in the truncated ring. Division recovers
these moments from the corresponding bin moments.
Ordinary power moments follow by the integral
change from falling factorials. For a single
coordinate one may also use the triangular map
\(p(t)\mapsto 2^{-R_i}\sum_q p(t+2^{m_i}q)\),
which has diagonal one in the monomial basis.

Each required series can be built just from its
two endpoints,
\[
 U_i(1+y)=2^{-R_i}
  \frac{((1+y)^{2^{j-3}}-1)/y}
       {((1+y)^{2^{m_i}}-1)/y}.
\]
The denominator constant \(2^{m_i}\) is a unit.
For the endpoint binomials of orders through
\(n+1\), reduce each exponent first modulo
\(L(n+1)!\). Indeed congruent integer inputs
give congruent falling factorials at this modulus.
After exact division by \(r!\) the values still
agree modulo \(L\) for \(r\le n+1\). This method
also covers factors of \(L\) dividing \(r!\).
It requires \(O(\log j)\) modular multiplications
for each endpoint exponent on
\(O(\log L+n\log(n+2))\)-bit integers, followed by
small truncated polynomial arithmetic. It takes
the weighted bin moments as inputs. Computing them
on the physical mask is a separate operation.

## What reflected windows can extract

The set \(\mathcal V_j\setminus\{0\}\) is invariant
under \(v\mapsto P-v\). With \(D_j(X)=XE'_j(X)\)
there are two exact polynomial identities,
\[
 \begin{aligned}
 E_j(X)-X^P E_j(X^{-1})&=1-X^P,\\
 (P E_j-D_j)(X)-X^P D_j(X^{-1})&=P .
 \end{aligned}                                                \tag{5}
\]
The second follows because at a nonzero allowed
exponent \(v\) both sides of the subtraction give
the coefficient \(P-v\). At the two endpoints
only the desired constant survives.

In particular fix any weights on the physical
terms, independent of which window reads them.
Let \(A(g)\) be their total at address \(g\),
summed over the same signed slot set after adding
\(iJ\). For any step \(d\), the following two
regular-window reads yield the **original scalar**
in an odd accumulator,
\[
 \boxed{\displaystyle
 P A(g_0)=\sum_{v\in\mathcal V_j}(P-v)A(g_0+dv)
         -\sum_{v\in\mathcal V_j} v A(g_0+dP-dv).}           \tag{6}
\]
Here \(P\) is a unit. The reads can include the
same progression-mean weights on each physical
point, defined on non-target points by any common
extension. Equation (6) is also valid for a
contiguous interval in place of the regular set,
since only the reflection property was used.
It requires actual offset weights, in addition
to any slope weights.

With an [arithmetic endpoint guard](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.md)
forcing \(A(g_0+dP)=0\), the first identity in (5)
instead uses two unweighted reads in any ring.
The guard for the opposite lift already suffices
on replacing \(E_j,P\) by \(E_{j-1},P/2\). The
physical endpoint is then \(x_0+dD/2+iR'\).
For the full \(E_j\) use the endpoint \(x_0+dD+iR'\)
in the same prime-square construction. The two
identities pair offsets before any graph phase.
If the two reads are implemented by expanding the
mask and canceling their common terms, the remaining
read is precisely the original coefficient.

## An obstruction for ordinary translated totals

Consider the more restricted tactic of obtaining
an arbitrary address array from its **unweighted**
regular-window totals at different origins and odd
dilations, without an endpoint promise. Already
on \(P\)-periodic arrays every odd dilation gives
the same cyclic mask because it preserves each
valuation. This subspace also embeds by repetition
in the longer physical period \(J\).

Over \(\mathbb F_2[X]/(X^P-1)\) one has
\[
                  E_j(X)^2=1 .
\]
Every nonzero allowed offset pairs with \(v+P/2\)
modulo \(P\) and the two squares agree. Thus
the inverse mask is \(E_j\) itself, with exactly
\(1+4+\cdots+4^{j/2-1}=(P-1)/3\) terms. Even
an adaptive exact algorithm receiving individual
blurred coefficients must inspect that many of
them in the worst case. The blurred array ranges
over all binary arrays. Flipping any unread entry
of this inverse support changes the requested bit
and preserves the queried transcript.

At the odd accumulator widths there is a different
obstruction. For \(1\le s\le j/2\) put \(a=j-2s+1\).
In the cyclic group ring let
\[
 V_a(X)=(1-X^{2^{a-1}})
           \sum_{l=0}^{P/2^a-1} X^{l2^a}.
\]
Then
\[
                     E_j V_a=\frac{4^s-1}{3}\,V_a .          \tag{7}
\]
To verify this, the coefficients of \(V_a\) are
periodic modulo \(2^a\) and reverse sign under
translation by \(2^{a-1}\). Offsets of odd
valuation below \(a\) have valuation at most
\(a-2\), so their sets pair under that translation
and contribute zero. Offsets divisible by \(2^a\)
act trivially. Their number including zero is
\(1+4+\cdots+4^{s-1}\), proving (7).

For \(L=2^b-1\) take \(s=b\) at odd \(b\) and
\(s=3b/2\) at even \(b\), whenever \(s\le j/2\).
In the first case \(3\nmid L\). In the second,
\((2^{3b}-1)/L=1+2^b+2^{2b}\) is divisible by
three. Thus (7) is zero modulo \(L\). In fact
\(s=84456\), the least common multiple of
\(27,23,51,54,72\), works simultaneously for
widths \(18,23,34,36,48\) at production.
Multiplying that \(s\) by 55 gives \(4645080<j/2\)
and covers widths 20 and 22 as well, since the
extra divisors are 30 and 33. The positive and
negative parts of \(V_a\) are two zero-one arrays
with different values at zero and identical totals
at every translation and every odd dilation, even
with all seven accumulators.

These obstructions concern arbitrary arrays and
the specified queries. They give no counterexample
to an endpoint promised by the arithmetic of the
actual coefficients. Equations (1) and (6) price
the algebra after obtaining the required sums.
No timing for the masked physical reads or change
in discovery odds follows from those identities.
