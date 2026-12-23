# Binary products inside a linear height bin

## Results · 2026-12-19

For the [single linear bin](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md)
there is an exact parity rule at each matched pair of
radii. It decides when the entire product vanishes after
folding the linear address to any dyadic precision. The
rule depends only on the two radii, even though the
individual coefficients depend on the center.

* At production precision **every** represented pair of
  radii retains a nonzero product somewhere. At each
  sampled height there are more than \(2^{K-392}\) such
  pairs before the high-address cut.
* Conversely, at a contributing point on either physical
  lift, just **1,491,200 low linear bits** isolate each
  factor term within its own radius, except with probability
  below \(2^{-222}\) across all 386 draws. The statement
  is simultaneous over every odd coefficient pair and all
  descendants. One still needs the radius and low label.

These conclusions use the oriented input, including the
real size bound, and charge no gain for a coefficient at
an unspecified address. The derivations below are on paper.

## Address differences on a circle

Use \(K=166490646,\ T=2^K,\ H=2^{K/2},\ d=111490646\),
\(P=2^{d-2},\ Q=P/4\). In one chart write
\(z=(u,v)=(1+4a,2\epsilon+4r)\) and analogously
\(z'=(c,w)\) with chart bit \(\delta\). Set
\[
 R=u^2+v^2,\quad W=v^2+2uv-u^2,\quad
 S=c^2+w^2,\quad W'=w^2+2cw-c^2 .
\]
The shell has \(R+3S=2y\) and \(2x=W-3W'\).
At one radius the chart bit follows from
\(R=1+4\epsilon\bmod8\). The first factor contributes
\(L_g(z)=g_1a+g_2r\) to the linear bin, up to the
constant center shift. Both entries of \(g\) are odd.
The second factor has the same form with its own two
odd coefficients.

For two distinct points on the same oriented circle,
write \(z_1-z_0=2^h q\) with \(q\) primitive at two.
Here \(h\ge2\). The midpoint \(p=(z_1+z_0)/2\)
has odd first and even second coordinate. The identity
\(p^t q=0\) forces \(q_1\) even and \(q_2\) odd.
Consequently
\[
 v_2(L_g(z_1)-L_g(z_0))=h-2
       =v_2((W(z_1)-W(z_0))/8).                            \tag{1}
\]
For the last equality use
\(W(z_1)-W(z_0)=2^{h+1}(p_2-p_1,p_1+p_2)^t q\).
Multiplying the second address by \(-3\) preserves (1).
Thus two different terms of an input can never cancel
at the full linear precision. Equality at even \(K/2\)
bits would force both raw coordinates to agree modulo
\(4H\), larger than the physical diameter \(2\sqrt2 H\).

The integral linear isometries of
\(\operatorname{diag}(1,1,3,3)\) preserve the first
plane, since its signed axes are all the norm-one
vectors. They preserve its orthogonal complement as
well, acting by signed permutations in each plane.
The chart leaves only the flips of \(v,w\). A
nontrivial single flip always changes the full bin.
For both flips to preserve it requires
\(g_2v+g_4w=0\bmod 2Q\), hence \(v_2(v)=v_2(w)\)
when both are nonzero. If \(4\mid y\), the height
forces \(\epsilon\ne\delta\), excluding this too.
An exchange of the whole factors preserves the height
only for \(R=S\). Then \(2x=W-3W'\) still depends
on their order. These arguments concern signed
permutations and integral isometries. They leave more
general changes of variables open.

## The exact first surviving binary degree

For a represented odd radius \(R\), write the split
prime powers as \(p^{a_p}\Vert R,\ p=1\bmod4\).
Choose \(p=A_p^2+B_p^2\) with \(B_p\) even. Define
\[
 \boxed{\displaystyle
 D(R)=\sum_{p=1\bmod4,\ p\mid R}
           (2^{v_2(a_p+1)}-1)\,2^{v_2(B_p)-1}.}             \tag{2}
\]
The Laurent polynomial \(\sum_{z:\,R(z)=R}V^{L_g(z)}\)
over the binary field, with the orientation above,
has order \(D(R)\) at \(V=1\). After folding modulo
\(V^{2^b}-1\), the order is capped at \(2^b\), which
denotes the zero polynomial in this ring. The formula
uses a supplied prime decomposition for its expression.
No price for obtaining decompositions of all the radii
is assumed.

### A common coordinate for the two addresses

Use Gaussian notation \(u+iv\) over the binary integers
and the norm-one rotation \(\rho=(-3+4i)/5\). The
ratio of any two oriented points on the same odd
circle has real part one and imaginary part zero
modulo four. All such norm-one units modulo \(2^{b+2}\)
arising from exact dyadic units are the \(2^b\) powers
of \(\rho\). Indeed the imaginary part, a multiple of
four, determines the real part by the oriented square
root. For two possible real parts their sum has
valuation one, so agreement of the imaginary parts
modulo \(2^{b+2}\) suffices. For a nonzero integer \(t\)
the imaginary part of \(\rho^t\) has valuation
\(2+v_2(t)\), and its real part minus one has
valuation \(3+2v_2(t)\). This follows by squaring
and then taking an odd power, or by the norm identity
for the real part. Hence all \(2^b\) residues occur.

Starting at any one oriented point \(z_0\), rotation
by \(\rho^t\) changes the imaginary coordinate by a
number of valuation \(2+v_2(t)\), and the real
coordinate by a multiple of \(2^{3+v_2(t)}\).
Thus \(t\mapsto L_g(z_0\rho^t)\) is an isometry of
binary words. So is \(t\mapsto (W(z_0\rho^t)+1)/8\)
by (1), which also holds over the binary integers.

For any isometry \(\phi\) of these words the pulled-back
bit \(j\) equals bit \(j\) of the input plus a Boolean
function of its lower bits. By Lucas's criterion
\(\binom{\phi(t)}{s}\bmod2\) is \(\binom{t}{s}\)
plus a sum of \(\binom{t}{r}\) with \(r<s\).
In each changed monomial the highest replaced bit
disappears and only lower bits can enter. This unit
triangular relation preserves the first nonzero
coefficient at \(V=1\), since that coefficient of
order \(s\) is the sum of the binomial functions over
the exponent list.

### Computing the order in the rotation coordinate

In the Gaussian description each inert prime has even
exponent and contributes a fixed scalar. For each
split prime choose \(0\le k_p\le a_p\) copies of
\(\pi_p=A_p+iB_p\), with the rest conjugate.
Multiplication by \(\pi_p/\bar\pi_p\) preserves the
orientation modulo four, so one common unit fixes
all the representatives. This gives every oriented
point once. The imaginary part of that quotient is
\(2A_p B_p/p\). Its rotation index \(t_p\) therefore
has valuation \(v_2(B_p)-1\). In rotation coordinates
the input factors as
\[
             V^{t_0}\prod_p\sum_{k=0}^{a_p}V^{k t_p}.
\]
Work to any sufficiently large dyadic precision for
the indices. The order of \(1+V^u\) is \(2^{v_2(u)}\).
The geometric sum contributes the difference of the
orders for \((a_p+1)t_p\) and \(t_p\). This proves
(2) by the triangular invariance. Choosing a larger
precision and then reducing gives the capped formula
even when a step vanishes at the final precision.

For a matched pair \(R,S\), all linear coefficients
vanish at fold \(2^b\) **exactly when**
\[
                         D(R)+D(S)\ge 2^b.                  \tag{3}
\]
The center shift is a unit at one. By (1) the individual
polynomials already survive the fold at \(H\), so
\(D(R),D(S)<H\) and the product survives at \(2H\)
and at \(Q\). This is a test for the entire folded
polynomial, with no selection yet of the desired bin.

There is also a two-variable statement before applying
the high window. Record the linear label and the original
address, using variables \(1+z,1+w\). The first homogeneous
part of one factor is
\[
                         (z+w)^{D(R)}.
\]
Indeed the two pulled-back binomial functions of orders
\(a,b\) have product with indices at most \(a+b\).
The coefficient of index \(a+b\) is one precisely when
the two top bit sets are disjoint, since multiplication
of binary monomials takes the union of the bits. Lucas
gives the displayed form. The product at \(R,S\) has
the same leading form with degree \(D(R)+D(S)\).
Neither leading form determines the high selected
coefficient.

## How many matched products survive?

Let \(m_i\) count oriented integer tuples at one matched
pair \(R+3S=2y\), and \(N\) count represented pairs of
radii. The [integer shell formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
and \(T'>.826T\) give \(\sum_i m_i\ge y/2>2^{K-4}\).
Since the two radius projections are each injective on
these pairs and \(m_i\le\tau(R)\tau(S)\), the
[third divisor moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md)
gives
\[
 \sum_i m_i^{3/2}
 \le\left(\sum_{R<2T}\tau(R)^3
           \sum_{S<2T}\tau(S)^3\right)^{1/2}<2^{K+190}.
\]
Hölder gives \((\sum m_i)^3\le N(\sum m_i^{3/2})^2\).
Thus \(N>2^{K-392}\) across the compatible charts.
By (3) each product survives somewhere, for every
choice of center on its chart. Even one operation
per surviving product takes more than \(2^{K-442}\)
seconds at \(10^{15}\) operations per second. This
rules out pruning by zero whole products as the
sole saving. It does not lower-bound a recurrence
that sums over different heights together.

## How soon does a contributing endpoint become unique?

There is a stronger statement at the locations that
actually matter. For the two original lifts
\(x=x_0+iR'\) and \(x=x_0+D/2+iR'\), \(D=2^d\), take
an arbitrary term in either factor of a physical
contributing pair. With the exception probability
proved below, no other oriented term at **the same
radius** has the same \(b=1491200\) low linear bits.
By (1) the same conclusion holds for the original
address. This is uniform over the choice of center.

### Sparse exceptional endpoints

Set \(B_0=2H\). Two distinct oriented terms on the
same circle with a common \(b\)-bit linear address have
\[
 z_1-z_0=2^{b+2}kq,\qquad
 (z_1+z_0)/2=l q^\perp ,
\]
where \(q\) is a primitive integer vector, \(k>0\)
and \(l\ne0\) is integral. The midpoint cannot vanish
by the chosen orientation. Both endpoints have norm
below \(B_0\). At \(h=\|q\|_\infty\) there are at most
\(8h\) vector choices,
\(k\le B_0/(2^{b+1}h)\) and \(|l|\le B_0/h\).
Consequently the set \(E\) of possible first endpoints
in a given chart has
\[
 |E|\le \sum_{h\le B_0}8h\,
        \frac{B_0}{2^{b+1}h}\frac{2B_0}{h}
       \le 8B_0^2\,2^{-b}(1+\log B_0)<2^{K-b+32}.           \tag{4}
\]
This is a count before imposing the sampled root.
The following completion transfers it to the actual law.

### A one-dimensional output graph

For either factor let \(R_0=1+4\epsilon,\ W_0=8\epsilon-1\)
with its own chart bit, and put \(h=(R-R_0)/8\),
\(e=(W-W_0)/8\). The map \((a,r)\mapsto(h,e)\) is
a bijection at every dyadic precision. Its linear
part modulo two has rows \((1,0),(1,1)\), with even
quadratic coefficients, so each lift is unique.
With both chart origins fixed, write
\[
             y=y_c+4(h_1+3h_2),\qquad
             x=x_c+4(e_1-3e_2).
\]
The true lift has \(x^2-2y^2=1-D\bmod 2D\) and the
opposite lift has \(x^2-2y^2=1\bmod 2D\). For either
right side \(\Delta\), set \(h=h_1+3h_2\). There is
one \(e=e_1-3e_2=F(h)\bmod P\): after division by
eight the equation is a quadratic in \(e\) with
linear coefficient \(x_c\) odd and quadratic coefficient
two. Its lift over the binary integers satisfies
\[
 F(h+t)-F(h)= (2y/x)t+4\Delta x^{-3}t^2+32R_h(t),          \tag{5}
\]
with \(R_h\) an integral restricted power series.
Indeed writing the difference as \(s\) gives
\(xs+2s^2=2yt+4t^2\). Subtract the linear term.
Iteration for the remainder is a contraction on
\(4t^2\mathbb Z_2\langle t\rangle\). Terms beyond
the quadratic contain either \(-4(2y/x)t\) times
that remainder or minus twice its square, hence
are divisible by 32 since \(y\) is even.

At \(q=2^k\) the normalized graph Fourier sum
\[
 q^{-1}\sum_{h\bmod q}
      \exp(2\pi i(\eta h+\xi F(h))/q)
\]
has magnitude at most \(\sqrt{8/q}\) for primitive
\((\eta,\xi)\). If \(\xi\) is even, a half-period
translation changes the sign. Otherwise square the
magnitude and group by the shift \(a\). For
\(v_2(a)\le k-4\) translate the base by
\(c=2^{k-4-v_2(a)}\). By (5) the mixed difference is
\(8\Delta x^{-3}ac\bmod 32ac\) in dyadic divisibility,
so the summand reverses sign. At most the fraction
\(8/q\) of shifts remain. For \(q\le8\) the trivial
bound suffices.

### Applying the actual root condition

Complete the opposite factor to the centered parameter
box of side \(H\) used in the [physical graph count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md).
It contains all physical partners. Transform both
endpoint sets by the two-coordinate bijections above,
including the odd multipliers \(3,-3\) where needed.
Call the unrestricted transformed box \(B\), of size
\(H^2\). Inverting the graph indicator modulo \(P\)
gives a constant term \(|E||B|/P\). At a primitive
reduced denominator \(q\le H\) the box transform
vanishes by exact uniformity. For \(q>H\) both sets
are injective modulo \(q\), since both came from the
centered box. Parseval gives squared norms
\(q^2|E|,\ q^2|B|\) of their unnormalized transforms.
By Cauchy and the graph bound the total number passing
the necessary root condition in one chart is at most
\[
 \frac{|E|H^2}{P}
   +\frac{\sqrt8}{P}\sum_{H<q\mid P}q^{3/2}\sqrt{|E|H^2}
 <2^{2K-d-b+34}+2^{K+(d-2)/2-b/2+19}.                       \tag{6}
\]
The geometric sum is less than \(2P^{3/2}\).
This estimate works with the exceptional endpoint
on either side. Ignoring the wheel, height range
and slot exclusions here only increases the count.

For each lift separately a physical pair determines
at most one sampled root, since it fixes \(y\) and
the residue of \(x_0\bmod R'\). Divide (6) by the
more than \(2^{2K-d-23}\) admissible starts. Allow
four charts, two endpoint choices, two lifts and
fewer than \(2^9\) independent draws. The resulting
exception probability is less than
\[
               2^{70-b}+2^{745377-b/2}<2^{-222}
               \qquad (b=1491200).
\]
This covers every descendant without conditioning
on its selection. The opposite case uses the fixed
undilated displacement \(D/2\).

## Where high selection matters

For an elementary example at \(y=10\), take
\((u,v,c,w)=(1,\pm4,1,0)\), \(R=17,\ S=1\).
These are the only two points at those radii in
the chart. At the plus center \(x_*=13\) the
second linear coefficient is \(-15\), so the
linear labels differ by 30. Modulo two they
cancel. Their signed addresses are 13 and 5.
Keeping \(x=13\bmod16\) leaves one term.
Thus a coarse linear zero can be lost even at a
single pair of matched radii after the slot mask.

On the actual clean high mask the [bin equivalence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md)
and [block certificate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunique.md)
already give at most one integer contribution per
center outside the certificate exception. The new
endpoint estimate applies at much shorter precision
given the two radii. It does not locate those radii,
certify an empty bin, or evaluate the sum over the
centers. The high slot check and any weighting must
still be applied to the actual surviving terms.
