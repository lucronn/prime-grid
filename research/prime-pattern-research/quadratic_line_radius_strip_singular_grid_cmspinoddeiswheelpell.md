# Unit substitutions for the two exponents of an oriented factor

## Question and scope · 2026-12-19

Try to share an entire height branch of the
[section recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md)
by a monomial substitution on another branch.
Allow affine changes of the two exponents over
the rationals whenever they map the individual
support points bijectively. Test the infinite
series and the original physical truncations
separately. A monomial shift or a fixed change
to quotient coordinates is itself affine.

There is a common series for all eight children
after three binary steps. It requires a larger
input window for a finite read. For complete
height branches at the **same physical cutoff**,
the only such affine bijection is the identity.
The proof includes maps on the support without
assuming any linear action on the summation
variables. It concerns one branch at a time.
It leaves open signed combinations of branches,
piecewise substitutions and direct identities
for an aggregate coefficient.

## An action on the infinite series

Use the [oriented square](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
with \(u=4a+1,\ v=2r,\ a,r\in\mathbb Z\). These
signs select exactly one of each simultaneous
pair of signs. Write
\[
 L=u^2+v^2=4n+1,\qquad W=v^2+2uv-u^2=8e-1.
\]
Thus \(n=4a^2+2a+r^2\) and
\(e=r(r+4a+1)/2-2a^2-a\). Set
\(\epsilon=1+\sqrt2,\ \alpha=u+v\epsilon\).
The two embeddings give
\[
 \alpha^2=(2L+W)+(L+W)\sqrt2,\qquad
 2L^2-W^2=\mathrm N(\alpha)^2\ge1 .
\]
In particular the pair of exponents determines
the oriented point. All statements about this
single series hold before reduction modulo two.

Multiplication by \(\epsilon^2\) sends
\((u,v)\) to \((u+2v,2u+5v)\). Conjugation sends
it to \((u+2v,-v)\). Both are bijections on the
oriented lattice. Their respective exponent maps
are
\[
 D(n,e)=(17n+24e+1,\ 12n+17e+1),\qquad
 C(n,e)=(3n+4e,\ -2n-3e).
\]
For any integer \(t\) write
\(A+B\sqrt2=(17+12\sqrt2)^t\).
Then \(D^t\) maps \((L,W)\) to
\((AL+BW,2BL+AW)\) and
\[
 D^t(n,e)=
 \left(An+2Be+\frac{A-B-1}{4},\
       Bn+Ae+\frac{2B-A+1}{8}\right).
 \tag{1}
\]
The reflection \(D^t C\) has first component in
the original radial coordinates
\[
          L'=(3A-4B)L+(2A-3B)W .
 \tag{2}
\]

For \(m=2^k,\ 0\le l<m\), define
\[
 F_{k,l}(U,V)=\sum_{n\equiv l\bmod m}
                      U^{(n-l)/m} V^e
\]
over these points. For an affine automorphism
\((n',e')=(an+he+c,dn+ge+f)\) of the support
with \(m\mid h\) and \(a\) odd, the new residue
is \(l'=[al+c]_m\), using least nonnegative
remainders. Direct reindexing gives
\[
 F_{k,l'}(U,V)=
 U^{(al+c-l')/m}V^{dl+f}
 F_{k,l}\left(U^aV^{md},U^{h/m}V^g\right).
 \tag{3}
\]
The emitted powers have finite support at each
height because the output indexes the original
positive definite form. This justifies even the
substitutions with negative powers. In particular
\[
 F_{1,1}(U,V)=V F_{1,0}(U^{17}V^{24},U^{12}V^{17}).
\]
Since \(D\) acts by \(n\mapsto n+1\bmod8\),
at depths one, two and three **all** the branches
come from \(F_{k,0}\) by (3). At depth three take
\(-4\le t\le3\) for the eight residues.

The right input to the [joint map](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md)
is \((Y-3n,b+3e)\), where \(Y=y/2-1\).
Its section of residue \(l'=[Y-3l]_m\) is
\[
 U^{(Y-3l-l')/m}V^b F_{k,l}(U^{-3},V^3)
\]
after the physical cut \(3n\le Y\). A prior
translation \((n,e)\mapsto(n+h_0,e+s_0)\)
similarly contributes
\(U^{(l+h_0-[l+h_0]_m)/m}V^{s_0}\) and changes
the label to \([l+h_0]_m\). These quotients use
ordinary floor division for negative heights.
Earlier data and guard shifts in the recurrence
are multiples of the remaining binary period
in the height coordinate. Within a fixed prefix
they are carried through by this same rule.

## How many branches can these substitutions share?

For nonzero \(t\),
\[
 v_2(B)=2+v_2(t),\qquad v_2(A-1)=4+2v_2(t).
\]
For odd positive powers, expanding the odd part
of the binomial gives \(B/12\) odd. Each doubling
multiplies the second coordinate by \(2A\), and
inversion negates it. Use \(A\equiv1\bmod4\) and
\((A-1)(A+1)=2B^2\) for the second identity.
Consequently
\[
        v_2(n'-n)=v_2(t)
        \qquad\text{for }(n',e')=D^t(n,e).
 \tag{4}
\]
Indeed the constant in the first coordinate
of (1) has this valuation and both other terms
of the difference have higher valuation.

For \(k\ge3\), a whole height class maps into
one height class precisely when the coefficient
of \(e\) in the first coordinate vanishes modulo
\(2^k\). At fixed \(n\bmod 2^k\) every \(e\bmod
2^k\) occurs by the [dyadic square bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
with box period \(2^{k+2}\). The coefficient
for \(D^t\) is \(2B\), so \(2^{k-3}\mid t\).
For (2) the coefficient is \(2(2A-3B)\), of
valuation exactly two. Thus the unit action
identifies precisely the eight branches over
each fixed residue modulo \(2^{k-3}\). Equation
(4) applied to differences of iterates proves
that the eight images are distinct. At depth
512 this still leaves \(2^{509}\) whole-branch
representatives in this model.

If both \(n\) and \(e\) are sectioned to the
same depth \(k\), there is an additional exact
sharing identity. The map \(D\) acts on the pair
of residues. Equation (4) makes the \(2^k\)
successive height residues all distinct. Formula
(1) also restores both residues at \(t=2^k\),
since \(v_2(2B-A+1)\ge k+3\) there. Each orbit
therefore meets the slice \(n=0\bmod2^k\)
exactly once. This reduces \(2^{2k}\) joint
labels to \(2^k\) formal representatives under
the powers of \(D\). A two-coordinate version
of (3) follows by subtracting the output residues
and dividing both coordinates by the period.

## Cost of using the full series for a truncated request

Let \(\lambda=17+12\sqrt2\). From \(|W|<\sqrt2 L\)
we have \(\lambda^{-|t|}L\le L_t\le\lambda^{|t|}L\).
Thus one sufficient common radial cutoff for the
eight depth-three substitutions is \(\lambda^4\)
times the requested bound, less than \(34^4\)
times it. One must impose the desired cutoff
on each output. The factor can be appreciable
even for the first step.

There is a stronger obstruction at large depth.
Put \(Z=|\mathrm N(\alpha)|\). The two coordinates
\((L,W/\sqrt2)\) have squared difference \(Z^2/2\),
so for some real \(c\)
\[
       L_t=(Z/\sqrt2)\cosh(c+t\log\lambda).
\]
If both radii are at most \(2^{K+2}\), where
\(K=166490646\), then
\[
 |t|\le\frac{2\operatorname{arcosh}(\sqrt2\,2^{K+2})}
                   {\log\lambda}<2^{26}.
\]
For the last inequality use
\(\operatorname{arcosh} x\le\log(2x)\),
\(\log 2<.694\) and \(\log\lambda>3.5\).
At depth \(k\ge29\), a nonidentity power mapping
whole height classes therefore cannot even send
a single point inside this cut to another point
inside it. At depth 512 the smallest possible
nonzero \(|t|\) for such a power is \(2^{509}\).
The integer \(A=(\lambda^{|t|}+\lambda^{-|t|})/2\)
already has more than \(5\cdot2^{509}-1\) bits.
Writing a short expression for the power does
not supply the high coefficients that it reads.

## Classification on complete and truncated support

We prove that \(D^t,D^t C\) exhaust the rational
affine exponent bijections between complete
height branches. For the physical cuts the same
classification holds first as a necessary
condition, then the boundary forces the identity.
Specifically take \(0\le k\le3235\) and either
\(N=Y\) or \(N=\lfloor Y/3\rfloor\) as the common
cutoff on \(n\). In the [whole-row range](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
the radial bound \(R=4N+1\) satisfies
\(2^{K-6}<R<2^{K+2}\). Normalizing the reflected
factor by its fixed affine map gives the same
statement for its own branches.

### Forcing a square polynomial from the support

Suppose the map is a bijection of the indicated
support sets. If \(\beta\) is the oriented output
point, its square is a polynomial
\[
       \beta^2=Q(\alpha)=c_1\alpha^2+c_2\bar\alpha^2+c_3,
          \qquad c_i\in\mathbb Q(\sqrt2).
 \tag{5}
\]
This follows by applying the inverse linear
coordinates from \(L,W\) to the affine output.
We show that \(Q\) is the square of an affine
linear polynomial, although the signs of the
output square roots were unspecified.

Put \(h=2^{k+2}\) and choose a point \(\alpha_0\)
in the input branch with both coordinates \(u,v\)
of absolute value at most \(h\). It exists by
the box bijection above, or by reducing any
branch point modulo \(h\) in the two coordinates.
The entire translate \(\alpha_0+h\mathbb Z[\sqrt2]\)
preserves the orientation and the height residue.
Use three lines
\[
       \alpha_j=\alpha_0+jh\,w,\qquad
                     w=1,\ \epsilon,\ 1+\epsilon .
\]
Along each line (5) is a polynomial of degree
at most two in \(j\). For the infinite case,
in each real embedding its positive square root
is either constant or asymptotically linear
with error \(O(1/j)\) as \(j\to+\infty\).
Indeed a nonconstant polynomial here is positive
at every integer of both signs, so has degree
two and positive leading coefficient.

Normalize the sign of each algebraic integer
\(\beta_j\) to be positive in the first embedding.
Among five consecutive indices there are three
\(i<j<l\) with the same sign in the other embedding.
Then
\[
       E=(l-j)\beta_i+(j-i)\beta_l-(l-i)\beta_j
 \tag{6}
\]
tends to zero in both embeddings for triples
from sufficiently distant blocks. Its norm is
an integer, hence \(E=0\) there. The three points
are collinear over the field. Squaring their
linear interpolation proves that the quadratic
on this whole line is a square polynomial.

For the finite case the same conclusion follows
with the following explicit bounds. Use indices
\(0\le j\le H=2^{K/2-k-10}\). Both input coordinates
are bounded by \(h(H+1)\), giving \(L<R\) throughout.
At the integer samples both embedded absolute
values of \(\beta_j\) are bounded by
\(B_0=2^{K/2+3}\), from the output radial bound.
In the middle half of \([0,H]\) remove intervals
of radius \(s=H/64\) about the real parts of all
complex roots of both embedded polynomials.
There are at most four roots in total. At least
\(3H/8\) of length remains in at most five
intervals, so one contains five consecutive
integers with their intervening real segment.

On that segment each embedded polynomial is
strictly positive. Its positive square root
\(f\) is bounded by \(2B_0\), since each linear
factor changes in absolute value by a ratio at
most \(1+4/s\) from the first sample. Logarithmic
differentiation over its at most two roots gives
\[
 \left|f''/f\right|
 \le \tfrac14(2/s)^2+\tfrac12(2/s^2)=2/s^2 .
\]
The same sign selection as before and Taylor's
formula at \(j\) bound each embedding of (6)
by \(64\sup|f''|\le256B_0/s^2\). This is at most
\(2^{-K/2+2k+43}<1\). Thus (6) vanishes also
for this finite interval, proving the same
square-polynomial conclusion.

Write \(Q(\alpha_0+w)=Q_0+Q_1(w)+Q_2(w)\)
by homogeneous degrees. The three line identities
give \(Q_1(w)^2=4Q_0Q_2(w)\) on the two basis
vectors and their sum. A binary homogeneous
quadratic vanishing there is identically zero.
Since \(Q_0=\beta_0^2\ne0\), it follows that
\[
       Q(\alpha_0+w)=
            \left(\beta_0+Q_1(w)/(2\beta_0)\right)^2 .
\]

### Identifying the multiplier and testing the boundary

In the independent coordinates \(\alpha,\bar\alpha\)
write this affine square root as
\(a\alpha+b\bar\alpha+c\). The missing cross and
linear terms in (5) give \(ab=ac=bc=0\).
The map is nonconstant, so the root is
\(z\alpha\) or \(z\bar\alpha\). The conjugation
case can be handled by first conjugating the
input points. For the multiplier, \(z\alpha_0\)
and \(zh\) are integral using the first two
samples on the first line, allowing either
sign. Since \(\mathrm N(\alpha_0)\) is odd,
\((\alpha_0,h)=1\), hence \(z\) is integral.
Surjectivity on the output branch gives the
same argument for \(1/z\), using a small output
point and its translate by \(h\). Thus \(z\)
is a unit of \(\mathbb Z[\sqrt2]\).

These units are \(\pm\epsilon^j\). For example,
normalize a unit in the first embedding into
\([1,\epsilon)\) by a sign and a power of
\(\epsilon\). Its other embedding has absolute
value at most one. Writing it as \(a+b\sqrt2\)
shows \(|b|<2\), and the norm equations for
\(b=0,\pm1\) leave only \(1\) in this interval.
Modulo two, \(\epsilon^2=1\bmod2\) while
\(\epsilon\ne1\bmod2\). The oriented inputs and
outputs all equal \(1\bmod2\), so the exponent
is even. The overall sign disappears on squaring.
The resulting exponent maps are exactly (1)
and (2), with the full second coordinate in the
latter case supplied by composition with \(C\).

### A common region missed by all the other unit images

For any nonidentity map from this list, write
\(L'=aL+bW\). We have \(a\ge3\). For powers
this follows from \(A\ge17\) at \(t\ne0\).
For reflections the coefficient \(3A-4B\) is
\(\cosh((4t-2)\log\epsilon)\ge3\).
In both cases \(a^2-2b^2=1\). Take the rectangle
\[
 .80\sqrt R\le u<.81\sqrt R,\qquad
 .33\sqrt R\le v<.34\sqrt R .
\]
Throughout it \(.74R<L<.78R\) and \(|W|<.03R\).
Thus **every** nonidentity map sends every one
of these points to \(L'\ge a(L-|W|/\sqrt2)>2R\).
This proves the finite claim and rules out a
nontrivial Gaussian shell rotation in this model.

Indeed the box bijection gives \(2^{k+1}\)
oriented residue pairs modulo \(h\) in each
branch, from the two lifts of the height and
all \(2^k\) address residues. Each residue pair
occurs at least \(\lfloor\sqrt R/(100h)\rfloor^2\)
times in this rectangle. Since \(h=2^{k+2}\)
and \(R>2^{K-6}\), their total is above
\(2^{K-k-25}\) in **each branch**. Even choosing
a different unit action for each individual term
cannot cover these terms from other branches
inside the same cut, since the inverse of a
nonidentity action also belongs to the list.
This last argument allows arbitrary use of the
listed unit maps on pieces. The classification
of affine maps was for entire branches.

## Orbit sums at the actual match

Let \(p=(L,W)\) and \(q=(3L_2,-3W_2)\) be an
ordered pair of physical factor terms, with
\[
       p+q=(2y_*,2x_*),\qquad
       y_*=2(n+3n_2+1),\quad x_*=1+4(e-3e_2).
\]
Keep \(0\le n\le Y,\ 0\le3n_2\le Y\).
Use the [whole-row sampling law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
with even \(y\) prime to three. For \(y=2^j m\)
with \(m\) odd the [integer shell count](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
of pairs satisfying \(y_*=y\), before imposing
the address test, is
\[
 A_y=2^{j-1}\sigma_1(m)\ge y/2>2^{K-5}.
 \tag{7}
\]
Indeed \(y\ge175T'/1024>(175/2048)2^K\).
All orbit bounds here count integer pairs before
cancellation. No distribution of the pairs
inside the shell is assumed.

### Simultaneous and independent actions

For simultaneous powers use \(D^t\) on the first
factor and \(D^{-t}\) on the second. For a
simultaneous reflection use \(D^t C\) on the
first and \(D^{1-t}C\) on the second. Negating
the second address coordinate conjugates these
two second-factor matrices to the corresponding
first-factor matrices. Thus \((y_*,x_*)\)
changes respectively by
\[
 \begin{pmatrix}A&B\\2B&A\end{pmatrix},
 \qquad
 \begin{pmatrix}a&b\\-2b&-a\end{pmatrix},
 \quad a=3A-4B,\ b=2A-3B .
\]
Both preserve \(2y_*^2-x_*^2\). At the same
height the address can only be \(x_*\) or
\(-x_*\), and \(x_*=1\bmod4\) excludes the
second. A nonidentity power has no nonzero fixed
vector. A reflection would require
\((a-1)y_*+b x_*=0\), impossible modulo four
since \(a-1=b=2\bmod4\), \(y_*\) even and \(x_*\)
odd. Each simultaneous orbit therefore contains
**at most one** exact height match.

Now permit independent powers and reflections
on each factor. In a single full orbit the radial
values have the form
\[
    (Z/\sqrt2)\cosh(c+2j\log\epsilon),\qquad j\in\mathbb Z.
\]
Even indices come from powers and odd indices
from reflections, using evenness of the hyperbolic
cosine. On either side of zero in the argument,
successive values moving away from zero grow by
at least \(\cosh(2\log\epsilon)=3\). Hence at
most two \(L\) are in \([y,2y]\). At a given
radius the invariant \(Z^2=2L^2-W^2\) determines
\(W\) up to sign, and \(W=-1\bmod8\) chooses
one. The statement also holds for \(3L_2\)
with the second factor's own invariant.
For \(L+3L_2=2y\) at least one side is in
\([y,2y]\) and the other is determined. Thus
each product of orbits contains **at most four**
exact height matches. Even charging one operation
per occupied product orbit before the address
test requires \(A_y/4>2^{K-7}\) operations.

### Balanced labels and the cost of a shifted step

Take \(\ell+1\) bits of height and \(\ell\) of
address, \(S=\operatorname{diag}(2^{\ell+1},2^\ell)\).
The two input vectors are \(z_1=(n,e)\) and
\(z_2=(Y-3n_2,b_0+3e_2)\), where
\(b_0=(x_0-1)/4\). A low match is
\(z_1=z_2\bmod S\), equivalently
\[
        p+q=(2y,2x_0)\pmod{2^{\ell+3}}
        \quad\text{in both coordinates}.
 \tag{8}
\]
For the [joint compression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md)
write \(c_r=(T_r,S_r)\) for the CRT shifts at
label \(r=[z]_S\). An affine step \(z'=Hz+d\)
on either input has the exact induced form
\[
 \widehat z'=S^{-1}HS\,\widehat z+
         S^{-1}(Hc_r+d-c_{r'}),\qquad
 \widehat z=S^{-1}(z-c_r),\qquad r'=[Hr+d]_S .
\]
Here \(S^{-1}HS\) is integral. For example the
linear part of (1) gives the radial matrix
\(\left(\begin{smallmatrix}A&B\\2B&A\end{smallmatrix}\right)\).
On the right input first conjugate the affine
map by \(z\mapsto(Y,b_0)+\operatorname{diag}(-3,3)z\).
Its linear part is integral as well, since the
common factor three cancels. The correction uses
both the old and new shift. A string of steps
telescopes to the same formula for the composed
affine map. This still requires the endpoint labels
and their CRT shifts. On an equal-label pair the
common shift cancels at the match. At unequal
labels the preceding local obstruction precludes
an exact compressed hit.

For a simultaneous power taking one low match
to another, the change in \(y_*\) is
\((A-1)y_*+Bx_*\), of valuation exactly
\(2+v_2(t)\) if \(t\ne0\). Equation (8) therefore
forces \(2^\ell\mid t\). A reflection changes
\(y_*\) by two modulo four. For \(\ell\ge26\)
the physical bound \(|t|<2^{26}\) gives at most
one low match in each simultaneous orbit.

### Independent orbits after just the low test

Suppose two points of a product of orbits pass
(8). Denote changes from the first to the second
by \(\Delta\). Both \(Q(p)\) and \(Q(q)\) are
unchanged for \(Q(L,W)=2L^2-W^2\).
Write \(T=p+q\) and use the bilinear form
\(\langle v,w\rangle=2v_1w_1-v_2w_2\).
In \(Q(q)=Q(T)+Q(p)-2\langle T,p\rangle\),
the change in \(Q(T)\) is divisible by
\(2^{\ell+4}\), since \(\Delta T\) is divisible
by \(2^{\ell+3}\). Consequently
\(\langle T,\Delta p\rangle=0\bmod2^{\ell+3}\),
or
\[
        2y_*\Delta L-x_*\Delta W=0\bmod2^{\ell+2}.
\]
If \(a=v_2(\Delta L)\le\ell\), then \(a\ge2\)
by orientation and \(v_2(\Delta W)\ge a+2\).
In the identity
\[
   4L\Delta L+2(\Delta L)^2-2W\Delta W-(\Delta W)^2=0
\]
the first term would have strictly lowest
valuation. Thus \(2^{\ell+1}\mid\Delta L\),
and likewise \(2^{\ell+1}\mid\Delta L_2\)
by (8). Within a power orbit, (4) requires
\(2^{\ell-1}\mid t\) for a nontrivial change.
For \(\ell\ge27\) this is impossible at the
physical cutoff. Each individual orbit is
the union of at most two power orbits, so again
there are at most four low-matched pairs per
product orbit.

### Almost all exact height pairs are already isolated

For \(255\le\ell\le1617\), fewer than
\[
                   2^{K+1+(221-\ell)/2}
 \tag{9}
\]
exact height pairs have **any other** pair
in their product orbit with the same \(p+q\)
modulo \(2^{\ell+3}\), including companions
at a different height. Use each height pair's
own odd \(x_*\) in place of \(x_0\) in (8).
The proof above works for every such value.
At \(\ell=255\) the exception count is below
\(2^{K-16}\), a fraction below \(2^{-11}\)
of the complete integer shell (7). The fraction
is relative to that shell before conditioning
on any particular low address.

Indeed a distinct companion has to use a
reflection \(D^t C\) on at least one changed
factor. Its radius satisfies
\[
          (a-1)L+bW=0\bmod2^{\ell+1},
             \qquad v_2(b)=1 .
\]
For fixed \(n\) modulo \(2^{\ell+1}\) this
determines \(W\bmod2^\ell\), hence at most one
\(e\bmod2^{\ell-3}\). The full oriented box of
side \(2^{K/2+2}\) contains both input disks
and has \(2^{K+1}\) points. Its height and
address residues are jointly uniform at these
precisions by the square bijection. For a
reflection the same hyperbolic bound as for
powers gives \(|t-1/2|<2^{26}\), because its
radius is \((Z/\sqrt2)\cosh(c-(4t-2)\log\epsilon)\).
There are at most \(2^{27}\) possible integers
\(t\). The union of exceptional input points
in each factor therefore has size
\(E\le2^{K+31-\ell}\).

At each of these first endpoints the number
of partners at the exact requested height is
at most \(\tau(L_2)\). The sum of squared partner
bounds over all first endpoints is bounded by
\(\sum_{L+3L_2=2y}\tau(L)\tau(L_2)^2<2^{K+190}\)
by the [third divisor moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpaired.md).
The exchanged inequality holds as well.
Cauchy's inequality gives fewer than
\(\sqrt{2^{K+31-\ell}\,2^{K+190}}\) height pairs
for each choice of the changed side, proving (9).
No uniformity of the exact height pairs is
required.

This rules out a gain from cancelling many
interior matches of a single orbit at fixed
height. An algorithm using other information
to locate a sparse set of useful orbits need
not enumerate the orbits counted in (7).

The results are algebraic bounds. No target-size
series, statistical fit or hardware experiment
is used here. The [404-request budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
still has to pay for any enlarged input windows,
the treatment of the branch-dependent shifts
and the final evaluation. The identities alone
give no measured change to discovery time.
