# Digit ranks of the actual top coefficients

## Protocol · 2026-12-19

Test a possible shortcut for evaluating the [two-ended
recurrence](quadratic_line_radius_strip_singular_pascal.md).
Can the low and high digits of the requested coefficient of
the **fixed** top vector be processed independently, with a
small binary linear state between them? Allow different
transition matrices at every bit. Predict full row rank at
a long interior cut of the finite prefix. Try both the
[polar kernel](quadratic_line_radius_strip_singular_fermat.md)
and its compressed cubic counterpart. Use conjugates of
the actual coefficient function and an explicit finite
precision bound. The required rank is for recovering this
intermediate vector at arbitrary indices.

* Check the change of basis against direct odd-square
  projections and the compressed recurrence through 128
  coefficients at heights 2, 4, 6 and 32 at fresh height 8.
  Check what happens on dropping the residual unit.
  Record the ranks at powers of two up to the square root
  of the available precision, without requiring saturation
  outside the theorem's range.
* Test the diagonal permutations modulo \(3^j\) through
  \(j=6\). Check all witness classes allowed by the size
  inequality through heights 6, 8, 10, then fresh 12.
  Use direct odd-square counts to verify each marker.
  Reject either identity on a discrepancy. Evaluate
  production inequalities by small integer comparisons
  only. Use a low-priority thread.

## Result

At ternary height \(h=42000000\), for **each** of the two
fixed sequences \(C=K_h\) and \(C=A_{h-1}\), take
\[
 k=33000000,\quad W=2^k,\qquad N=2^{232500000}.
\]
The binary matrix
\[
             \left([z^{Wj+a}]C(z)\right)_
                 {0\le a<W,\ 0\le j<N}
\]
has rank **\(2^{33000000}\)**. The entire rectangle
fits inside the top prefix for the scalar on every
production center. This also rules out small
position-dependent linear matrices for arbitrary digit
queries on that prefix. A product of matrices indexed
by the successive bits would factor the displayed
matrix through its state space at the cut. The result
allows arbitrary computation on each side of the cut
when the two results are paired linearly.

The argument fixes the top target *before* proving the
rank. The older [inner table bound](quadratic_line_radius_strip_singular_port.md)
varies both endpoint orders of an interior block.
The present theorem leaves open contracting just the
particular output against the lower part of the tower.
It also allows a different order of the input bits or
a nonlinear algorithm for a single coefficient.

## Putting both vectors in the same form

Let \(h\ge2\) be even, \(r=3^h\) and
\(F(t)=\sum_{u>0,\ u\ {\rm odd}}t^{u^2}\). With \(Y=F(t^r)\)
and \(a_n=[t^n]F(t)^5\), set
\[
 H_c(Y)=\sum_{\omega^r=1}\omega^{-c}F(\omega t)^5
       =\sum_{n=c\bmod r}a_n t^n .
\]
The root sum has no normalization factor in characteristic
two. Use the following two choices of coordinate, designated
by \((Y,b)\).
\[
 \begin{array}{c|cc}
 C(z)&Y& b\\ \hline
 K_h(z)& z& 0\\
 A_{h-1}(z)& z(1+z)^3& 7
 \end{array}
 \qquad
 \boxed{ C(z)^8=z^{-4-1/r}(1+z)^{-b}H_1(Y). }
\]
All fractional units take the branch of constant term
one. For the first row this is the [projection
identity](quadratic_line_radius_strip_singular_fermat.md).
For the second row put \(i=h-1\), \(a=(L-1)/r-4\).
The functional on \(G(Y)\) at that stage is
\([Y^a]K_h(Y^8)G(Y)\). Indeed the admissible polar orders
are \(a-8j\), and the functional is zero off that
progression. Since \(z(1+z)^3\) has compositional order
one, arbitrary test series in \(z\) are included.
Changing variables gives
\[
 \ell_i(z)=z^{d_i-a}(1+z)^{-3a-1}K_h(Y^8).
\]
Here \(d_i=\lfloor(L-13)/r\rfloor\), \(L=1\bmod r\),
and \(d_i-a=\delta_i\) because \(a=3\bmod8\) and
\(0\le d_i-a\le3\). In the required prefix
\(-3a-1=11+3/r-3L/r\) permits dropping the last
term by Frobenius. Strip \(z^{\delta_i}(1+z)^6\)
as in the [compressed recurrence](quadratic_line_radius_strip_singular_pascal.md).
This gives
\[
 A_i(z)=(1+z)^{(5+3/r)/8}K_h(z(1+z)^3).
\]
The unit exponent has odd denominator since \(r=1\bmod8\).
Taking eighth powers yields the second row. These formulas
define the continuations of both series. Only finite
prefixes will be used for the rank claim.

## Rotating the residue by a field automorphism

Over algebraically closed constants of characteristic two,
the following is available for every \(c=1\bmod3\) modulo \(r\).
There is an automorphism over the rational field in \(Y\)
which fixes \(z\) and sends \(H_1\) to \(H_c\). Here is
a proof using Tate uniformization. The input is the
standard Tate-curve theorem (for example Silverman,
*Advanced Topics in the Arithmetic of Elliptic Curves*,
Chapter V), together with the Weil pairing.

Use \(E:y^2+xy=x^3+Y\), whose \(j\)-invariant is \(1/Y\).
Over the local field with \(q=t^r\) it is the Tate curve
of parameter \(q\). Indeed the standard Tate equation
has right side \(x^3+a_4 x+a_6\). Translating \(y\) by
\(a_4\) gives constant \(a_6+a_4^2=\Delta(q)=F(q)\),
since \(c_4=1\) in this characteristic. Equivalently the
Tate invariant satisfies \(j^{-1}=\Delta/E_4^3=F(q)\)
by Jacobi's identity and \(E_4=1\bmod2\).

Choose the basis \(P=\zeta_r,\ Q=q^{1/r}\) of \(E[r]\)
in the multiplicative uniformization, with \(\zeta_r\)
primitive. In this paragraph \(P,Q\) denote torsion
points. The local Galois action \(t\mapsto\zeta_r^j t\)
supplies every upper transvection \(Q\mapsto Q+jP\).
The global image is contained in \(\mathrm{SL}_2(\mathbb Z/r)\)
by the Weil pairing, and contains this local action.
Some global element moves the line of \(P\) modulo three.
Otherwise the quotient by its order-three subgroup
would be defined over the base, forcing \(Z=F(q^3)\)
to be rational in \(Y\). In fact
\[
 Y=z(1+z)^3,\quad Z=z^3(1+z),\quad
 T=Y+Z=z(1+z),\quad z=(T^2+Z)/T
\]
in the second coordinate. These relations follow from
the two-step parametrization, and \(Y\) has degree four
as a rational map from the \(z\)-line. Thus \(Z\) cannot
be rational in \(Y\).

For that element the first column has unit lower entry.
Premultiplying by an upper transvection sends the first
column to \((0,u)^t\) with \(u\) a unit. Conjugating the
upper group by this element supplies all lower
transvections, with parameters \(-u^2j\). The two groups
give the diagonals \(\operatorname{diag}(a,a^{-1})\)
for every unit \(a\). For instance multiply
\(w(a)w(-1)\) with \(w(a)=U_a L_{-a^{-1}}U_a\), where
\(U,L\) are the upper and lower transvections.

The order-\(r\) subgroup generated by \(Q+jP\) gives a
quotient of Tate parameter \(\zeta_r^j t\), hence inverse
invariant \(F(\zeta_r^j t)\). The diagonal permutes these
subgroups by \(j\mapsto a^2j\) and fixes the order-three
subgroup giving \(Z\). It therefore fixes both coordinates
\(z\) and sends \(H_1\) to \(H_{a^{-2}}\). Every
\(c=1\bmod3\) is such an inverse square by lifting a
simple root at three. Lifting the action to a separable
closure may multiply \(z^{1/r}\) by a constant phase.
This has no effect on nonvanishing.

## No silent linear combination

Write \(U_M\) for extraction of degrees divisible by \(M\)
with division of degrees by \(M\). All inputs at the
original branch are binary. Set \(D=8W\). For every
nonzero binary polynomial \(P(z)\), if \(468W^2<r\) then
\[
                         U_W(P C)\ne0.
\]
Apply \(k+3\) iterations of the Cartier operator to
\[
           P(z)^8 z^{-4-1/r}(1+z)^{-b}H_1(Y)\,dz/z .
\]
At the original cusp this gives \(U_W(PC)\,dz/z\).
Cartier on a logarithmic differential selects multiples
of \(D\), divides indices by \(D\) and takes \(D\)-th
roots of coefficients. This description holds also
for Laurent series. The operator commutes with
automorphisms and separable pullback. For one step
this follows from the unique decomposition of a function
as \(f_0^2+z f_1^2\) in a separable function field,
returning \(f_0\,dz/z\). Thus vanishing would persist
after every diagonal action above.

Let \(i=\operatorname{ord}P\). Choose \(n=13w^2\) with
\[
 (w,39)=1,\qquad n=1+(4-8i)r\bmod D,\qquad n\le468W^2 .
\]
The required square class after dividing by 13 is one
modulo eight. It has an odd root modulo \(8W\), with a
representative of absolute value at most \(2W\) by sign
and period \(4W\). Among this root and its two neighbors
at distance \(4W\), at most one is excluded by each of
three and 13. The absolute value of a survivor is at
most \(6W\). Thus \(n<r,\ n=1\bmod3\) and \(a_n=1\).
For the last statement, the two-squares formula gives
\(r_2(n)/8\) positive representations by \(x^2+4y^2\)
with both variables odd. The only even factor in the
split-prime divisor product is the two from 13, so that
count is odd.

Send \(H_1\) to \(H_n\). At the \(t\)-cusp this new sum
starts exactly at \(t^n\), as \(n<r\). In either coordinate
\(z=t^r+\cdots\), and \(dz/z\) has a nonzero constant
coefficient relative to \(dt/t\). Hence the conjugated
differential starts at logarithmic index
\[
                      n-1+(8i-4)r=0\bmod D .
\]
Its first term survives Cartier. This proves nonvanishing
even for a polynomial of arbitrarily high degree.

## A finite prefix certificate

A dependence of the \(W\) rows on columns \(0\le j<N\)
gives a nonzero polynomial \(P(z)=\sum_{a=0}^{W-1}
\lambda_a z^{W-a}\) with \(\operatorname{ord}U_W(PC)\ge N+1\).
We show this would force
\[
                  N+1\le(6D+5)r^2D^2 .
\]

Set \(\eta=0\) in the polar coordinate and \(\eta=1\)
in the other. Then \(dz/z=(1+z)^\eta dt/t\), because
\(F\) is supported on odd powers and \(r\) is odd.
Choose \(0\le\alpha,\beta<D\) with
\[
 \alpha=-4-1/r\bmod D,\quad\beta=\eta-b\bmod D,\quad
 g=(-4r-1-r\alpha)/D,\quad e=(\eta-b-\beta)/D .
\]
Both \(g,e\) are integers, \(g<0,\ e\le0\).
In both cases use \(T=Y+Z\), \(Z=F(t^{3r})\). Form
\[
             B_*(t)=T^{3D}P(z)^8z^\alpha(1+z)^\beta H_1(Y).
\]
It is a polynomial in \(Y,Z,H_1\) of weighted degree
at most \(6D+5\) with weights \(1,1,5\). In the second
coordinate both \(z\) and \(1+z\) have numerator degree
at most two over \(T\), and their combined degree is
at most \(3D\). In the first coordinate \(z=Y\) already.
Pulling the \(D\)-th powers through Cartier gives
\[
 U_D(B_*)=T^3 z^{-g/r}(1+z)^{\eta-e}
                     (U_W(PC))(z(t)).
\]
Indeed the differential before selection has coefficient
\(T^{-3D}z^{Dg/r}(1+z)^{De}B_*(t)\) relative to \(dt/t\).
Thus the displayed series is nonzero and has order at
least \(r(N+1)\). Its undivided projection onto \(D\mid n\)
has order at least \(Dr(N+1)\).

Lift \(Y,Z\) by the discriminant at levels \(r,3r\)
and \(H_1\) by projecting the fifth power of the
discriminant onto indices one modulo \(r\). Use powers
of \(E_4\) to bring the polynomial to weight \(12(6D+5)\)
without changing its reduction. Project onto \(D\mid n\)
by averaging translates in characteristic zero. The lift
has integral coefficients and is modular on
\(\Gamma_1(rD)\cap\Gamma_0((rD)^2)\). Indeed the first
projection uses shifts of denominator \(r\), the second
denominator \(D\). Conjugation by the latter translations
takes this group into \(\Gamma_1(r)\cap\Gamma_0(r^2)\),
which also supports both dilated discriminants since
\(3r\mid r^2\). These rational changes preserve
holomorphy at cusps. The index is at most \((rD)^3\).
The [coset-product Sturm argument](quadratic_line_radius_strip_singular_curve.md)
therefore bounds the initial order by \((6D+5)(rD)^3\).
Dividing by \(Dr\) proves the finite bound.

## Production arithmetic and controls

The small comparisons \(2^{158}<3^{100}\) and
\(3^{500}<2^{793}\) give
\(66360000<\log_2 r<66612000\). Thus \(468W^2<r\) and
\((6D+5)r^2D^2<2^{232224012}<N\).
The full prefix has length \(WN=2^{265500000}\).
For the compressed state \(n_{h-1}+1\) exceeds
\(2^{332192822}/3^{h-1}\). For the scalar polar kernel
the available index is \((A-B-1-4r)/(8r)\).
Both ranges contain this prefix, and \(h\le69863447\)
ensures \(L=1\bmod r\) on every actual row.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_tate.py
~~~

The [finite checks](quadratic_line_radius_strip_singular_tate.py)
compared 416 coefficients recovered from positive odd
squares against the Pascal circuit. All agreed. Omitting
the unit in the basis change changed 223 bits. All 728
diagonal multipliers had the stated action on the phase
indices. All 82 witness classes gave the required odd
marker, including the fresh 63 at height 12. These small
controls check the formulas. The large rank follows
from the proof.

| Height | Width | Polar ranks at 2, 4, 8 rows | Compressed ranks |
| ---: | ---: | --- | --- |
| 2 | 128 | 2, 4, 4 | 2, 3, 4 |
| 4 | 128 | 2, 4, 8 | 2, 4, 8 |
| 6 | 128 | 2, 4, 8 | 2, 4, 8 |
| 8 | 32 | 2, 4 | 2, 4 |

The M4 run used .13 CPU seconds, .17 elapsed seconds,
32,423,936 bytes peak RSS. No production powers, GPU
or cloud runs. The last unresolved operation is to pair
the two endpoint functions cheaply without recovering
arbitrary entries of either. The rank result gives no
change to the [annual probability and budget](quadratic_line_radius_strip_singular_descent.md).

## Additional protocol · both endpoint factors present

After the fixed-vector trials, extend the rank test to the
actual coefficient of a product. Use the same cut and prefix.
Allow every requested terminal exponent. Try to replace
the large lower factor by its leading term *after changing
coordinates* and prove nonvanishing of the needed residue
before the first correction. Check the exact location of
the first surviving term and its transfer between the
two coordinates. For \(h=2,4\), then fresh 6, set
\(s=h+3,\ b=1,9,33\), width 27 before the first possible
correction. Use the 2, 4 and 8 residue cuts, all nonempty
binary masks of the rows, and record any missing examples.
Compare both coordinates through this width. Verify that
placing the leading-term shortcut directly in the polar
coordinate can fail. These checks concern the coordinate
identity even where the rank theorem's size bounds fail.

## The same full rank with both endpoints imposed

For every main-row terminal exponent \(b=M+1+8l\)
let \(e=B/r\) and define
\[
 V(Y^8)=\phi_e(Y)/Y^e,\qquad
 U(x)=K_h(x)V(x)^b,\qquad
 \delta_l=(L-1-4r-Bb)/(8r).
\]
The desired output is \([x^{\delta_l}]U(x)\). The same
\(W\)-by-\(N\) rectangle of **the product \(U\) itself**
has full row rank. This prefix fits the requested range
for every \(l<J\), including the scalar, since
\(\delta_l\ge e-(4r-4)/(8r)-1\) there and \(WN<e-2\).
The rank statement for the continued product at \(l=J\)
can extend beyond the needed coefficients.

### A witness in a prescribed dyadic residue

Let \(P\) be a nonzero binary polynomial of degree below
\(2W\). The series \(P(Y)^8H_1(Y)\) in \(t\) has a nonzero
term in the class \(-Bb\bmod D\). To show this, choose
\(a\) with \(3ra=Bb\bmod D\). As \(r=1\bmod8\),
\(B=3\bmod8\) and \(b=1\bmod8\), one has \(a=1\bmod8\).
Take
\[
       R(t)=\sum_{\substack{u>0\ {\rm odd}\\ u^2=a\bmod D}}
                         t^{r u^2}.
\]
For a square root \(j\) of \(a\), this is \(Y\) times
the eighth power of the signed class \(R_{j,D/2}(Y)\)
in the [dyadic extension](quadratic_line_radius_strip_singular_separation.md).
It lies in a Galois extension of two-power degree. For
this purpose the successive quadratic sibling equations
already suffice, by taking their normal closures.

The diagonal automorphisms above can be lifted to fix
that extension. Indeed lift each transvection separately
to the compositum, then raise the lift to a power one
modulo \(r\) and zero modulo the order of the dyadic
group. This preserves the transvection, whose order
divides \(r\), and makes the restriction to the dyadic
field trivial. Take products to obtain the diagonal.

Apply Cartier at modulus \(D\) to
\(R^3P(Y)^8H_1(Y)\,dt/t\), where \(dt/t=dY/Y\).
For \(i=\operatorname{ord}P\), choose
\(n=13w^2=-Bb-8ri\bmod D\), prime to three with
\(13\nmid w\) and \(n<r\), by exactly the earlier
square-root argument. The target class is five modulo
eight. On sending \(H_1\) to \(H_n\) the initial
logarithmic index is \(3r u_0^2+8ri+n\), divisible
by \(D\), with \(u_0\) the least parameter of \(R\).
Thus Cartier is nonzero also on the original branch.
All terms of \(R^3\) have residue \(Bb\bmod D\).
The asserted progression of \(P(Y)^8H_1(Y)\) is therefore
nonzero.

Let \(m\) be its first index. Apply the same modular
lift and Sturm argument to this progression, using
weight \(12(2D+5)\), without the factor \(R^3\).
A nonzero residue uses a translated average with
the corresponding roots of unity as coefficients.
It still has integral Fourier coefficients. We obtain
\[
                    m\le(2D+5)(rD)^3<8B.
\]
The last comparison follows from
\(3\cdot66612000+4(k+3)+2<332192789\).
Thus \(F(t^B)^b=t^{Bb}(1+O(t^{8B}))\) gives an
**exact** first hit \(Bb+m\) on projecting the full
product onto indices divisible by \(D\).

### Bringing the hit back to the product

A putative dependence uses
\(P_0(Y)=\sum_{a=0}^{W-1}\lambda_a Y^{W-a}\).
Write \(\sigma=\delta_l\bmod W\) and take
\(P=Y^\sigma P_0\). This polynomial has degree below \(2W\).
By the formula for \(K_h\),
\[
 P(Y)^8H_1(Y)F(t^B)^b
       =Y^{L/r-8(\delta_l-\sigma)}(P_0(Y)U(Y))^8.
\]
The first factor is a \(D\)-th power on the \(t\) branch.
Indeed \(Y=t^r\) times a unit, \(D\mid L\), \(r\) is odd
and \(W\mid\delta_l-\sigma\). Also \(dY/Y=dt/t\).
If \(U_W(P_0U)\) vanishes through index \(N\) then the
undivided projection on the left must have order at least
\[
     L-8r(\delta_l-\sigma)+Dr(N+1)
                 =Bb+1+4r+8r\sigma+Dr(N+1).
\]
This exceeds \(Bb+m\) by the previous bound on \(N\).
The contradiction proves full row rank. The proof uses
the initial term of the lower factor only in the
\(t\)-coordinate. It imposes both actual endpoint orders.
It gives no lower bound on evaluating the single index
\(\delta_l\) without supporting other indices.

### Additional controls

In the small checks write \(x=t^{8r}\),
\(T_0(x)=\sum_{i\ge0}x^{i(i+1)/2}\), \(Y^8=xT_0(x)^8\).
After removing \(t^{Bb+1+4r}\), a term of index \(j\)
in \(P U\) becomes \(x^jT_0(x)^{4+1/r+eb+8j}\).
For \(j=\sigma\bmod W\) the exponent is zero modulo
\(D\). The first retained index agrees in both coordinates.
An initial check compared all retained coefficients without
the unit and failed. The corrected check applies that unit
to every term, keeping the original comparison as a control.

All 2,457 projections then agreed, including their first
hits. Of these 474 had no hit at this short precision.
The unscaled comparison failed on 19 masks. Dropping
the lower unit directly in the polar coordinate instead
changed 118 bits across nine products of width 27.
The failed and corrected extensions used .26 and .20
CPU seconds, .39 and .24 wall seconds. Including the
earlier checks, the total was **.59 M4 CPU seconds**,
.80 elapsed seconds and 33,505,280 bytes peak RSS.
The independent researchers checked the transvections,
the finite certificate and the shift at the final cut.

### A common bound including the last endpoint

The smaller choice \(h=14000000,\ k=11000000,\ N=2^{77500000}\)
satisfies all the preceding witness and Sturm inequalities.
At this height \(A-B-1-8BJ\) is a positive multiple of
\(3^{69863447}\). Therefore
\[
       \delta_J\ge(3^{69863447-h}-4)/8>2^{88538264}
                     >WN=2^{88500000}
\]
using \(3^{53}>2^{84}\). This gives full rank
\(2^{11000000}\) inside the required prefix at **every**
endpoint including the last. The final integer-bound
replay repeated all the controls in .22 CPU seconds,
.27 elapsed seconds, 32,964,608 bytes peak RSS. Total for
this note **.81 CPU seconds** and 1.07 summed wall seconds,
peak RSS 33,505,280 bytes.
