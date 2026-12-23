# Lifting the two high norm coordinates together

## Protocol · 2026-12-19

At the [unmasked draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
try to identify an actual hit from just one low tuple at
\(l=K/3-1600000\), with the entire center and start available.
Use the [two affine congruences](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
first. Then exploit the real quadratic subfield to keep
two real linear, three real quadratic and one signed slot
column, eleven integer unknowns in all. Relax the three
products to independent unknowns and seek a short solution
of the two exact high equations. Require recovery of the
linear coordinates alone. Bound the probability of losing
any actual tuple over 4,096 draws by counting short linear
collisions after translating back to the true tuple.
Charge all low classes, reduction and exact validation.

On small genuine progression data check the height, signs,
selector, absolute norm, both high relative coordinates,
the real determinant divisibility, integral column
identities, rank, kernel index and reconstruction. Include
a wrong-address control. Check a narrow precision where
the relaxed system has spurious solutions. Use all small
tuples on two dimensions and independently generated
larger legal inputs with disjoint dimensions, fixed seed
132911. Compare the eleven-column solve with affine
rounding on the same input and test the shifted trace
identity on differences. Reject any failed identity, and
charge an uncertified recovery as a possible failure. Use
a single low-priority core and no production-size powers.

### Fixed small controls

Check the columns on every legal tuple at \((K,d,l,s)=
(4,4,2,0),(6,4,2,2)\), and solve on the first eight
tuples at each height. To plant larger tuples without a
large search, lift the absolute norm through \(d/2\)
then adjust the high coordinates using its one linear
condition. Use four positive and four negative \(x\)'s
at each \(K=96,192,384\), with \(h=K/3,\ d=2h,\ s=2\)
and \(l=h-2,h-4,h-6\) respectively. Try \(l=16\)
on the first group as an undersized control. Compare
the exact high columns with affine rounding. The small
runs use the natural coefficient scale \(2^{(K-3l)/2}\)
instead of the large safety margin in the proof.

### Certificate refinement after the first two replays

At \(K=384\), all eight actual tuples were recovered.
Only three fit the toy coefficient scale, and their three
kernel certificates passed. Replace this scale in a final
control by an upper computed from \(y\), the affine origin
and the chosen tangent pair, valid for every compatible
tuple. Test \(K=384,768,\ c=6,8,\ l=K/3-c\) on eight
fresh legal samples split evenly by sign at each height.
Require certified recovery and rejection of the address
with its top free bit toggled whenever the kernel test
passes. Record a small-width failure of the certificate
even when rounding succeeds.

## Result

For \(K=166490646,\ d=111490646,\ T=2^K,\ q=2^s,\ 0\le s\le24\)
put
\[
  l=K/3-1600000=53896882,\quad m=2^l,\quad
  P=(K-3l)/2+500=2400500,\quad L=2^P .
\]
There is a test on **one low tuple** modulo \(m\), the
center \(y\) and start \(x_0\). It can certify that no
lift contributes anywhere on this signed row, or recover
and certify the unique lift. The probability that **any
actual tuple** lacks the certificate in 4,096 draws is
below \(2^{-339}\). For a uniform feasible low tuple on
a random draw the probability of lacking the certificate
is also below \(2^{-339}\). These statements use the
[whole-shell law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
and its unconditional integer mass estimate.

The test handles all signed slots together. It requires
a four-dimensional reduction, an eleven-row integer
elimination with two columns, then a rank-nine reduction.
It uses the full high center and address for the last
right-hand side. For a fixed low target the blanket scan
still has \(3m^2/2>2^{107793764}\) tuples. This improves
the exponent of the [affine scan](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
by 3,200,128 bits. A feasible algorithm to select low
tuples or contract their answers is still required.

### Eleven integer columns

Use \(R=\mathbb Z[\sqrt2]=\mathbb Z[\epsilon]\),
\(\epsilon=1+\sqrt2,\ \omega^2+\omega+1=0\). Bar fixes
\(R\) and conjugates \(\omega\). Use the integral tuple
basis \(1,\omega,\epsilon,\epsilon\omega\), and write
\[
     F(a)=a\bar a,\qquad B(a,b)=a\bar b+\bar a b,\qquad
     [a,b]=(a\bar b-\bar a b)/\sqrt{-3}.
\]
The last expression is an alternating determinant over
\(R\), up to choice of sign. The true relative norm is
\[
        F(\gamma)=\epsilon(x_0+y\sqrt2)+\epsilon(T/q)i,
                    \qquad |i|\le 2q.
\]
In the real basis \(1,\epsilon\) the first target is
\((y,x_0+y)\). The exact height, sign and selector at
three are those of the [positive shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).

For a feasible \(r\bmod m\) form the previous affine
representative \(w\equiv r\bmod m\), satisfying the
two relative target equations modulo \(m^2\). Reduce
it near zero using the tangent
\[
               \Lambda=\{a:B(r,a)=0\bmod m\}.
\]
This is the [rank-four lattice of determinant \(m^2\)](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
It is an \(R\)-module. Any pair of its elements has
\([a,b]\in mR\), since \(r\) is a unit and \(a/r,b/r\)
have zero relative trace modulo \(m\). Choose two
reduced basis vectors \(u,v\) with \([u,v]\ne0\).
Such a pair exists by full rank. Set \(b=[u,v]/m\).
The choice of basis and pair uses \(r\) alone.

For every lift \(\gamma=w+m\eta\) with \(\eta\in\Lambda\),
Cramer's rule gives
\[
          b\eta=uz+vt,\qquad
          z=[\eta,v]/m,\quad t=[u,\eta]/m\in R .
\]
Thus a basis over the real quadratic ring need not be
computed. Put \(A=F(u),\ C=F(v),\ B_0=B(u,v)\).
Multiply the exact difference of norms by \(b^2/m^2\).
The resulting equation in \(R\) is
\[
 \frac{b B(w,u)}m z+\frac{b B(w,v)}m t
    + A p+B_0 h+C f-b^2\epsilon\frac{T}{qm^2}i
    =\frac{b^2}{m^2}\big(\epsilon(x_0+y\sqrt2)-F(w)\big).       \tag{1}
\]
Here \(p=z^2,\ h=zt,\ f=t^2\) on a true lift. The first
two coefficients are integral by tangency. Relax the
three products to independent elements of \(R\). This
gives five pairs of scalar coordinates and one integer
slot. The two rational rows have rank two because \(A\)
and \(\epsilon A\) are independent. In particular (1)
uses six scalar product coordinates in place of ten
products of four unrelated rational coordinates.

### An exact certificate despite the relaxed products

In the four-dimensional reduction check size reduction,
the determinant and the adjacent Gram–Schmidt squared
length inequalities \(\ell_{j+1}^2\ge\ell_j^2/2\). Use
nearest-plane rounding for \(w\) on its affine translate
of \(m\Lambda\). Check
\[
 \|u\|_\infty,\|v\|_\infty\le 2^{307}\sqrt m,\qquad
 \|w\|_\infty\le 2^{307}m^{3/2}.
\]
These bounds suffice for every true lift. Indeed
\(\|\gamma\|_2<\sqrt{2T}\) from the height form, so
\(\|\eta\|_\infty<2^{(K-3l)/2+2}\sqrt m\).
The coefficients of an alternating determinant are at
most eight times the product of the sup norms. Hence
\(\|b\|_\infty\le2^{617}\) and
\(\|z\|_\infty,\|t\|_\infty\le L/2\). Here the real
coefficient norm uses \(1,\epsilon\). Multiplication
costs at most four times the product of the two sup
norms. Thus all six product coordinates are at most
\(L^2\) in magnitude.

Solve (1) over the integers by row Hermite reduction on
the eleven pairs of coefficients, tracking a unimodular
transformation. Inconsistency excludes a lift. Otherwise
retain one solution and a full rank-nine kernel basis.
Multiply the first four scalar coordinates by \(L\), the
last by \(L^2/(2q)\), and leave the six middle coordinates
unchanged. The Euclidean norm of a true solution in
these weights is at most \(\sqrt{11}L^2\).

Reduce the weighted kernel with the same checked
inequalities and round the particular solution toward zero
in its affine coset. If a true solution exists, this gives
a solution of weighted length at most \(2^{9/2}\sqrt{11}L^2\).
Indeed at the highest descending step \(j\) differing
from a closest point, the latter pays at least half
the orthogonal spacing at that step. Rounding pays at
most one half of each spacing through \(j\), and
\(\sum_{a\le j}\ell_a^2\le(2^j-1)\ell_j^2\). The higher
components and perpendicular residual agree.

Let \(j_0\) be the last step of orthogonal length at most
\(128L^2\), or zero if none. **Require that all reduced
kernel rows through \(j_0\) have zero first four entries.**
Every kernel vector of length at most \(128L^2\) then
has zero first four entries, by its last nonzero basis
coefficient. The difference of the rounded solution and
any true solution is shorter than this. Thus the rounded
\(z,t\) must be the actual \(z,t\), even when the relaxed
products are not the products of those coordinates.

Form \(\eta=(uz+vt)/b\), requiring integrality, and check
\(\gamma=w+m\eta\) against the low residue, exact \(y\),
\(x\bmod T/q\), the annulus, orientation, absolute norm
progression and selection at three. Derive the slot from
the reconstructed \(x\). If validation fails after the
certificate passed, the whole prefix is empty. If the
certificate itself fails, the prefix is unresolved.

## Exceptional sets

### Short and highly even directions

Use the [low residue estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
for any subset of the \(3m^3/4\) residues with \(x=1\bmod4\)
and \(H=2y^2-x^2=-1\bmod 2m\). For a fixed nonzero
direction with minimum coordinate valuation \(j\), its
tangent fraction is at most \((64/3)2^{-2(l-j-1)}\).
Counting vectors of sup norm at most \(R_1\) and summing
only \(j\ge J\) therefore bounds the complete fraction by
\[
               2^{17}R_1^4\,2^{-2l-2J}.                    \tag{2}
\]
Both radii below have \(\log_2 R_1<l-3\), so the previous
valuation proof applies. In actual representation mass
add \(2^{-7499978}\) once for a union of such events.

First remove every nonzero tangent vector of sup norm
at most \(2^{-100}\sqrt m\). This costs \(2^{-383}\).
On the complement the first reduced length exceeds
that radius. Every orthogonalized length then exceeds
\(2^{-102}\sqrt m\), so the determinant gives an upper
\(2^{306}\sqrt m\) for each. Size reduction and affine
rounding give the checked bounds for \(u,v,w\).

Next remove any nonzero tangent vector of sup norm
at most \(2^{P+400}\sqrt m\) divisible in all coordinates
by \(2^J,\ J=2P+1500\). Equation (2) charges at most
\(2^{-1383}\). The two removals cost less than \(2^{-340}\)
over 4,096 draws after multiplying by \(12\mathbb E M<17q\),
using the [integer contribution count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
No prime count hypothesis enters this step.

### A failed certificate forces a prescribed trace

If the kernel test fails then one of the early reduced
rows has nonzero first four coordinates and length
below \(32\cdot128L^2=2^{12}L^2\), by size reduction and
the squared length inequalities through \(j_0\).
Write its unweighted coordinates as
\((a,c,\alpha,\beta,\delta,j')\), with five real entries
and one integer. Then
\[
  \|a\|_\infty,\|c\|_\infty\le2^{12}L,\qquad
  \|\alpha\|_\infty,\|\beta\|_\infty,\|\delta\|_\infty\le2^{12}L^2,
  \qquad |j'|\le2^{13}q.
\]
The nonzero direction \(U=ua+vc\in\Lambda\) has sup
norm below \(2^{P+400}\sqrt m\). From the homogeneous
equation (1), any true lift must satisfy
\[
 \frac b m B(\gamma,U)
  = A(2za-\alpha)+B_0(zc+ta-\beta)+C(2tc-\delta)
                       +b^2\epsilon\frac{T}{qm^2}j'.           \tag{3}
\]
This substitution eliminates \(w\), which depends on
digits above \(r\). Each of the three new real coefficients
has sup norm at most \(2^{16}L^2\). For fixed \(r\) there
are at most
\[
    (2^{14}L)^4(2^{18}L^2)^6\,2^{39}<2^{16P+300}
\]
choices for the two linear entries, the three translated
entries and the signed integer. No independent choices
of \(z,t\), the entire low center or the affine origin
are charged. Each choice specifies a real trace against
a fixed nonzero \(U\).

### A bound on integral points of that trace

Let \(\sigma_+,\sigma_-\) denote the two real embeddings
of \(R\), extended to complex embeddings by the same choice
of \(\omega\). Write \(g\) for a greatest common divisor
in \(R\) of the two coefficients of \(U\) in \(1,\omega\).
The ring \(R\) is norm Euclidean. The odd part of \(g\) divides
\(ba\) or \(bc\), taking a nonzero entry, because
\([U,v]=mb a,\ [u,U]=mb c\). For the two-part, \(2\)
ramifies as \((\sqrt2)^2\). Since \(2^J\) does not divide
\(U\), the two-part of \(|N_{R/\mathbb Z}g|\) is below
\(2^{2J}\). Using the height bound on \(b\) and
\(|N_{R/\mathbb Z}a|\le4\|a\|_\infty^2\) gives
\[
                         |N_{R/\mathbb Z}g|<2^{6P+4500}.      \tag{4}
\]
The same argument uses \(c\) when \(a=0\).

We also have
\[
                  |\sigma_+U|\,|\sigma_-U|>2^{-210}m .
\]
Indeed multiplying by an integral power of \(\epsilon\)
preserves the tangent and can balance the two absolute
values to within a factor \(\epsilon\) of each other.
Each rational coefficient of an element is bounded by
four times its larger absolute embedding, by first solving
for its two real coefficients in \(1,\omega\) and then
in \(1,\epsilon\). A smaller product would give a tangent
direction in the first removed box.

Fix \(r\) and the data in (3). Two possible tuples
differ by \(mW\) with \(B(W,U)=0\). Thus
\[
                 W=\frac{\sqrt{-3}}{3}(U/g)\,h,\qquad h\in R.
\]
To see integrality, \(W/(U/g)\) is imaginary, hence a
real multiple of \(\sqrt{-3}\). Multiplication by
\(\sqrt{-3}\) on the two real coefficients has determinant
three. Since \(U/g\) is primitive, the denominator of
that real multiple divides three.

Fix one tuple and vary the other. Every actual tuple
has \(|\sigma_\pm\gamma|<3\sqrt T\) by the norm formula.
Consequently the two bounds on \(|\sigma_\pm h|\) have
product at most
\[
      \frac{121 T\, |N_{R/\mathbb Z}g|}
           {m^2|\sigma_+U|\,|\sigma_-U|}
                      <2^{8P+3718}.
\]
Here \(T/m^3=2^{2P-1000}\). In a box with radii \(b_+,b_-\)
there are at most \(1+4b_+b_-\) elements of \(R\). The
norm of a nonzero difference is a nonzero integer, so
the first coordinates have spacing at least \(1/(2b_-)\).
There are therefore fewer than \(2^{8P+4000}\) actual
tuples per \(r\) and trace specification.

Every actual tuple belongs to exactly one start. The
number of starts is \(2^{2K-d-s-2}\). Summing (3) over
all eligible low tuples and over 4,096 draws gives an
upper probability
\[
    2^{3l+16P+300+8P+4000-(2K-d-24-2)+12}
                          =2^{-2183662}.
\]
Together with (2), the probability of missing any
actual tuple is below \(2^{-339}\). The estimates allow
skipping an unresolved prefix with this aggregate loss.

### How often an arbitrary prefix passes

Take a uniform draw and then a uniform feasible prefix
\(r\) over that relative target. The even center modulo
\(m^2\) is uniform because the real interval is a whole
number of periods modulo \(3m^2\). The prescribed
\(x_0\bmod m^2\) depends only on this center. Each
target has \(3m^2/2\) feasible prefixes. Hence there are
\(3m^4/4\) equilikely pairs \((y\bmod m^2,r)\), and
\(r\) alone is uniform on the \(3m^3/4\) low residues
as each occurs for \(m\) lifts of its center. Thus the
complete version of (2) applies directly.

For a failed kernel test use \(w\) itself in (3), with
\(z=t=0\). The same trace argument now counts possible
\(w\)'s, each determining \(y\bmod m^2\). By the checked
affine size bound, \(|\sigma_\pm w|<2^{311}m^{3/2}\).
Replacing \(3\sqrt T\) by this quantity in the box
calculation gives fewer than \(2^{6P+5500}\) choices.
The failed-test fraction outside (2) is bounded by
\[
                   2^{22P+5800-l}<2^{-1080000}.
\]
The certificate uses the low target alone. Once it passes,
the exact right-hand side decides each compatible high
target separately. A uniform prefix contains a true tuple
with probability at most \(17q/(3m^2/2)\) by the mean
integer mass. Thus almost all individual prefixes can
be certified empty. Even one operation per prefix would
exceed the 6,272–7,076 seconds per unweighted acquisition
at \(10^{15}\) operations per second. No end-to-end price
improvement follows from the reduction by itself.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.py)
checked the integer columns on all 72 and 1,008 actual
tuples at the two smallest heights. Among eight solves
at each height, the original tuple was recovered six
and zero times. Neither height had a kernel certificate.
At the first three planted sizes the eleven-column
rounding recovered 5, 8 and 8 of eight, versus zero
for affine rounding at every size. The shorter control
at \(K=96,l=16\) recovered zero of eight. Two of eight
fitted the small coefficient scale at \(K=192\), and
neither had a certificate despite successful recovery.

For the geometric controls take
\[
   V=\left\lfloor\frac{\lfloor\sqrt{2y}\rfloor+\|w\|_\infty}{m}
                  \right\rfloor,\quad
   L_{\rm toy}=\max(1,\lfloor16V\max(\|u\|_\infty,
                                  \|v\|_\infty)/m\rfloor).
\]
This bounds twice the linear coordinates by the same
alternating determinant inequality, using only public
data. On fresh sign-balanced samples at \(K=384,768\)
all sixteen tuples were certified and recovered. Changing
the top free address bit while preserving both affine
conditions gave sixteen certified empty prefixes. Affine
rounding recovered zero of these sixteen original tuples.
The three runs together used **1.16 M4 CPU seconds**,
1.20 summed wall and peak RSS 34,045,952 bytes. These
are identity and certificate checks. Production reduction
time and aggregate low-class selection remain open.
