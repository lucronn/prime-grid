# A one-variable addition law for the restricted theta ratio

## Protocol · 2026-12-19

For \(q=2^s\) and \(W=M/q=2^H\ge2\), split the
[restricted coefficient](quadratic_line_radius_strip_singular_grid_cmdual.md)
using the quotient
\[
 f_A(t,Z)=\frac{\sum_{z=A\bmod W}t^z Z^{z^2}}
                  {\sum_{z\in\mathbb Z}t^z Z^{z^2}}
          =\sum_{d\in\mathbb Z}t^d G_{A,d}(Z).
\]
In the application specialize \(Z=t^{2q}\), then
\(t=T(v)\). Predict an addition formula using only
the \(H-1\) depth masks in the variable \(p=Z^2\).
After clearing a scalar denominator and dividing out
\(Z^{|d|}\), seek a recurrence of length \(W\) for
each progression of positive \(d\) modulo \(W\).
Check central and negative offsets, including \(W=2\).
Test whether clearing the denominator is necessary and
whether a smaller recurrence suffices at the precision
of the actual target.

Check the formula against bivariate triangular division
through \(Z^{64}\), at \(W=2,4,8\) and then 16, 32
with every address and all potentially visible offsets.
Omit the denominator or reflect the wrong address and
require actual discrepancies. Test the ranks at widths
2, 4, 8 by binary multiplication matrices modulo
\(p^R\), all addresses and offset residues, for \(R=8,16,32\).
Compare the specialized quotient after undoing the
unrestricted denominator with direct theta ratios at
\(s=1,2,3\) then 4, 5, including series after the
\(v\) substitution. Reject any failed identity.
Use only tiny, low-priority single-thread calculations,
without target powers, training or accelerator.

### Further check on a single specialized ratio

After the Laurent replay, predict the conjugates of the
actual ratio at \(Z=t^{2q}\) span exactly \(M-q+1\)
dimensions over \(\mathbb F_2\), even after composing
with \(T(v)\). The relative size \(W\) controls the
addition formula, while this prediction concerns a single
function over the rational \(v\) coordinate. Check all
\(1\le s<h\le5\), using the complete set of odd signed
addresses and a prefix through \(t^{1023}\). Confirm
the exact subgroup trace and the dimension before the
invertible change of variable. Count failures of the
full-normal-dimension guess. Reject at a discrepancy.

## Offsets of the quotient

Use \(p=Z^2\), \(T_j=j(j+1)/2\), and
\(L(p)=\sum_{j\ge0}p^{T_j}\) over \(\mathbb F_2\).
Define a periodic sequence
\[
 E_i(p)=\frac{\sum_{j=i\bmod W}p^{T_j}}{L(p)},\qquad
               E_{-1-i}=E_i .
\]
The sum in the numerator is bilateral. Taking
\(y=2j+1\) and choosing its sign one modulo four shows
\[
          E_i(p)=R_{H-1,\,\pm(2i+1)}(p) .
\]
The modulus on the signed address is \(2W\). Thus these
are exactly the previous [elliptic tower masks](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
at the relative depth \(H-1\), occurring twice each.

For \(d>0\), \(0\le A<W\) and \(a=\min(A,W-A)\), the
full formulas are
\[
\boxed{\begin{aligned}
  G_{A,d}(Z)&=\frac{Z^d}{1+p^{dW}}
                           \sum_{i=0}^{W-1} p^{di}E_{i-A}(p),\\
  G_{A,-d}(Z)&=G_{-A,d}(Z),\\
  G_{A,0}(Z)&=\sum_{i=a}^{W/2-1} E_i(p).
\end{aligned}}                                                   \tag{1}
\]
At \(W=2\) both \(E_i\) are one. In particular **both**
addresses give the same noncentral coefficient
\(Z^d/(1+p^d)\) on either side. The central coefficient
is \([A=0]\), as required for complementary children.

### A reciprocal without division in the Laurent variable

Let \(V_r=\sum_{j\ge |r|}p^{T_j}/L(p)\) for integral
\(r\). The inverse of the unrestricted series in the
protocol is
\[
                        \sum_{r\in\mathbb Z}t^r Z^{-r^2}V_r .
\]
Indeed the terms have order \(|r|\) in \(Z\), so all
products are well defined. On multiplying by the restricted
numerator the coefficient at \(t^d\) is
\[
         Z^{d^2}\sum_{r=d-A\bmod W} p^{-dr}V_r .
\]
For \(d>0\) multiply this expression by \(1+p^{dW}\)
and reindex. The sum now contains \(V_r+V_{r+W}\) in
place of \(V_r\). Since \(T_{-1-j}=T_j\), the difference
telescopes even across zero:
\[
             V_r+V_{r+W}=\sum_{i=0}^{W-1}p^{T_{r+i}}/L(p).
\]
Use \(T_{r+i}-dr=T_{r+i-d}+di-d(d-1)/2\) to obtain
the first formula in (1). The negative offsets follow
by reflection. At \(d=0\) count \(r=-A\bmod W\) in
\([-j,j]\). Its parity has period \(W\) in \(j\),
with value one exactly if \(a\le j\bmod W<W-a\).
Pairing the residues \(i,-1-i\) in that interval gives
the central formula. Finally, summing over all addresses
gives coefficient zero away from zero, since every
\(E_i\) occurs twice in a full period. The central
coefficient is \(\sum_r V_r=V_0=1\). This proves the
claimed inverse and (1) simultaneously.

## Recurrence on each single residue of the offset

Fix \(W/2\le b<3W/2\), so every residue modulo \(W\)
has one such representative. Write \(d=b+Wk\),
\(k\ge0\). Let \(H_k=Z^{-d}G_{A,d}\) and
\(\widetilde H_k=(1+p^{dW})H_k\). Equation (1) gives
\[
 H_k=\sum_{i\ge0} E_{i-A} p^{bi}(p^{Wi})^k,\qquad
 \widetilde H_k=\sum_{0\le i<W} E_{i-A} p^{bi}(p^{Wi})^k .
\]
In particular with \(S\) denoting forward shift in \(k\),
\(\prod_{i<W}(S+p^{Wi})\) annihilates the cleared
sequence. Its **least length is \(W\)** even over the
full series field \(\mathbb F_2((p))\). The uncleared
sequence has no finite constant-coefficient recurrence
over that field. Both admit a more precise finite result.

Let \(r_i=i-A\bmod W\) be least nonnegative and
\(a_i=\min(r_i,W-1-r_i)\). Put
\[
      \mu_i=T_{a_i}+bi,\qquad
                   \sigma_i=\mu_i+W i(i-1).
\]
The order of \(E_{i-A}\) is exactly \(T_{a_i}\),
and \(\mu_i\) increases strictly because the first
difference of the triangular term is at least
\(-(W/2-1)\). For either sequence the successive
Smith orders of the Hankel matrix are \(\sigma_i\)
over its allowed range of indices. For a leading square
of size \(l\), expansion in the displayed geometric
sequences gives one term per choice of \(l\) increasing
indices \(i_j\), \(0\le j<l\). Its valuation is
\[
          \sum_{j=0}^{l-1}\big(\mu_{i_j}+2W(l-1-j)i_j\big).
\]
The minimum occurs uniquely at \(i_j=j\), and equals
\(\sum_{j<l}\sigma_j\). All other minors of size \(l\)
have at least that order by divisibility of both
generalized Vandermonde determinants by the ordinary
ones. The infinite expansion converges coefficientwise.

Modulo \(p^R\) the minimum monic recurrence length
is the number \(l\) of allowed indices with
\(\sigma_i<R\). For necessity the leading Hankel square
retains \(l\) nonzero Smith factors, so its image needs
at least \(l\) generators. For sufficiency solve for
column \(l\) from earlier columns on the first \(l\) rows
over the fraction field. Cramer's rule and the minor
bound give integral coefficients. The remaining errors
are bordered minors divided by the leading determinant,
of order at least \(\sigma_l\), or identically zero when
the finite sum is exhausted. For \(l=0\) all inputs
already vanish. The same argument applies when \(d\)
is not restricted modulo \(W\), with initial \(b\)
at least \(W/2\) and step one replacing \(W\) in
the geometric ratio and Smith correction.

### Visibility at the production precision

At \(K=166096422,\ s=166094307,\ q=2^s\) the
[actual coefficient](quadratic_line_radius_strip_singular_grid_cmdual.md)
has index \(N=2^{2K}/q-1=4q\cdot2^{4228}-1\)
in the \(v\) coordinate. Specializing \(Z=t^{2q}\)
maps the coefficient at \(p^j\) of the normalized
offset to the exponent
\[
                     2q|d|+d+4qj
\]
of \(t\). For every visible term \(|d|\le N/(2q-1)<q\),
so the residues modulo \(2q\) separate **all** the
offsets before composing with \(T(v)\). This composition
is an invertible linear change on the truncated series.
The claim concerns the full retained prefix.

Take \(R=2^{4227}\), and either \(W=2^{2091}\) or
\(2^{2090}\). For \(0\le i\le2^{1067}\),
\(\sigma_i\le W^2/8+(3W/2)i+W i^2<R\). These
indices lie below \(W\). Every entry of the Hankel
square of size \(2^{1067}+1\) through this precision
lies within \(N\), since \(d\le 3W/2+2^{1068} W\)
and \(j<R\). Thus even inside one offset progression
there are **more than \(2^{1067}\)** surviving factors
with or without the scalar denominator. For this
finite rectangle a recurrence of smaller length would
already contradict its image dimension. This rules out
a small scalar recurrence for this offset representation.
It leaves open an approach to the single requested bit
using interactions with the other factor.

## Additive equations of the actual specialized ratio

The bivariate identity needs a tower only at relative
depth \(H-1\). After specializing both variables the
functions also admit the following absolute description:
\[
  f_A(t,t^{2q})^q=\frac{R_{h,w}(t)}{R_{s,1}(t)},\qquad
  f_A(t,t^{2q})=\prod_{j=s+1}^{h}
                   s_{j+2}(w)^{2^{j-1-s}},\qquad
                     w=1+4q A .
\]
The first equality follows by multiplying the exponents
by \(q\), the second by the [tower product](quadratic_line_radius_strip_singular_grid_cmdyadic.md).
In particular the ratio belongs to the cyclic extension
of degree \(M=2^h\) over \(\mathbb F_2(X)\) with
\(X=\Delta(t)\). The extension stays of degree \(M\)
over \(\mathbb F_2(v)\) with \(X=v(1+v)^5\).
Indeed the latter rational function field has degree
six over \(\mathbb F_2(X)\). A nontrivial intersection
would contain the quadratic subfield of the tower, which
splits at \(X=0\). The place \(v=1\) has ramification
index five there, impossible over the split subfield
in a remaining extension of degree three.

Write \(\sigma\) for multiplication of addresses by five.
For \(g=f_A(T(v),T(v)^{2q})\) we have
\[
               (\sigma+1)^{M-q}g=1,\qquad
                          (\sigma+1)^{M-q+1}g=0 .
\]
The first operator is \(\sum_{j<W}\sigma^{qj}\) by
the binary digits of \(M-q\). After taking \(q\)-th
powers it sums the numerator over all descendants of
one parent and leaves its denominator fixed. Their
sum equals that denominator. In particular \(g\)
has algebraic degree \(M\) since \(M-q\ge M/2\)
and the unique subgroup of order two cannot fix it.
The conjugates have binary span of dimension
\(M-q+1\), by the exact length of this nilpotent chain.

Consequently the smallest \(l\) admitting a homogeneous
equation \(\sum_{i=0}^l c_i g^{2^i}=0\) with
\(c_i\in\mathbb F_2(v),\ c_l\ne0\) is **\(M-q+1\)**.
The roots include the conjugate span, requiring that
many Frobenius levels by the polynomial degree bound.
Conversely the product of \(T-a\) over the span is
Galois-invariant and additive. Adjoining an independent
generator \(b\) to a subspace with polynomial \(P\)
replaces \(P\) by \(P^2+P(b)P\), proving additivity.
This bound concerns a linearized equation over the
base field. The quadratic tower remains a compact
nonlinear presentation.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmratio.py)
formed the bivariate quotient by triangular division.
All 7,998 Laurent coefficients through \(Z^{64}\),
comprising 132,990 checked bits of permitted parity,
agreed. Opposite parity was also checked. At \(W=2\)
the separate geometric formula passed. Dropping the
denominator changed 168 comparisons, and failing to
reflect the address on changing the sign changed 3,684.
The rank tests expanded multiplication modulo \(p^R\)
as binary blocks. All 504 ranks on five-by-five Hankel
squares agreed with \(\sum_i (R-\sigma_i)_+\) for the
included factors. Ten tests distinguished the two
ranks. Of 70 specialized masks, 57 were nonempty at
the tested precision. All agreed both with the lifted
mask identity and with multiplication in the \(v\)
coordinate. Ten further orbit tests used 196 conjugates
through degree 1,023. Every predicted rank and subgroup
trace passed, and all ten ranks were below \(M\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmratio.py
~~~

The first run used .13 M4 CPU seconds, .15 wall.
The orbit extension used .15 CPU seconds, .17 wall.
Total **.28 M4 CPU seconds, .32 summed wall**,
peak RSS 18,464,768 bytes. No sieve, training, target
powers, accelerator or cloud. For the 26-answer plan
the allowance is 8.879–9.175 T4-days per acquisition
and decode. No new price or measured prime enrichment
follows. A remaining test is to apply (1) to the
other factor before taking the desired coefficient,
allowing the two offset signs to cancel together.
