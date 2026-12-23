# Summing intervals of true powers by two determinant cuts

## Protocol · 2026-12-19

Test a root-free interval formula using the Laurent expansion
at slope \(2a\) of the [transfer determinant](quadratic_line_radius_strip_singular_grid_cmcycle.md).
In the [translated spectral sum](quadratic_line_radius_strip_singular_grid_cmrootcut.md),
put \(q=z^2(1+z)\). Change the band boundaries to absolute
powers of \(q\), with two coefficients at each power.
Predict that consecutive band approximations differ by
the second half of the even blocks alone. Each block should
need only two endpoint cuts of the true determinant.

Require agreement with the individual spectral powers,
including empty intervals, and with the original cone trace
at every small address. Use odd lengths 1 through 7, then
9 through 13. Remove negative Laurent powers as a control.
Test the effect of a single shifted determinant coefficient
and check whether the cubic outer weights can make three
consecutive bands insensitive to every interior block.
Price the number and precision of determinant columns needed,
including any assumption of independent access to them.
No new labels, fitting, high powers or accelerator.

## A cut between adjacent pairs

Let \(C(t,z)=\det(1+t\mathcal A)=\sum C_j(z)t^j\).
Write \(a_i=\operatorname{Tr}_{4/2}(\gamma_i^n)\)
for the trace of the [true normalized powers](quadratic_line_radius_strip_singular_grid_cmslope.md).
For an integer \(a\ge0\) define
\[
 F_a=z^{2a^2}t^{-2a} C(z^{-2a}t,z),\qquad
 L_a=[t^n]\frac{t\,\partial_t F_a}{F_a}.
\]
Here the Laurent variable is \(t\), and inversion is
in increasing order of \(z\). In fact
\[
 v_z([t^j]F_a)=\left\lceil j^2/2\right\rceil
 \quad(j\ge-2a),\qquad F_a=1\bmod z.
\]
This is the determinant order at \(2a+j\) minus
\(2a^2+2aj\). Thus to work modulo \(z^P\) the
only necessary inputs have \(|j|\le\lfloor\sqrt{2P-2}\rfloor\).
If \(2^l\ge P\), the inverse is \(F_a^{2^l-1}\)
at this precision, a product of successive squares.

For every positive \(n\),
\[
 \boxed{\displaystyle L_a=\sum_{i\ge a} z^{(2(i-a)+1)n}a_i .}       \tag{1}
\]
To see this, factor \(C\) into its conjugate pairs.
For \(i<a\) rewrite each factor with negative slope
by pulling out its large monomial. The product of all
these monomials cancels the prefactors in \(F_a\)
up to a unit independent of \(t\). These factors now
have the form \(1+z^{2(a-i)-1}t^{-1}/\gamma_i\)
and its conjugate, with logarithmic derivatives
supported at strictly negative exponents. The factors
for \(i\ge a\) give (1) by geometric expansion.
Dropping the negative powers of the *unfactored*
Laurent polynomial before differentiation is unsafe.

## Bands that aggregate without relative cutoffs

Set \(Y=1+z,\ q=z^2Y,\ V_i=Y^{-ni}a_i\). The required
trace is \(z^n\sum_{i\ge0}q^{ni}V_i\).
Every binary series in \(z\) has a unique expansion
\[
             \sum_{k\ge0} q^k(c_k+z d_k),\qquad c_k,d_k\in\mathbb F_2,
\]
since the two basis elements at index \(k\) start
at degrees \(2k\) and \(2k+1\). Write \(\pi_M\)
for keeping \(k<M\), with the retained polynomials
evaluated in full. This represents reduction modulo
\(z^{2M}\) in a basis compatible with shifts by \(q\).

For \(M=2,4,\ldots\) and \(t\ge0\) an integer block
index, put
\[
 W_{t,M}=\sum_{tM\le ni<(t+1)M}q^{ni-tM} V_i,\quad
 a=\lceil tM/n\rceil,\quad b=\lceil(t+1)M/n\rceil,\quad
 x_c=nc-tM .
\]
Then an entire block uses two endpoint cuts
\[
 \boxed{\displaystyle
 W_{t,M}=Y^{-tM}\left(z^{2x_a-n} L_a+z^{2x_b-n} L_b\right).}       \tag{2}
\]
This follows by canceling their common tail in (1).
For an empty interval return zero. A block modulo \(z^p\)
needs only \(p+n-2x_c\) digits at cut \(c\), with the
term zero if this precision is at most \(n\).

Define \(P_M=\sum_{t\ge0} q^{tM}\pi_M W_{t,M}\).
By the [translated shift](quadratic_line_radius_strip_singular_grid_cmrootcut.md),
\(V_{i+M}=V_i\bmod z^{2M}\), so \(\pi_M W_{t,M}\)
repeats at \(t+n\). The limit of \(z^n P_M\) is
the trace, with error divisible by \(z^{n+2M}\).
An exact telescoping calculation gives
\[
 \begin{aligned}
 P_2&=\frac{\sum_{t<n}q^{2t}\pi_2 W_{t,2}}{1+q^{2n}},\\
 P_{2M}+P_M
    &=\boxed{\displaystyle
      \frac{\sum_{u<n}q^{2uM}(\pi_{2M}+\pi_M) W_{2u,M}}
           {1+q^{2nM}} .}                                      \tag{3}
 \end{aligned}
\]
Indeed \(W_{u,2M}=W_{2u,M}+q^M W_{2u+1,M}\).
The projection of the second term is exactly
\(q^M\pi_M W_{2u+1,M}\), so the odd blocks cancel.
For the remaining even blocks shift \(i\) by \(2M\)
and apply the translated shift at \(2M\).
Only \(n\) blocks per scale are needed, regardless
of how many individual spectral powers occur in each.
The denominator is the same cubic as in the
[outer-weight calculation](quadratic_line_radius_strip_singular_grid_cmcubic.md),
at the doubled band size.

## A scalar obstruction for separate determinant columns

Consider one summand in the telescoping expansion,
namely the group coordinate \([Y^r]z^n(P_{2M}+P_M)\)
modulo \(Y^D+1=z^D\). Suppose the algorithm must
evaluate the right side of (3) from individual
determinant columns \(C_j(z)\), with only the exact
orders \(\lceil j^2/2\rceil\) imposed on those columns.
We count columns that can each change this scalar at
the actual transfer data. This model allows perturbations
that need not be determinants of the cone transfer.
Cancellation between different bands and joint
identities among true columns remain available outside
the model.

### One of three bands detects an interior block

Use the [alternate length](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(n=332981293,\ d=165309974,\ D=2^{166490622}\).
Here \(0<r<D\) and \(2^{d-2}\mid r\). Consider three
successive scales \(M=2^{d-3},2^{d-4},2^{d-5}\).
At each put \(T=Y^{2M},\ B=D/(2M),\ H=r/(2M)\)
and \(X=T(1+T)^2=q^{2M}\). In a block \(W_{2u,M}\)
try changes \(q^{2M-j}\) with \(j=1,(n+1)/2\).
Both pass the difference of projections in (3).
Writing \(v=u+1\), the two changes to the scalar are
\[
  [T^H]\frac{X^v}{(1+T)^s(1+X^n)}
                 \pmod {T^B+1},\qquad s=0,1                  \tag{4}
\]
respectively. For \(j=1\) the low factor is
\(Y^{-1}z^{n-2}\), whose sole term with exponent
divisible by \(2M\) is the constant one because
\(n-2\) is odd. For the second change use
\[
      Y^{-j}z^{-1}
          =Y^{-j}(1+Y+\cdots+Y^{2M-1})/(1+T).
\]
Cancel \(1+T\) against \(X^v\) before cyclic reduction.
The shifted numerator again has just the constant
at multiples of \(2M\).

Use the cubic algebra \(U=T^3+T,\ U^n=1\).
As in the cubic trace proof let
\(C_*=T^{-H}(T/(1+T))^B=A+bT+cT^2\).
The two weights in (4) are the \(U^{-v}\) coefficients
of \(A\) and \(b+c\), respectively. Indeed
\(1/(1+T)=(T+T^2)/U\). The only possible polynomial
quotient is one at \(v=n,s=0\), invisible since
\(H>0\). On each halving of \(M\), both \(H,B\)
double, so the triple becomes
\[
           (A',b',c')=(A^2,Uc^2,b^2+c^2).
\]

Suppose both weights vanish for \(2\le v\le n\)
at all three scales. Then \(A\) and \(A^2\) are
both supported on \(U^{-1}\), forcing \(A=0\).
Write \(b+c=\epsilon U^{-1}\) and
\(b'+c'=\epsilon' U^{-1}\) with binary coefficients.
Now \(c'=\epsilon U^{-2}\), hence
\[
             b''+c''=\epsilon U^{-3}+\epsilon' U^{-2}.
\]
This forces \(\epsilon=\epsilon'=0\), then \(c^2=0\)
and \(b=c=0\) since squaring permutes the coefficients
of \(U\). This contradicts \(C_*\) being a unit.
Thus (4) detects at least one change in a block
with \(1\le u<n\).

### Many columns can produce that same change

Fix such a scale, block and \(j\). Take its left
cut \(a=\lceil 2uM/n\rceil\), \(x_a=na-2uM<n\),
and precision \(P=4M+n-2x_a\).
For each \(1\le k\le\lfloor\sqrt M\rfloor\) with
\((n+k)\bmod3\ne2\), change only \(C_{2a-k}\).
Its normalized position in \(F_a\) is \(t^{-k}\).
The linear change of \(L_a\) under adding \(t^{-k}h(z)\)
to \(F_a\) equals
\[
   [t^n]\,t\partial_t(t^{-k}h/F_a)=h[t^{n+k}]F_a^{-1}
\]
because \(n\) is odd. The last inverse coefficient
has exact order \(n+k\). In fact at exponent \(m>0\)
the minimal possible order \(m\) uses only the positive
positions 1 and 2 of \(F_a-1\), with leading coefficient
\([x^m](1+x+x^2)^{-1}=[m\bmod3\ne2]\).

Choose \(h\) by series division so the linear change is
\(z^{n-2x_a}Y^{2uM}q^{2M-j}\bmod z^P\). Its order is
\[
       p=4M-2j-2x_a-k\ \ge\ 4M-3n-\sqrt M .
\]
In particular \(p>\lceil k^2/2\rceil\) and \(2p>P\).
The determinant order is preserved, and all nonlinear
changes vanish at this precision. The corresponding
unnormalized perturbation is \(z^{2a^2-2ak}h\).
At any other cut \(a+l\) used in this band its normalized
order becomes \(p+2l^2+2lk\). Distinct endpoints
are separated by at least \(\lfloor M/n\rfloor\),
so this exceeds \(4M+n\) using \(M>100n^2\).
The change affects only the selected block and
flips the requested scalar of this band by (4).

Already \(M\ge2^{165309969}\) allows \(k\) through
\(2^{82654984}\). The congruence retains at least
**\(2^{82654983}\) separately sensitive columns**.
Even one bit from each exceeds the traffic allowance
for 8.76898 T4-days per answer. This excludes an
affordable band-by-band calculation using only the
determinant orders and individual column queries.
The exponent \(n\) truncates the *uncut* Newton
recurrence after \(n\) columns. In (1) the negative
Laurent positions explain why this truncation no
longer bounds a cut. Generating all high digits of
the uncut recurrence is also unpriced.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmcutpair.py)
used a depth-seven cone determinant, with the absolute
precision 256 checked after each normalization. The
two-cut result matched 147 blocks including 97 empty
ones. Omitting negative Laurent powers changed 29 of
57 distinct cuts. The telescoping result matched
1,344 group slots at successive projections, including
576 at fresh lengths, and all 112 direct depth-three
cone slots. Single-column tests at cuts two through four
gave 21 predicted flips and 15 predicted zero controls.
Of 580 small address checks, 579 detected an interior
block at the first scale and one at the second.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcutpair.py
~~~

One run used **3.14 M4 CPU seconds**, 3.47 wall,
peak RSS 19,562,496 bytes. No production powers,
fitting, accelerator or cloud. A next test is a
joint contraction of determinant columns before the
separate interval projections, retaining correlations
imposed by the actual transfer.
