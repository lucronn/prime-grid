# The first index-dependent digit of the corrected quotient

## Protocol · 2026-12-19

The new [three-block identity](quadratic_line_radius_strip_singular_grid_cmjetthree.md)
leaves a common multiplier \(1+z^L+z^{3L}\).
For every dyadic \(L\ge4\) predict that the next discrepancy
of the quotient is \((\omega+(i\bmod 2))z^{4L-2}\).
The first two gaps suggested this formula. Test it by
induction on the scales in a polynomial correction,
including all unmatched low and high inputs. Check the
finite base at \(L=4\) over a full proved period, use
indices 66 through 75 at gap eight, and verify the
derivative of the odd branch multiplier on inputs of
degree zero through six at spacings 2, 4 and 8.
Require failures on deleting the derivative or replacing
the alternating coefficient by one fixed value. Reject
any discrepancy in the full law. No fitting, production
powers or accelerator.

## Statement

For every \(i\ge0\) put \(e=i\bmod2\). For every power
of two \(L\ge4\) the [normalized spectral units](quadratic_line_radius_strip_singular_grid_cmslope.md)
with constant term \(\omega,\ \omega^2+\omega+1=0\)
satisfy
\[
  \boxed{\frac{\gamma_{i+L}}{\gamma_i}
    =1+z^L+z^{3L}+(\omega+e)z^{4L-2}\pmod {z^{4L-1}} .}       \tag{1}
\]
Thus translation by \((1+z+z^3)^i\) makes the relative
period \(L\) valid through degree \(4L-3\). At the next
digit no common multiplier works for both parities.

We give the polynomial argument for \(L\ge8\), then a
finite verification for the remaining gap. All calculations
are in characteristic two. Write
\[
 T=X(1+X),\quad I=i+L,\quad N=4L,\quad M=N-2,\quad
 y=1+z^L+z^{3L},\quad u=\gamma_i .
\]

## Equations and the first derivative error

Use the operators of the normalized spectral proof.
Let \(P=\sum_m p_m X^m=T^i+zP_1+\cdots\) be the old
normalized vector. Write \(E=H_0+H_1,\ O=H_1\) for
the even and odd outputs, and use \(X\) also for their
output variable. Interleaving their coefficients gives
\[
 B_{2j}=[X^j]E(P),\quad B_{2j+1}=[X^j]O(P),\qquad
 B_m=u z^{2i+1-2\lceil m/2\rceil}p_m .
\]
At \(I\) use trial unit \(yu\). In high columns \(m>2I\)
solve for the input by multiplying the output by
\(z^{2\lceil m/2\rceil-2I-1}/(yu)\). Low and central
columns use the displayed form directly. At each digit
the low correction below degree \(2I\) is fixed by
the jets at zero and one through degree \(I-1\).
The first scalar discrepancy after solving those columns
is divided by \(z\), with derivative
\(1+\omega^{-2}=\omega^{-1}\) at the constant root.
See the [homogeneous comparison](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
for the normalization. Its central input has constant
one, so normalizing preserves the first residual digit.

Write \(Z=z^2,\ H=X^r,\ v=Z^r\). For \(r\ge2\)
dyadic and any binary polynomial \(D\), the refined
odd branch identity is
\[
 \begin{aligned}
 H_1(D(X^r)P)={}& D((1+H)(1+v+v^2))H_1(P)\\
 &+Z^{3r-1}D'(1+H)P'(1+X)\pmod {Z^{3r}}.                 \tag{2}
 \end{aligned}
\]
For clarity, prime on \(D\) differentiates its argument.
In the [odd multiplier proof](quadratic_line_radius_strip_singular_grid_cmjetthree.md)
the kernel \(f(x)\) has ratio \(Q_r(x)=f(x+r)/f(x)\).
Its two exponents have \(k\)-th Mahler coefficients
divisible by \(r4^k\) for \(k\ge1\). The first exponent
has first difference at zero of valuation exactly
\(v_2(r)+2\), since
\[
 \ell(1+r)-\ell(1)-\ell(r)
      =\log_5\!\left(\frac{5+4r}{5(1+4r)}\right).
\]
For the rational exponent the first difference is
\(r/(5(5+4r))-r/(1+4r)\), divisible by \(8r\).
Hence the only term at the minimum excess \(4r-1\)
of \(Z\)-degree over Mahler degree in
\(Q_r(x)+Q_r(0)\) is \(xZ^{4r}\).
For a monomial \(X^m\) use
\(\Delta^m(x f(x))|_0=m\Delta^{m-1}f(1)\).
After scaling this gives \(Z^{3r-1}m(1+X)^{m-1}\)
at the first possible degree, since the top Mahler
coefficient is preserved by translating \(x\) by one.
The constant ratio gives the main multiplier of (2).
Iteration proves the polynomial form because \(X^r\)
has zero derivative.

At \(r=1\) write \(\sigma X=1+X\), also denoting
translation of a polynomial by \(\sigma\). Then
\[
 \begin{aligned}
 H_1(DP)={}&D(1+X+ZX)H_1(P)\\
    &+ Z^2\big((\sigma D')(\sigma P')
                   +(\sigma D^{[2]})(\sigma P)\big)
                                      \pmod {Z^3}.             \tag{3}
 \end{aligned}
\]
Here \(D^{[2]}\) is the second Hasse derivative.
Indeed in the Hasse expansion of the branch the first
derivative multiplier is \(O(Z^3)\), the second starts
with \(Z^2\), and orders above two cost at least \(Z^3\).
The product rule gives (3). For the affine branch
the substitution differs from \(X\) by \(O(Z^3)\).

## The multiplier and its scales

Begin with \(C=L/4,\ U=X^C,\ w=z^{2C}\) and polynomial
\[
 \begin{aligned}
 J={}&U^8+U^4+w^2(U^4+U^2)+w^4(U^6+U^{16})\\
   &+w^5(U+U^3+U^5+U^6)\\
   &+w^6(U^{16}+U^{12}+U^{10}+U^2+U^3+U^4+U^5+U^7).
 \end{aligned}                                                 \tag{4}
\]
Use each scale \(r=C/2,C/4,\ldots,1\) in turn.
Put \(m=L/r,\ H=X^r,\ v=z^{2r},\ \lambda=H^m\).
Use \(\sigma H=1+H\) on polynomials in \(H\) and set
\[
 \begin{aligned}
 F(g)&=(1+\lambda)g+\lambda\sigma g,\\
 a&=H^{m-3}+H^{m-1},\\
 d&=H^{m-6}+H^{m-3}+H^{m-2}+H^{m-1},\\
 b&=[m\ge16]H^{m-10}+H^{m-6}+H^{m-2}+H^{m-1},\\
 A_m&=F(a),\\
 B_m&=F(b)+\lambda\sigma d+
       \lambda(1+\lambda)(H^4+H^8+[m=8]).
 \end{aligned}
\]
Omit \(H^{m-10}\) when \(m=8\). Here \(B_m\)
denotes a correction polynomial, separate from the
interleaved columns above. At the last scale only,
replace \(B_m\) by \(B_m+\lambda\sigma(a')\).
Add to \(J\) the two terms
\[
                 v^{2m-3}A_m+v^{2m-2}B_m .                   \tag{5}
\]
We verify the branch and input calculations separately.

### Branch calculation

Through order \(N-1\) the first branch on \(JP\)
gives \(JH_0(P)\), since every \(X^r\) multiplier
has affine substitution error \(O(z^{6r})\) and all
its coefficients start at order at least \(N-6r\)
when \(r\) is the lowest occupied binary place.
For the second branch, first use the constant-ratio
part of (2) and defer the derivative term until the end.
At the initial scale \(m=8\), substitute
\(U=H^2,\ w=v^2\) in (4). Replacing \(H\) by
\((1+H)(1+v+v^2)\) and subtracting the original
polynomial modulo \(v^{16}\) leaves just
\[
               v^{14}(H^2+H^4+H^{10}+H^{14}).
\]

The following induction checks every scale before the
special change at \(r=1\). The incoming difference
below \(v^{2m}\) is
\[
        v^{2m-2}\big(F(d)+(1+H)A_m'(1+H)\big).               \tag{6}
\]
The initial expression agrees by expansion. Since
\(\sigma A_m=A_m,\ B_m+\sigma B_m=F(d)\), (5)
cancels (6). The only leftover below \(v^{2m}\) is
\(v^{2m-1}\Gamma_m\), with
\[
 \begin{aligned}
 \Gamma_m={}&(1+H)\sigma(A_m'+B_m')
                    +(1+H)^2\sigma A_m^{[2]}\\
       ={}&(1+\lambda)(1+H)H^{m-3}
                    +\lambda(1+H)^{m-3}H^2.
 \end{aligned}
\]
For the second equality use \(b'=H^{m-2}\),
\(d'=a'=H^{m-4}+H^{m-2}\), and \(a^{[2]}=H^{m-3}\).
At the next scale \(H\) is replaced by \(H^2\) in
this last expression. Expanding gives
\(\Gamma_m(H^2)=F_{2m}(d_{2m})+(1+H)A_{2m}'(1+H)\),
where subscripts indicate use of the new \(m\).
This proves (6).

At \(r=1\) the difference at \(v^{2m-2}\) changes
by \(A_m'\) under (3). The last-scale addition
\(\lambda\sigma a'\) cancels it. At \(v^{2m-1}=z^M\)
the ordinary multiplier left by (3) is
\[
 (1+X)^2\sigma A_L^{[2]}+X\sigma B_L'
       =T^{L-2}(X+X^2+X^3).
\]
The \(1\) in \((1+X)^2\) comes from the Hasse
derivative in (3). The derivative terms on \(P\) in
(2) and (3) also arrive at \(z^M\). Their coefficient is
\[
  1+(1+U^2+U^4)+\sum_{r=C/2,\ldots,1} A_{L/r}'(X^r)
                                      = T^{L-2}.              \tag{7}
\]
The first terms come from \(w^2 U^2,w^5(U+U^3+U^5+U^6)\)
in (4). For every scale the derivative in the sum
is \(F(X^{L-4r}+X^{L-2r})\), using the same
\(\lambda=X^L\) and translation in \(X\). The sum
telescopes since \(U^2+U^4=F(X^{L/2})\) and
\(F(X^{L-2})=T^{L-2}\).

Thus the entire extra second-branch output modulo
\(z^N\) is
\[
        z^M T^{L-2}\big((X+X^2+X^3)P(1+X)+P'(1+X)\big).
                                                                    \tag{8}
\]
All branch identities hold on the full \(P\), so
this includes both digits \(M,M+1\).

### Input calculation

An output multiplier \(J\) in both branches matches
the input \(y^{-1}z^{-2L}J(z^2X^2)P\) by the old
homogeneous equations. Consequently the unmatched input
for \(JP\) is \(y^{-1}\mathcal R P\), where
\[
              \mathcal R=yJ+z^{-2L}J(z^2X^2).
\]
At a scale \(m=L/r\), attach to every monomial \(v^k H^p\)
in \(\mathcal R\) the offset \(j=p-2m\) and a number
\[
       s=2m-k-\max(0,m-p/2).
\]
Its earliest possible input order is \(N-2rs\) by
\(v_z p_a\ge\max(0,a-2i)\) and the column factors.
For low even columns the bound gains one. For high
columns it gains one whenever \(p\le2m\).
Only \(s>0\) matters. Each pair \((s,j)\) fixes the
monomial, so repeats cancel.

Before adding the two terms of a scale, the complete
list for \(s>0\) is

| \(s\) | Offsets \(j\) |
|---:|---|
| \(3\) | \(-6,-2\) |
| \(2\) | \(-20,-12,-4,4,8\), omitting \(-20\) at \(m=8\) |
| \(1\) | \(-10,-6\) |

At \(m=8\) this is obtained by substituting (4) in
\(\mathcal R\). To verify the induction directly,
a monomial \(v^{2m-d_0}H^p\) of (5) contributes the two
pairs
\[
 \begin{aligned}
 &(d_0-\max(0,m-p/2),\ p-2m),\\
 &(d_0-\max(0,p-m),\ 2p-2m).
 \end{aligned}
\]
The higher terms of \(y\) shift the first pair past
the cutoff since \(m/2>3\). The only monomials relevant
to these pairs have the following exponents, obtained
from the displayed polynomials by the binary binomial rule.
This table uses \(B_m\) before the last-scale change.

| Polynomial | Small exponents \(p-m\) | Large exponents \(p-2m\) |
|---|---|---|
| \(A_m\) | \(-3,-1,2\) | \(-5,-3,-2\) |
| \(B_m\) | \(-10,-6,-2,-1,1\), omitting \(-10\) at \(m=8\) | \(-3,-2,-1,4,8\) |

For example, the small range for \(A_m\) is \(p<m+3\)
and the large range is \(p>2m-6\). The corresponding
ranges for \(B_m\) are \(p<m+2,\ p>2m-4\).
Adding these pairs to the incoming list gives

| \(s\) | Offsets \(j\) |
|---:|---|
| \(3/2\) | \(-3,-1\) |
| \(1\) | \(-10,-6,-2,2,4\) |
| \(1/2\) | \(-5,-3\) |

Halving \(r\) doubles both coordinates and recovers
the first table. At the last scale the addition
\(\lambda\sigma(a')\) removes exactly the offset
\(-2\) at \(s=1\). In fact its small range is empty,
and its only large exponent in range is \(2m-2\).
This completes the input induction.

## The boundary equations

In what follows terms of order at least \(N\) are
discarded. The factor \(y^{-1}\) can be replaced by
one on the unmatched inputs just listed. For an even
input monomial \(z^a X^{2j}P\) its effect is exactly the
common output multiplier \(y z^{a+2L-2j}X^j\).
For an odd input \(z^a X^{2j+1}P\) put
\(\nu=a+2L-2j-1\). Its equivalent even and odd outputs
respectively are
\[
             y z^{\nu+1}X^{j+1}O(P),\qquad
             y z^{\nu-1}X^j E(P).
\]
These follow by interleaving the old columns. Negative
subscripts contribute zero. For \(s=1/2\) only low odd
columns can matter at \(M+1\), which can be fitted freely
at that digit. At \(s=1\) the high offsets \(2,4\)
are removed by adding \(z^M H_*P\) directly to the
trial input, where
\[
     H_*=X^{2L+2}+X^{2L+4},\qquad H_*+\sigma H_*=T^2 .
\]
This cancels them on the input side and adds a common
output multiplier \(z^M H_*\) and second-branch excess
\(z^M T^2 P(1+X)\).

For the two negative offsets at \(s=1\) and the two odd
monomials at \(s=3/2\), put
\[
  B=H_*+X^{L-5}+X^{L-3},\quad W=X^{L-2}+X^{L-1},
  \quad R=XW,\quad S=T^{L-2},\quad
  A=S(X+X^2+X^3)+R+T^2 .
\]
Combining the input identities with (8), the even
discrepancy is
\[
 z^M\big(BE(P)+A P(1+X)+S P'(1+X)\big),                   \tag{9}
\]
and the odd discrepancy through \(M\) is
\[
 z^M\big((B+A+R)P(1+X)+S P'(1+X)\big)+z^{M-2}W E(P).
                                                                  \tag{10}
\]
The substitution \(O(P)=P(1+X)\bmod z^2\) suffices here.

### Small coefficients of the old vector

Let \(V=T^i\), and interpret terms multiplied by a zero
factor as zero even when \(i=0\). We need
\[
 \begin{aligned}
 P_1&=\omega^{-1}X V+\omega e T^{i-1}
                                   +\omega^{-1}eV,\\
 E(P)&=z\omega V+z^2 E_2+O(z^3),\\
 E_2&=(1+e)V+\omega^{-1}X V+e X T^{i-1}.
 \end{aligned}                                                \tag{11}
\]
Indeed \(P_1+\sigma P_1=\omega^{-1}V\), its degree
is at most \(2i+1\), and its low odd jet is
\(P_1(1+X)=\omega e X^{i-1}\bmod X^i\).
The central input at this digit vanishes. These give
the first formula.

For a constant binary polynomial \(Q\) the order-two
even operator is
\[
             [z^2]E(Q)=(\alpha+X)Q+X\sigma Q+X\sigma Q'
\]
for a binary constant \(\alpha\). The affine exponent
\((c-2)/8\) is odd since the branch ratio \(c=2\bmod8\)
satisfies \(2c^2-c+2=0\), hence \(c=10\bmod16\).
The odd substitution to this order is \(1+X+z^2 X\)
with prefactor \(1+z^2 X\). Applying the formula to
\(V\), and adding \(P_1\) and \(P_2+\sigma P_2\),
gives the last line of (11) up to a polynomial in
\(T\) of degree at most \(i\). Indeed
\(\deg_X P_2\le2i+2\), so its translate sum has
degree at most \(2i\). The low even equations vanish
through degree \(i-1\) and the central coefficient
is \([z]\gamma_i=1\), fixing that polynomial. The
[two initial lifts and gap-two shift](quadratic_line_radius_strip_singular_grid_cmjetshift.md)
give this linear digit for every index.

### Correcting the last three orders

Take \(X=X(T)=\sum_{j\ge0}T^{2^j}\) when extracting
in \(T\) below. The first discrepancy at \(M-1\)
is odd only, namely \(\omega W V\). Correct it by
adding \(z^{M-1} Q\) with
\[
                   Q=\omega(T^{I-2}+T^{I-1}).
\]
This is invariant, and \(W=T^{L-2}+T^{L-1}\bmod T^{L+1}\).
Thus the odd error vanishes through output degree \(I\),
including the first high column. No high correction
is needed at \(M\). The input of \(Q\) has degree at
most \(2I-2\), so its earliest input-side cost is \(M+2\).

The following small identities keep track of the center:
\[
 \begin{gathered}
  A=T^2\bmod T^{L+2},\qquad
  [T^L]B=[T^L]R=0,\qquad [T^{L+1}]R=1 .
 \end{gathered}                                                \tag{12}
\]
For \(R=X^{L-1}+X^L\), use
\(X^{L-1}=X^L/X\) and \(1/X=(1+X)/T\).
It gives \(R=T^{L-1}+T^{L+1}\bmod T^{L+2}\).
Also \(S(X+X^2+X^3)=T^{L-1}+T^{L+1}\bmod T^{L+2}\).
For \(B\), the coefficient \([T^L]X^j\) equals one
for \(1\le j\le L\) by changing variables in the
residue using \(dT=dX\) and
\((1+X)^{-L-1}=1+X+\cdots+X^{L-1}\bmod X^L\).

At \(M\), (9) and \(Q\) give the required even
correction through degree \(I\) as
\[
         V_* = T^{i+2}+eT^{I-3}+Q.
\]
It has \(T\)-degree below \(I\). Add \(z^M(XV_*+W_*)\),
choosing \(W_*(T)\) of degree below \(I\) to cancel
the low odd jet. The first remaining odd coefficient
is then the \(T^I\) coefficient in (10) at this order,
including the correction. It equals
\[
  [T^I]\big((R+B)V+Q+X V_*+W E_2\big)=e .
\]
Indeed \([T^I]XV_*=0\) because \(L-2,3\) are not
powers of two and the two terms from \(Q\) cancel.
For \(W E_2\) use \(XW=R\), (11) and (12).
This prescribes the sole high input correction at
\(M+1\), namely \(\omega^{-1}e X^{2I+1}\).

After low interpolation the final central discrepancy
is the coefficient of \(T^I\) in
\[
    A P_1(1+X)+S P_1'(1+X)+\omega B V
          +[z^2]E(Q)+X V_*+W_* ,
\]
plus \(\omega^{-1}e\) from the high correction.
The first three terms have zero coefficient there
by (11) and (12). In particular
\(S P_1'(1+X)=\omega^{-1}(T^{I-2}+eXT^{I-3})\).
The invariant \(Q\) gives \([z^2]E(Q)=\alpha Q+XQ'\),
whose coefficient at \(I\) is \(\omega(1+e)\).
The total is therefore \(\omega(1+e)+\omega^{-1}e=\omega+e\).
The scalar derivative gives a correction
\(\omega(\omega+e)z^M\) to the trial root. Dividing
by \(\gamma_i\), with constant \(\omega\), gives (1).

## Finite base, controls and cost

For gap four, the [three-block theorem](quadratic_line_radius_strip_singular_grid_cmjetthree.md)
at gap eight gives
\(\gamma_{i+8}=Y^8\gamma_i\bmod z^{24}\), \(Y=1+z\).
Thus \(\gamma_{i+4}/\gamma_i\bmod z^{15}\) has period
dividing eight. The [finite replay](quadratic_line_radius_strip_singular_grid_cmjetfour.py)
solves the scaled equations on indices zero through
eleven to 15 digits. The coefficient of the error in
the root at degree 14 is \(1+\omega,1,1+\omega,1,\ldots\)
on those eight comparisons, with all lower digits zero.
This exhausts the remaining case. The old vector bound
\(v_z p_j\ge j-2i\) allows truncation after column
\(2i+15\) when solving the scalar residual through
degree 15. The same replay matched the two fresh
gap-eight comparisons and all 588 odd branch digits.
Deleting the derivative failed nine comparisons.
Using the even-index quotient coefficient everywhere
failed five. These checks reuse the scaled branch
matrix and eigenvector solver.

An independent cone computation verified all eight
gap-four cases through degree 15. It used the
[original graph](quadratic_line_radius_strip_singular_grid_cmcycle.py)
at depth eight, reverse bordering through determinant
degree 28 over \(Y^{512}=1\), substitution \(Y=1+z\),
and digitwise lifting of reciprocal roots. For \(0\le i\le11\)
the available relative precision follows by minimizing
\(\max(512,\lceil j^2/2\rceil)+2i(i+1)-(2i+1)j\)
through \(j=28\) and using
\(\lceil j^2/2\rceil+2i(i+1)-(2i+1)j\) from \(j=29\).
Both lower bounds exceed 15 throughout the range.
An independent proof review checked the scale induction,
both small-scale exceptions, the input tables and the
scalar residual. A second review checked the last three
orders separately.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmjetfour.py
~~~

The local replay cost **.21 M4 CPU seconds**, .23 wall,
peak RSS 18,939,904 bytes. The independent cone check
shared a separately recorded .27 CPU seconds with two
other gap checks. The exact alternating coefficient
allows a separate correction on each parity class.
The computation of a requested prime-search parity
at full precision remains unpriced.
