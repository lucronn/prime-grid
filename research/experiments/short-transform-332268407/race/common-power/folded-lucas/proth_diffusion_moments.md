# One Frobenius power for all theta residues

The weighted sum \(\sum_r Y_r^2 J_r\) isolates the required
coefficient at \(3+29\cdot2^{332192807}\). Its denominator
moment \(\sum_r Y_r^3\) collapses to a polynomial with only
332,192,805 terms given by one geometric sequence of exponents.
At the requested coefficient the full denominator contribution
is **zero** by reduction modulo 25. A second family admits a
two-state recurrence. The remaining numerator has at most
**83,048,188** potentially contributing scales after applying
the earlier [coordinate bound](proth_diffusion_swap.md).
Computing their combined parity at this index remains open.
[Replay](proth_diffusion_moments.py)

## A kernel independent of the depth

Use the [theta sections and trace transform](proth_diffusion_trace_ratio.md)
over characteristic two, with
\[
 D=2^b,\quad M=8D,\quad t=\sum_{a>0,\ a\ {\rm odd}}q^{a^2},
 \quad y=t^8,\quad S(x)=x^2+x^8+x^{32}+\cdots.
\]
Here \(Y_r,J_r\) keep powers \(1+8r\bmod M\) of \(t,t S(y)\)
respectively, for \(0\le r<D\). Put \(E_r=Y_r/t\). For the
[inverse unit](proth_diffusion_ghost.md) \(A\) set
\[
 H(W)=\frac{A(y(1+W))}{A(y)},\quad
 \psi(W)=\frac{H(W)}{1+W},\quad X(W)=\frac{H(W)^8}{1+W}.
\]
Thus \(N_r(P)=[W^{D-1}]\psi X^r P\) satisfies
\(N_r(1)=E_r,\ N_r(S(yW))=J_r/t+S(y)E_r\).

For \(Q=2^k\) write \(F^{[Q]}\) for a series with all its
coefficients raised to \(Q\), keeping the variable unchanged.
Let \(V=V(W)\) be the unique series of constant zero such that
\(X(W) X^{[Q]}(V)=1\). Both \(X-1\) and \(V\) have linear term
one. Define
\[
 \mathcal K_Q(W)=\sum_{n\ge0}K_n(y)W^n
            =\psi(W) H^{[Q]}(V(W)).
\]
The coefficients \(K_n\) depend on \(Q\). Then
\[
 \boxed{\displaystyle
     \sum_r E_r^Q N_r(P)=[W^{D-1}]\mathcal K_Q(W)P(W).}           \tag{1}
\]

To prove this, take the coefficient of \(W^{D-1}Z^{D-1}\) in
\[
 \psi(W)P(W)\psi^{[Q]}(Z)
            \big(1+X(W) X^{[Q]}(Z)\big)^{D-1}.
\]
The last factor sums the geometric progression with \(D\) terms.
Modulo \(W^D\), call its base \(B(Z)\). Then \(B^D=Z^D+O(Z^{2D})\)
and \(B(Z)=(Z-V)U(Z)\) for a unit \(U\). The reciprocal of
\(Z-V\) expands as a finite Laurent series starting no lower than
\(Z^{-D}\), since \(V^D=0\). Hence the \(Z\) extraction is the
residue of \(\psi^{[Q]}(Z)/B(Z)\), equal to
\(\psi^{[Q]}(V)/B'(V)\) by summing that expansion.
The identity \(X'=X/(1+W)\) gives \(B'(V)=1/(1+V)\), proving (1).

Consequently the scalar moment is
\[
 \frac{\sum_r Y_r^Q J_r}{t^{Q+1}}
  =S(y) K_{D-1}(y)+
     \sum_{\substack{d=2\cdot4^i<D\\ i\ge0}} y^d K_{D-1-d}(y).
                                                               \tag{2}
\]
For any **even** \(Q\), the exponent \(Q+1+hM\) selects \(r=0\)
because \(Q+1\) is odd. Since
\(Y_0=q+q^{(4D-1)^2}+\cdots\), its \(Q\)-th power contributes
just \(q^Q\) at this coefficient if \(h<Q(2D-1)\). So \(Q=2\)
suffices at \(h=29\) for \(D\ge16\).

## Two sparse families for \(Q=2\)

Set \(L_b=K_{D-1}=\sum_r E_r^3\), and denote the corresponding
quantity at the previous depth by \(L_{b-1}\).
The [theta quadratic](proth_eta_field.md) gives, for \(b\ge2\),
\[
 E_r+E_{r+D/2}=\bar E_r,\qquad
 E_r E_{r+D/2}=y^{D^2/4}\bar E_{r+D/4}^2,
\]
where the bar denotes the previous depth with indices modulo \(D/2\).
At depth one the product of the two roots is \(y\).
Adding cubes in each sibling pair therefore gives
\[
 L_b+L_{b-1}=y^{D^2/4}(L_{b-1}+L_{b-2}),\qquad
 L_0=1,\quad L_1=1+y.
\]
Indeed the lower sum is over \(\bar E_r\bar E_{r+D/4}^2\),
the cross terms in the lower pairs. Thus
\[
                    \boxed{L_b=\sum_{i=0}^b y^{(4^i-1)/3}.}    \tag{3}
\]

For \(b\ge2\) let \(d=D/4\) and
\(P_b(\delta)=\sum_r E_r E_{r+\delta d}^2,\ \delta=\pm1\).
The second family is
\[
 \begin{aligned}
 K_{3D/4-1}&=L_b+P_b(+1),\\
 P_2(+1)&=y^2+y^4+y^5,\qquad P_2(-1)=P_2(+1)+y,\\
 P_b(\delta)&=y^{4d^2}L_{b-1}+y^{d^2}P_{b-1}(\delta')
        \qquad (b\ge3),\\
 \delta'&=\delta \text{ at } d=2,\qquad
 \delta'=-\delta \text{ at } d\ge4 .
 \end{aligned}                                                \tag{4}
\]
This gives a polynomial-size description in \(b\) even at the prize
depth. For the first identity, \(1+W^d=(1+W)^d\) and
\[
 N_r(1+W^d)=E_{r-d}
\]
because all exponents of \(t^{8d}\) are \(8d\bmod M\).
This follows by the [same residue substitution](proth_diffusion_trace_ratio.md)
which gives \(N_r(S(yW))\), now for a single power.
At \(b=2\), the top degree of \(P_2(+1)\) is at most five
by the degree formula proved below. With \(s=q^8\) and
\(y=s+O(s^9)\), direct enumeration gives
\((s^2+s^3)/(1+s+s^3)^3=y^2+y^4+y^5\bmod y^6\).
Adding the two orientations gives \(L_1+L_0=y\) by grouping
siblings.

For the recurrence, let \(j=b+2\) and choose the odd root
\(a=1\bmod4\) with \(a^2=1+8r\bmod M\). The root for
\(r+\delta d\) can be taken as \(a+4\delta d\), since \(d\) is
even. Shifting either root by \(2^{j-1}\) gives its sibling.
The [half-sum product formula](proth_eta_field.md) then gives
\[
 E_r E_{r+\delta d}
 +E_{r+2d} E_{r+\delta d+2d}
 = y^{d^2}\bar E_{r+\delta d/2+d^2/2}^2 .
\]
Indeed summing both products merges the two lifts of the half-sum
and the half-difference at the preceding level. Those indices are
\(a+2\delta d\) and \(-2\delta d\), with
\(Z_{j-1,-2\delta d}=t^{4d^2}\).
Write the four entries in this formula as \(A,B,C,F\) in order.
Use
\[
       AB^2+CF^2=(B+F)(AB+CF)+BF(A+C)
\]
and sum over \(0\le r<2d\). The \(BF\) terms give the first
summand of (4) by the sibling product. Changing the index from
\(r\) to \(r+\delta d\) in the other term gives the shift
\(-\delta d/2+d^2/2\bmod 2d\) for the squared factor.

## What vanishes at the requested coefficient

For \(N=3+hM,\ h<(4D^2-1)/(3D)\), through degree \(N\) we can
replace \(t^3 L_b\) by \(t(q^3)\). In the limit only pairs of
equal positive odd squares remain in the sum of cubes. By (3)
the first omitted term is at \(3+8(4^{b+1}-1)/3\).

At \(h=29,\ b=332192804\) the target \(N=3+29\cdot2^{332192807}\)
is 15 modulo 25. The coefficient of \(t(q^3)S(y)\) counts
\(3a^2+16n^2=N\) with \(a>0\) odd and \(n>0\).
Since \(-3\) is a nonsquare modulo five, this forces both
variables to be multiples of five, contradicting the residue
modulo 25. The same argument applies separately to each
\(t(q^3)y^d\), \(d=2\cdot4^i\). The control at \(m=93,\ h=29\)
has the corresponding obstruction at 137, which divides its \(N\)
exactly once.

To bound the remaining terms of (2), add the zero contribution
\(t^3 y^d L_b\) to each of them. By (1) the result uses the
sections of \(t^{1+8d}\) instead of \(J_r\). Thus a nonzero
coefficient would need
\[
           x^2+8d n^2=1+29M,\qquad x,n>0\text{ odd}.
\]
Since \(d<D\), this requires \(x^2=1\bmod8d\) and \(x\ne1\).
It follows that \(x\ge4d-1\). This excludes every
\(d\ge8\sqrt D\) at prize size, leaving \(0\le i\le83048201\).
The even coordinate \(2^{i+2}n\) has valuation \(i+2\).
The [center calculation at multiplier 29](proth_diffusion_swap.md)
already excludes valuations at least 83,048,190 by testing all
42,590,489 signed offsets against odd primes through 139.
Hence only \(0\le i\le83048187\) can contribute. The smallest
scales involve longer cycles than (4) handles.

## Exact degrees at every index

For \(Q\ge2\) each \(K_n\) is a monic polynomial over
\(\mathbf F_2\) with
\[
 \boxed{\deg_y K_n=\tfrac{Q}{2}\mu(n),\qquad
     \mu(n)=\sum_{i:\ \mathrm{bit}_i(n)=1}4^i.}                 \tag{5}
\]
In particular \(\deg_y K_{D-1}=Q(D^2-1)/6\). The finite sum
in (2) has degree \(Q(D^2-1)/6-2Q+2\) for \(D\ge4\), with
the unique maximum at \(d=2\) since
\(\mu(D-1-d)=\mu(D-1)-d^2\).

### A duplication identity with a free theta variable

Let \(s=q^8,\ z=1+U\), and form
\[
 C(z)=t^{-1}\sum_{u\in\mathbf Z}q^{(1+4u)^2}z^u,\qquad
 \Theta(z)=\sum_{n\in\mathbf Z}s^{n^2}z^n .
\]
Use brackets \([Q]\) as above, with \(z\) unchanged. The identities
\[
 \begin{aligned}
 \Theta(z)&=\Theta^{[4]}(z^2)+
     y\big(z C^{[8]}(z^4)+z^{-1}C^{[8]}(z^{-4})\big),\\
 C(z)&=C^{[2]}(z)\Theta^{[4]}(z)+
     y C^{[2]}(z^{-1})
        \big(C^{[8]}(z^2)+z^{-1}C^{[8]}(z^{-2})\big)
 \end{aligned}                                                \tag{6}
\]
hold by parity splitting. For the first, split \(n\) into evens
and the integers \(\pm(1+4u)\). For the second, multiply
\(C(z)\) by \(C(1)=1\), using indices \(u,v\). In the even
case take \(u+v=2l,\ u-v=2n\). The exponent of \(s\) in the
product after removing \(q^2\) is \(2(2l^2+l)+4n^2\).
In the odd case \(u+v=2l-1,\ u-v=2n+1\) it becomes
\(2(2l^2-l)+(2n+1)^2\). Both cases have \(u=l+n\). This gives
(6), including the indicated powers of \(z\).

Put \(c_i=[U^i]C(1+U)\), and similarly \(\theta_i\) for
\(\Theta\). At an arbitrary place over \(y=\infty\) write \(p\)
for pole order with \(p(y)=1\), allowing negative values and
\(p(0)=-\infty\). Then
\[
 p(c_i)=\mu(i)/2,\qquad
 p(\theta_i)\le\mu(i)/4\quad\text{with equality exactly at even }i.
                                                               \tag{7}
\]
All equality cases have leading coefficient one in the sense
that the appropriate power of the series, divided by the matching
power of \(y\), has residue one. The constant terms equal one.

Induct on the positive index. The odd-square part of the first
line of (6) is
\[
 y\sum_i c_i^8 U^{4i}(z+z^{-4i-1}).
\]
Each bracket begins at \(U^2\), giving pole order \(1+4\mu(i)\)
at index \(4i+2\). This equals \(\mu(4i+2)/4\), and is strictly
below the bound at larger indices since \(\mu\) increases strictly.
The even-square part attains the bound exactly at multiples of
four by induction. This proves the assertion for \(\theta\).

In the second line of (6), the multiplier of \(C^{[2]}(z)\)
therefore attains the bound \(\mu(l)\) precisely at even indices
\(l\). The multiplier of \(C^{[2]}(z^{-1})\) is
\[
 y\sum_i c_i^8 U^{2i}(1+z^{-2i-1}).
\]
It attains \(\mu(l)\) exactly at odd indices \(l=2i+1\).
Replacing \(z\) by \(z^{-1}\) preserves the leading contribution
of each \(c_i\) because \(z^{-1}-1=U+O(U^2)\).
Move \(c_n^2\) to the left. In the resulting equation for
\(c_n+c_n^2\) the contribution at a positive multiplier index \(l\)
has pole at most \(\mu(l)+\mu(n-l)\le\mu(n)\). A binary carry
strictly increases the sum of the fourth powers, so equality
holds precisely for nonempty subsets of the set bits of \(n\).
Exactly one of the two products reaches equality for each such
\(l\). There are \(2^{\mathrm{popcount}(n)}-1\) such subsets,
giving leading coefficient one. This proves (7) and also shows
that the \(c_n\) are integral and separable over \(\mathbf F_2[y]\)
and \(\mathbf F_2(y)\), respectively, by the triangular
Artin–Schreier equations.

### Passing to the inverse unit and the moment

Let \(T(s)=t(q)/q\), and \(B(U)=T(s(1+U))/T(s)\) in this
paragraph. The multiplier for the \(u\) term at index \(n\)
in \(B\) is \(\binom{2u^2+u}{n}\). As an integer-valued
polynomial modulo two this equals \(\binom un\) plus a combination
of \(\binom ui\) for \(i<n\). Indeed expand
\((1+U)^u(1+U^2)^{u^2}\) modulo two. For \(a+2j=n,\ j>0\),
the coefficient of \(\binom un\) in
\(\binom ua\binom{u^2}j\) equals \(n!/(a!j!)\), which is even.
The binomial-basis coefficients are integral by finite differences.
It follows that \(p([U^n]B)=\mu(n)/2\).

Here is a substitution bound used twice. Suppose \(Z(U)=U+O(U^2)\)
and \(p([U^i]Z)\le\lambda\mu(i)/16\) for \(i>1\). If input
coefficient \(f_i\) has pole order at most \(\lambda\mu(i)/2\),
its contribution through \(f_i Z^i\) at index \(n>i\) has
strictly smaller pole order than \(\lambda\mu(n)/2\). Indeed an
expanded term has \(n=\sum_{l\in i}2^l d_l,\ d_l\ge1\)
over set bits of \(i\), with some \(d_l>1\). Each such bit costs
at most
\[
 \lambda\left(4^l/2+2^l\mu(d_l)/16\right)
             <\lambda\,4^l\mu(d_l)/2
\]
since \(\mu(d_l)\ge4\). For \(d_l=1\) the substitution costs zero
beyond \(4^l\lambda/2\). Carrying to make \(n\) can only increase
the sum of the \(\mu\) weights.

Now \(y=sT(s)^8,\ A(y)=T(s)\), so
\(B(U)=H((1+U)B(U)^8-1)\). The substituted series satisfies
the bound with \(\lambda=1\). Induction in this triangular
identity yields \(p([W^n]H)=\mu(n)/2\).
Next put \(L=H^{[Q]}(V)\). The equation \(1+V=X L^8\) gives
\(p([W^n]V)\le Q\mu(n)/16\) from the previous coefficients
of \(L\), using \(p([W^n]X)\le\mu(n)/16\).
Applying the bound with \(\lambda=Q\) gives
\(p([W^n]L)=Q\mu(n)/2\). Multiplying by \(\psi\) preserves the
leading term when \(Q>1\), since positive \(\psi\) indices cost
at most \(\mu(i)/2\).

All these coefficients are integral over \(\mathbf F_2[y]\)
and separable over \(\mathbf F_2(y)\) by (6) and the triangular
substitutions. Formula (1) with any \(D>n,\ P=W^{D-1-n}\)
puts \(K_n\) in the perfect closure of
\(\overline{\mathbf F}_2(y)\), since the sum is invariant under
the theta group. Separability and integrality therefore put
\(K_n\) in \(\overline{\mathbf F}_2[y]\), and the binary series
expansion gives coefficients in \(\mathbf F_2\). This proves (5).

## An obstruction within the required precision

The full two-variable kernel for \(Q=2\) is transcendental over
\(\mathbf F_2(y,W)\). At the prize depth, already modulo
\((W^D,y^{2D})\), no nonzero polynomial in \(y,W,\mathcal K_2\)
of degree at most **83,048,187** in the kernel and at most
**\(2^{83048187}\)** in each of \(y,W\) vanishes. This concerns
the full rectangle of the kernel. Equations (3) and (4) give
examples where a particular row admits a much shorter formula.

For the proof set \(s_0=\lfloor b/2\rfloor\ge1\) and
\(B=2^{s_0-1}\). First consider an additive relation
\[
 \sum_{j=0}^{s_0-1} A_j(y,W)\mathcal K_2^{2^j}=0
                 \pmod{W^D,y^{2D}}
\]
with coefficient degrees at most \(B\) in each variable.
Let \(j_0\) be the first nonzero index and \(i_0\) its smallest
\(W\) shift. Read \(W^{2^{s_0}+i_0}\). By (5) this shift gives
a leading \(y\) degree between \(F=4^{s_0}/2^{j_0}\) and
\(F+B<2D\). Indeed at any eligible shift \(i\) the degree from
the kernel alone is \(\mu(2^{s_0}+i_0-i)/2^j\).
Larger shifts at \(j_0\) give less than \(F/3\), and any shift
at a larger \(j\) gives at most \(5F/8\) since
\(\mu(2^{s_0}+B)=5\cdot4^{s_0}/4\). As \(B\le F/4\), their
coefficient polynomials cannot reach the leading degree.
This contradicts the relation.

Finally suppose a polynomial \(P(y,W,Z)\) of positive \(Z\) degree
\(d\le s_0-1\) and coefficient degrees at most \(h\) vanishes
at \(Z=\mathcal K_2\) modulo that rectangle. Multiply each
\(Z^{2^j}\), \(0\le j\le d\), by the leading coefficient of
\(P\) to the power \(2^d-d+1\). Reduction modulo \(P\) gives
polynomial remainders of \(Z\) degree below \(d\) and coefficient
degrees at most \((2^d-d+1)h\). Each elimination of a top term
uses at most one leading coefficient factor and adds at most
\(h\) to the degrees. A nonzero dependence of the \(d+1\)
remainder columns is given by maximal nonzero minors with one
additional column, with coefficient degrees at most
\(d(2^d-d+1)h\). Including the common factor in the resulting
additive polynomial costs another \((2^d-d+1)h\). If
\((d+1)(2^d-d+1)h\le B\), the preceding argument rules this out.
At \(s_0=166096402,\ d\le83048187,\ h\le2^{83048187}\) this
inequality holds. Taking arbitrarily large \(b\) proves
transcendence.

## Checks

The [replay](proth_diffusion_moments.py) uses widths
\(1,2,4,8,16,32\) and \(Q=2,4,8,16\). It checks 252 monomial
trace values by direct summation and 159 exact leading degrees.
Enumeration of positive square pairs agrees on all 24 weighted
series through \(s^{256}\) after removal of \(q^{Q+1}\), and
on 516 individual coefficients in the isolation range.
The sparse formulas agree with the kernel to the available
precision. One low-priority thread used 0.1449 CPU seconds
internally and 17,432,576 bytes peak resident memory.
