# A forced block in the dual Hecke polynomials

## Bound and explicit multiplier · 2026-12-19

Write \(X=qE(q^{24})\), \(E(z)=\prod_{m\ge1}(1+z^m)\),
\(Y=X^{24}\), \(O=X^7\), \(H_J=X^7Y^{J^2}\) for \(J=2^r\).
Use the [Hecke transpose](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md)
and the [degree, height and recurrence results](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md)
over the binary field. Let \(L_J\) be the least \(L\) for which
\(O\) is in the span of \(T_d H_J\) with \(d\le L\) and
\(d=1\bmod24\). Then
\[
 1+24\lceil J^2/7\rceil \ \le\ L_J\ \le\ 8J^2+17 .           \tag{1}
\]
In fact, putting \(D=(J^2+2)/3\), an explicit witness is
\[
 \boxed{O=\sum_{t=0}^{D}
        \big([z^{D-t}]E(z)^{-17}\big)\,T_{1+24t}H_J .}       \tag{2}
\]
The coefficient rule is the same at every level. The lower
bound in (1) is the first possible contribution at index seven.
The upper bound comes from a complete interval of forced
coefficients of every dual polynomial. It does not settle the
observed one-step pattern for the optimal \(L_J\).

## Dual operators and the height code

Set \(A=T_7,\ C=T_{13}\), \(E_j=X^{1+6j}\) and \(A_j=AE_j\).
For \(n=7\bmod24\), the action of \(T_n\) on the span of the
\(E_j\) is of the form
\[
              T_n=A\big(c_n+V_n(A^2,C^2)\big),
 \qquad V_n(0,0)=0,\qquad c_n=[q^n]O .                      \tag{3}
\]
Indeed the [Hecke structure](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md)
puts operators of index one modulo six in the algebra of
power series in \(A,C\). For composite indices, expand the
prime-power polynomials. The primes five modulo six contribute
an even total number of factors \(T_5\) after expanding each
prime operator, and \(T_5^2\) belongs to the same algebra by
[Monsky, Corollary 4.21 and Theorem 5.5](https://arxiv.org/pdf/1508.07523v2#page=19).
The output class modulo 24 picks the summands with an odd
power of \(A\) and an even power of \(C\). Acting on \(O\)
gives \(c_nX\), since \(AO=X\) and \(CO=AX=0\). Reading
coefficient one gives the stated \(c_n\). All series in the
operators truncate on the fixed polynomial under study.

For an integer \(k\ge0\) let \(B(k)=\sum_i k_i4^i\), where
\(k_i\) are the binary digits. The code \([a,b]\) denotes
\(E_{B(a)+2B(b)}\) of height \(a+b\). Both \(A,C\) strictly
lower ordinary degree in \(X\) and lower height by at least
one. In residue one modulo 24 the monomial \(XY^d\) has
code \([2i,2j]\) when \(d=B(i)+2B(j)\). Thus its half-height
is the sum of the binary numbers obtained by separating
the two bits of each base-four digit of \(d\).

## The polynomial before taking proper descendants

Let \(M=(J^2-1)/3\), with \(r\) base-four digits all one.
Put \(\Phi_J=AH_J\). The part of \(\Phi_J/X\) above degree
\(M\) in \(Y\) is exactly
\[
 Y^{J^2}+\sum_{i=1}^r Y^{d_i},\qquad
 d_i=\sum_{v=1}^{i-1}4^{r-v}+2\cdot4^{r-i},\quad 1\le i\le r .
                                                                  \tag{4}
\]
In base four the \(d_i\) consist of \(i-1\) ones, a two,
and then zeros to length \(r\). For \(r\ge1\) the smallest
is \(d_r=M+1=D\).

To prove (4), the shift recurrence on \(A_j\) gives, for
every power of two \(s\),
\[
 A_{j+8s}=X^{48s}A_j+X^{12s}A_{j+2s}+X^{6s}A_{j+s}.
\]
Indeed raise the annihilating polynomial in the shift
operator to the \(s\)-th power. For \(J\ge2\) take \(j=1\)
and \(s=J^2/2\) to get
\[
 \Phi_J=X^{1+24J^2}+X^{6J^2}\Phi_{J/2}
                    +X^{3J^2} A_{1+J^2/2}.                  \tag{5}
\]
The last term has degree in \(X\) at most \(6J^2+7\), hence
at most \(1+6J^2\) by its residue modulo 24. Its degree
after dividing by \(X\) in \(Y\) is at most \(J^2/4\le M\).
The middle term prefixes the base-four digit one to the
lower-level exponents below \((J/2)^2\). Its top exponent
becomes \(2\cdot4^{r-1}\), and the lower-level cutoff maps
to \(J^2/4+((J/2)^2-1)/3=M\). This proves the list by
induction from \(\Phi_1=A_5=X^{25}\).

## Why every proper descendant misses the block

For the initial term \(Z_J=XY^{J^2}\), \(CZ_J=0\).
Indeed \(Z_J\) counts the form \(x^2+24J^2z^2\) with
\(x,z>0\) odd and \(3\nmid x\). The prime 13 is inert
for the form since \(-6\) is a nonsquare modulo 13 and
\(2J\) is a unit. Divisibility forces both inputs to be
multiples of 13, giving the cancellation in \(T_{13}\).

Also \(\deg_X AZ_J=8J^2-1\). At \(J=1\) this is
\(A_4=X^7\). For \(J\ge2\) the shift recurrence with
\(j=0,\ s=J^2/2\) and \(A_0=0\) gives
\[
       AZ_J=X^{6J^2}AZ_{J/2}+X^{3J^2}A_{J^2/2}.
\]
The first term has degree \(8J^2-1\) by induction, while the
second has degree at most \(6J^2+1<8J^2-1\). Therefore
\(A^2Z_J\) has degree at most \(8J^2-7=1+24M\) by residue.
All nonconstant words in \(A^2,C^2\) on \(Z_J\) stay below
or at this cap.

For \(d_i\) in (4) the half-height is
\(\sum_{v=1}^i2^{r-v}=J-2^{r-i}\). Every integer \(d\)
with \(M<d<d_i\) has a strictly greater half-height.
Indeed its first base-four digit greater than one when
compared to the all-ones string must come **after**
position \(i\). Equality there with the digit two could
only give \(d\ge d_i\), since the remaining digits of
\(d_i\) are zero. All earlier positions are ones, and at
the first greater digit at least one bit contributes.
This yields a strictly larger sum. Since proper descendants
lower both ordinary degree and height, no such \(d\) can be
reached. Terms at or below \(M\) cannot reach the block
either.

It follows from (3) that \((T_nH_J)/X\) above \(M\) is
exactly \(c_n\) times the list (4). Every dual combination
with \(\sum_n c_n u_n=1\) therefore has a nonzero coefficient
at \(XY^D\). Its order in \(q\) is at most \(1+24D\) by
the distinct initial exponents of the monomials. This proves
the upper bound in (1) by transposition. For \(J=1\) the
initial term itself gives \(D=1\).

## Direct witness without an elimination search

Let \(q=q(X)\) be the compositional inverse of \(X(q)\).
For \(m=1+24D,\ j=1+24t\le m\), formal Lagrange inversion
gives
\[
 [X^m]q(X)^j
   =\frac jm [z^{D-t}]E(z)^{-m}=[z^{D-t}]E(z)^{-17}.
\]
One may lift the defining product to the integers before
inversion and reduce modulo two. Both \(j,m\) are odd,
and \(m=8J^2+17\), so the factor \(E(z)^{-8J^2}\) is one
through degree \(D<8J^2\) by Frobenius. Thus reading the
coefficient of \(XY^D\) in \(T_n H_J\) takes exactly the
linear combination of its first \(D+1\) possible coefficients
shown in (2). By symmetry of the Hecke coefficient formula,
\([q^j]T_nH_J=[q^n]T_jH_J\). This gives (2) in residue
seven modulo 24. Both sides have support there.

For an independent finite check compare the complete forced
block in (4) for the individual \(T_nH_J\) to \(c_n\) times
the prediction, including \(c_n=0\). Separately test (2)
using the full divisor corrections at each index. A mismatch
rejects the relevant identity. The formula can require
\(D+1\) coefficient weights and many dilations. This paper
bound on the largest sufficient index gives no timing gain
for the final square sum.
