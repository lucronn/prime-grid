# A third norm bit and a binary ladder for the tilted theta sections

## Scope and predictions · 2026-12-19

Work over \(\mathbb F_2\) with
\(F=F(t)=\sum_{n>0\ {\rm odd}}t^{n^2}\),
\(G=F(t^3)\) and \(Z=\xi+\xi^{-1}\).
Keep the [two-bit orientation and integer kernel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md).
The third low bit of
\(\theta(\beta)=(\beta^2-1)/8\) separates the
eight odd classes modulo 32 up to sign. I predict
that all eight projections can be formed from
**two** normalized unary series besides \(F\)
and their counterparts at \(t^3\). In particular
the next unknown split cancels in the odd factor.

At arbitrary dyadic precision there is a recursion
using one new Artin–Schreier equation per level,
then a binary ladder giving an arbitrary unary
residue class. It keeps a constant number of
**series** at once. The costs of their requested
energy coefficients and of combining many
different classes remain open.

The derivations below are on paper. A finite check
should compare every signed coefficient with direct
integer-theta enumeration, clearing denominators
or using the normalized formulas. Check the first
coefficient and exact support at each lift,
the zero and middle classes, the cubic substitution
and both choices of orientation. Dropping the
highest split in the scalar alone is a negative
control. Reject any identity at one discrepancy.

## A dyadic section and two rotation identities

For a power of two \(M=2^r,\ r\ge2\), put
\[
             U_c(M)=\sum_{n\in\mathbb Z,\ n=c\bmod M} t^{n^2}.
\]
The subscript is periodic and \(U_c=U_{-c}\).
The two exceptional classes give \(U_0=1\)
and \(U_{M/2}=0\). For an even subscript,
\(U_{2a}(M)=U_a(M/2)^4\), directly by scaling.
For odd \(c\) the leading term is unique and
the section is nonzero. Define
\[
   \lambda_c=U_c(2M)/U_c(M),\qquad
   J_r=1+\lambda_1,\quad A_r=U_1(M),\quad
   B_r=U_2(M),\quad C_r=U_3(M).
\]
Use a ratio only when its denominator is nonzero.
In particular \(J_r=U_{M-1}(2M)/A_r\) starts in
degree \(M^2-2M\).

For odd \(c,d\), rotating a pair of indices
\(m,n\) to \((m+n)/2,(m-n)/2\) gives
\[
 \boxed{\lambda_c+\lambda_d
 =1+\frac{\big(U_{(c+d)/2}(M)U_{(c-d)/2}(M)\big)^2}
             {U_c(M)U_d(M)}.}                                \tag{1}
\]
Indeed on the left before division take products
with the same high bit for \(m=c\bmod M\) and
\(n=d\bmod M\). Their rotated residues are fixed
modulo \(M\). Conversely every pair of integers
in those rotated classes gives the two original
lifts with equal high bits. The old exponent is
twice the new sum of squares. Hence the two
products add to the numerator on the right,
and the normalized sum is
\(\lambda_c\lambda_d+(1+\lambda_c)(1+\lambda_d)\).

There is a same-level form as well. Put
\(V_c=U_c(2M)\) for this paragraph. For any
integers \(a,b\), including different parities,
\[
  \boxed{V_{a+b}V_{a-b}=(V_aV_b+V_{a+M}V_{b+M})^2.}           \tag{2}
\]
The determinant-two rotation now takes inputs of
residues \(a+b,a-b\bmod2M\) into classes
\(a,b\bmod M\) with equal high bits. Equation (2)
also follows by squaring the two high-bit products.
Using ordinary integer series without the indicated
Frobenius substitution would introduce a cross term.

## A constant-state sequence of splitting equations

There is a division-free implementation of the
common odd split. Write \(P=P_F\) for the
[unary derivative](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
satisfying \(P+P^2=F^8\) with zero constant,
or explicitly
\(P=\sum_{n\ge1}(t^{8n^2}+t^{16n^2})\).
Then
\[
 \begin{aligned}
 A_2&=F,\quad J_2=P,\quad Z_2=F^{16},\\
 A_{r+1}&=A_r(1+J_r),\\
 J_{r+1}+J_{r+1}^2&=Z_r J_r^4,\qquad J_{r+1}(0)=0,\\
 Z_{r+1}&=Z_r^2(1+J_r)^8 .                                   \tag{3}
 \end{aligned}
\]
Here \(Z_r\) denotes an auxiliary series, distinct
from the Chebyshev variable \(Z\). For a positive
order right side \(g\), the zero-constant solution
of \(J+J^2=g\) is \(\sum_{i\ge0}g^{2^i}\).
The initial value \(J_2\) follows because the
\(\pm3\bmod8\) section of \(F\) has coefficient
\(\theta(n)\bmod2\) on odd squares. Jacobi's
cube gives its ratio to \(F\) as \(P\).

### Derivation

Let \(D_r=C_r+A_rB_r^2\). For \(r\ge3\)
put \(e=B_{r+1}/B_r=(1+J_{r-1})^4\).
Set \(A=A_r,B=B_r,C=C_r,\lambda=1+J_r\).
Use (1) with \(c=1,d=3\) to get
\[
                C_{r+1}=C J_r+A B^2.
\]
On the other hand (2) at \(a=1,b=2\) gives
\[
   A_{r+1} C_{r+1} = A^2 B^2(\lambda+e+1)^2.
\]
Substitute \(A_{r+1}=A\lambda\) and cancel \(A\).
The result is
\[
        D_r J_r(1+J_r)=A_r B_r^2(1+e^2).                     \tag{4}
\]
Also
\[
 \begin{aligned}
 D_{r+1}
  &=D_r J_r+A B^2\lambda(1+e^2)
    =D_r J_r^3 .
 \end{aligned}
\]
At \(r=2\), \(B_2=0\). Directly
\(D_2=F,\ D_3=FP+F^9(1+P)=FP^3\), giving
the same update from the start. Hence \(D_r\)
is nonzero at every level.

Define \(Z_r=A_r^9 J_r(1+J_r)/D_r\).
This gives \(Z_2=F^{16}\). Using (4) at level
\(r+1\), \(B_{r+1}=A_r^4\) and the update for
\(D_{r+1}\) gives
\[
 J_{r+1}(1+J_{r+1})
   =\frac{A_{r+1} A_r^8 J_r^8}{D_{r+1}}=Z_r J_r^4 .
\]
Substitute this into the definition of \(Z_{r+1}\)
to get the last line of (3). The only divisions
here are in the proof.

### Valuation normalization

Let \(\ell_r=M^2-2M\).
Then \(v_t(J_r)=\ell_r\) and
\(v_t(Z_r)=\ell_{r+1}-4\ell_r=4M\).
Write \(\widehat J_r=t^{-\ell_r}J_r\),
\(\widehat Z_r=t^{-4M}Z_r\),
\(\widehat A_r=A_r/t\). With
\(h=1+t^{\ell_r}\widehat J_r\) use
\[
 \widehat A_{r+1}=\widehat A_r h,\quad
 \widehat Z_{r+1}=\widehat Z_r^2 h^8,\quad
 \widehat J_{r+1}
   =\widehat Z_r\widehat J_r^4+
                   t^{\ell_{r+1}}\widehat J_{r+1}^2 .
\]
All three normalized series have constant one.
Computing \(n\) coefficients of each requires no
extra leading zero precision. With \(g=\widehat Z_r
\widehat J_r^4\) the last expression is a sum of
\(t^{(2^j-1)\ell_{r+1}}g^{2^j}\). It can also be
evaluated by a linear pass over coefficients,
adding the known lower-index term where present.

## Arbitrary class by a binary ladder

Fix \(M=2^r\), \(V_c=U_c(2M)\), and take
\(X_a=(V_a,V_{a+M})=(p,q)\),
\(X_{a+1}=(v,w)\). Then
\[
 \begin{aligned}
 X_{2a}&=\left((p+q)^4,\ \frac{(pq)^2}{V_{M/2}^4}\right),\\
 X_{2a+1}&=\left(\frac{(pv+qw)^2}{V_1},\
                   \frac{(pw+qv)^2}{V_{1+M}}\right).
 \end{aligned}                                                \tag{5}
\]
The first coordinate of the double follows from
even scaling. For its second coordinate take
\(a+M/2,M/2\) in (2) to obtain
\(pq=V_{M/2}^2(V_{a+M/2}+V_{a-M/2})^2\),
and then use even scaling again. For the odd
pair use \(a+1,a\) in (2), also shifting the
first by \(M\). The constants are
\[
   V_{M/2}=F^{(M/2)^2},\quad V_1=A_r(1+J_r),
                       \qquad V_{1+M}=A_r J_r .
\]
The first uses the section 1 modulo four.
Initialize \(X_0=(1,0)\) and
\(X_1=(V_1,V_{1+M})\), retaining two consecutive
pairs as each binary digit of the desired index
is read. The requested label can first be folded
into \([0,M]\) by periodicity and sign. The two
endpoints are known directly. For internal labels
the intermediate indices never exceed \(M\).

All Laurent divisions in (5) have a corresponding
version with unit denominators. Normalize each
pair as
\[
   \widehat X_a=(t^{-a^2}V_a,\ t^{-(M-a)^2}V_{M-a}).
\]
Use \(p,q,v,w\) now for the normalized entries at
\(a,a+1\), and \(A_0,B_0\) for the two normalized
entries at 1. Put \(F_0=t^{-M^2/4}V_{M/2}\).
For \(2a\le M\) and \(2a+1<M\), respectively,
\[
 \begin{aligned}
 \widehat X_{2a}
   &=\left((p+t^{M(M-2a)}q)^4,\ \frac{(pq)^2}{F_0^4}\right),\\
 \widehat X_{2a+1}
   &=\left(\frac{(pv+t^{2M(M-2a-1)}qw)^2}{A_0},\
            \frac{(pw+t^{2M}qv)^2}{B_0}\right).              \tag{6}
 \end{aligned}
\]
In particular \(A_0=\widehat A_r(1+J_r)\),
\(B_0=\widehat A_r\widehat J_r\).
These formulas follow by comparing the known
lowest powers in (5). Even the middle case
\(2a=M\) gives the cancellation in the first
coordinate exactly.

Thus one arbitrary residue uses \(O(r)\) series
operations and \(O(1)\) live series, including
the base tower. For a dense truncation of length
\(n\), with series multiplication cost \(M_{\rm mul}(n)\),
the arithmetic is \(O(r(M_{\rm mul}(n)+n))\)
after the three unit inverses are found. The
series alone take \(O(n)\) bits, plus indexing,
precision bookkeeping and multiplication workspace.
High shifts can be discarded at the requested
precision. This result concerns a single component
of a unary input. Full clipped convolution would
need either many such components or a new rule
for their joint contraction.

## The third norm bit with no new split

In the [two-height kernel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md),
the two unscaled factors marked by their signed
offset in characteristic two are
\[
 \begin{aligned}
 {\cal A}(F,Z)&=\sum_{m,n>0\ {\rm odd}}
                     t^{m^2+2n^2} C_{mn}(Z),\\
 {\cal B}(F,Z)&=F+
    \sum_{k\ge1}\sum_{m,n>0\ {\rm odd}}
                  t^{m^2+2^{2k+1}n^2}C_{mn}(Z^{2^k}),
 \end{aligned}                                                \tag{7}
\]
where \(C_a(Z)=\xi^a+\xi^{-a}\) with
\(C_0=0,C_1=Z,C_{a+1}=ZC_a+C_{a-1}\).
Both formulas use positive odd magnitudes. The
two signs produce the marked pair represented
by \(C_{mn}\). The \(F\) is the zero term of
the even coordinate, taken once.

### Passing between multiplicative labels and norm bits

For nonnegative \(s\) the map
\[
   a\bmod 2^{s+2}\ \text{odd up to sign}
       \longmapsto\theta(a)=(a^2-1)/8\bmod2^s
\]
is a bijection. Indeed congruence of the squares
modulo \(2^{s+3}\) implies that one of \(a-b,a+b\)
is divisible by \(2^{s+2}\), since the other has
valuation one. Conversely either sign choice with
that divisibility suffices. Write \(\Phi_s\) for the
linear map on a coefficient vector in the basis
\(z^i,\ 0\le i<2^s\), taking \(z^i\) to
\(C_a(Z)\bmod Z^{2^{s+1}}\) at the corresponding
class. It is well defined by
\(C_{a+2^{s+2}}+C_a=C_{a+2^{s+1}}Z^{2^{s+1}}\).
It is invertible onto the odd powers at this precision
since the polynomials \(C_a\) for
\(a=1,3,\ldots,2^{s+1}-1\) are monic of distinct
successive odd degrees. Triangular back substitution
recovers the class **up to sign**, once per pair.

For the third bit, \(s=3\), use the following table:
\[
 \begin{array}{c|rrrrrrrr}
    a&1&3&5&7&9&11&13&15\\ \hline
    \theta(a)\bmod8&0&1&3&6&2&7&5&4 .
 \end{array}
\]
Here \(z\) denotes a residue label and \(Z\) the
Chebyshev variable. A superscript \([2^b]\)
raises **coefficients only** to \(2^b\).
For \(s\le3\) ordinary cyclic multiplication
of the vectors is appropriate because
\(\theta(mn)=\theta(m)+\theta(n)+8\theta(m)\theta(n)\)
is then additive modulo \(2^s\).

### Division-free specialization of the sections

Use \(p=P,\ h=1+p,\ j=J_3\).
From (3),
\[
                 j+j^2=p^6h^2,\qquad j(0)=0 .
\]
The four classes \(1,3,5,7\bmod16\) divided by
\(F\) are respectively
\[
   a=h(1+j),\qquad b=p(h^2+j),\qquad
   c=p(p^2+j),\qquad d=h j .
\]
For 1 and 7 this is the split of \(Fh\).
For 3 and 5, (1) at \(M=8\) and indices
1 and 3 gives \(\lambda_1+\lambda_3=p^2\).
Use \(z^8=1,\ u=1+z,\ u^8=0\) and set
\[
 \begin{aligned}
 L&=a+bz+d z^2+c z^3,\\
 T&=a+p h^{10}(1+j)z+h j(p^4+j^2)z^2\\
  &\hspace{34mm}+(p^3h^8(1+j)+p h^6j)z^3 .
 \end{aligned}                                                \tag{8}
\]
The different order in \(L\) uses \(\theta\bmod4\).

To verify \(T\), temporarily write \(\lambda=\lambda_1\)
at \(M=16\). If the eight new classes are normalized
by \(F\), their vector in the \(z\)-basis is
\[
 W=\sum_{m>0\ {\rm odd}} (t^{m^2}/F)z^{\theta(m)}
     = L(1+\lambda u^4)+u^4 T \pmod{u^8}.                   \tag{9}
\]
In fact \(u^4=1+z^4\) toggles the top-bit choice
when added times an old basis vector. Among the
representatives \(1,3,5,7\), only 7 has high
bit one in the table. Its split is therefore
reversed relative to the other three. Formula (1)
with first index 1 gives the four coefficients of
\(T\), in increasing order, as
\[
     a,\quad p h^9 a,\quad d+F^{32} b^2/a,
                                   \quad p h^9 b^2/a.
\]
Here \(U_2(16)=(Fh)^4,\ U_4(16)=F^{16}\).
Using \(b^2/a=p^2(1+j)/h+j/h^3\)
from \(j(1+j)=p^6h^2\) gives exactly (8).
In terms of the earlier normalized binomial derivative
\(Q\), one also has \(j=Q+p^3\) from \(Q=c+d\).

The new split has
\(\lambda+\lambda^2=p^4h^{12}j^4\) by (3).
In the odd factor of (7) one needs \(WW^{[2]}\).
The cross term of order \(u^8\) disappears, leaving
\[
 E=LL^{[2]}(1+p^4h^{12}j^4 u^4)
                 +u^4(LT^{[2]}+TL^{[2]})\pmod{u^8}.        \tag{10}
\]
This avoids ever evaluating \(\lambda\). Replacing
it by zero in the individual factor \(W\) would
drop the \(p^4h^{12}j^4\) term.

### Both factors through degree 15

Take the indicated cyclic products before changing
from \(z\) to \(Z\). If \(s<3\), reduce vectors
modulo \(z^{2^s}-1\) before applying \(\Phi_s\).
Equations (7)–(10) give
\[
 \begin{aligned}
 {\cal A}(F,Z)&=F^3\Phi_3(E),\\
 {\cal B}(F,Z)&=F
   +F^9\Phi_2(LL^{[8]})(Z^2)
   +F^{33}\Phi_1(LL^{[32]})(Z^4)+F^{129}Z^8
                                   \pmod{Z^{16}} .             \tag{11}
 \end{aligned}
\]
The even-coordinate valuations 1, 2 and 3 lower
the required label precisions to 2, 1 and 0 bits.
All higher valuations disappear. Substitution
\(t\mapsto t^3\) throughout gives the \(G\) versions.

For \(w\) odd, \(e=+1\) if \(w=3\bmod4\) and
\(e=-1\) if \(w=1\bmod4\), take the coefficient
of \(t^{2w}\) in
\[
  \begin{cases}
    {\cal A}(F,Z){\cal B}(G,Z+Z^3),&e=+1,\\
    {\cal B}(F,Z){\cal A}(G,Z+Z^3),&e=-1 .
  \end{cases}
\]
The substitution is required by \(C_{3a}=C_a(C_3)\).
At this precision the previous degree-seven
shortcut interchanging \(F,G\) and substituting
\(C_3\) in the full product no longer applies:
\(C_9(Z)^2=Z^2+Z^{10}+Z^{14}\bmod Z^{16}\).
Use inverse \(\Phi_3\) to read the eight parities
at \(\beta\bmod32\) up to sign. The full norm
\(w^2-2\beta^2\) is thereby distinguished modulo
128, and the actual signed representative in
the positive half-line is counted once. This
calculation grants every positive offset with
\(2\beta^2<w^2\) and the chosen norm bits.
The full physical address remains to be imposed.

## Cancellation of the common split at every precision

The same cancellation works when \(s>3\), with
one correction. Use the group algebra on the
residue labels whose product is
\[
                 i\odot j=i+j+8ij\bmod2^s .
\]
It is the group of odd units modulo \(2^{s+2}\)
up to sign in the \(\theta\) coordinate. In
particular it is cyclic, since 5 has order
\(2^s\) modulo \(2^{s+2}\) by repeated squaring
and its powers are all 1 modulo four. Ordinary
additive convolution in \(\theta\) would lose a
carry starting at the fourth bit. The labels
\(i=j=1\) give 10 instead of 2 modulo 16.

Write \([i]\) for the basis element of a label.
The element \(H=[0]+[2^{s-1}]\) has square zero
and its multiplication adds the high-flipped copy
of each term. Lift one section for each old
residue to the lower half of the new label space,
calling the normalized sum \(L\). At \(M=2^{s+1}\)
all new splits \(\lambda_c\) of the odd classes
differ from the common \(\lambda_1\) by the
known expression (1). Thus (9) becomes
\[
                W=L(1+\lambda_1 H)+HT .
\]
For an old representative \(c\), the matching
coefficient of \(T\) is its normalized mass times
\[
     1+(\lambda_c+\lambda_1)
       +[\theta(c)\bmod 2^s\ \text{has high bit one}].
\]
The brackets in this last expression are an
indicator. This determines \(T\) entirely at
the old level. At \(s\ge2\), set
\(g=\lambda_1+\lambda_1^2=Z_s J_s^4\) by (3).
For a positive integer \(b\),
\[
 \begin{aligned}
 WW^{[2^b]}={}&LL^{[2^b]}
             \left(1+H\sum_{i=0}^{b-1}g^{2^i}\right)\\
            &+H\left(LT^{[2^b]}+TL^{[2^b]}\right).
 \end{aligned}
\]
This is just \(H^2=0\) and telescoping of
\(\lambda_1+\lambda_1^{2^b}\). For the even
factor use \(b=2k+1\) and the reduced precision
\(s-k\) as in (7), with the trivial classes at
zero bits and the base \(J_2\) at one bit.
Cubic substitution is always performed on the
appropriate factor.

The tower reduces the number of independent
common split series. A direct application of
the last vector formula still keeps \(2^s\)
labels. Even the one-class ladder leaves
series whose energy degree is comparable to the
height for direct convolution. Neither result
licenses a measured speedup for the 108-call
plan. With 15,612,801–17,612,443 modeled T4
seconds left after reserve, setup, proof and
replay, its average allowance is about
144,563–163,078 seconds per full read including
generation and validation. An implicit contraction
would have to avoid both the full group algebra
and the full energy stream. A next test is whether
the two simultaneous branch values of the address
carry can be propagated through (5) or (6) on a
bivariate product, retaining the true energy and
the cube action at every step.
