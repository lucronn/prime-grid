# Square identities among nearby trace signs

## Question and scope

Can a product or ratio of signs at the first reduced trace
pair collapse to a square using earlier levels of the
[proof ladder](prime_trace_feature.md)? Treat the prefix
index as a variable and fix its later binary digits.
This is a test for identities of rational functions.
It does not bound accidental square factors at a particular
integer index or correlations of the signs with primality.

Use the [trace notation](prime_trace_symbols.md) with
\(\alpha=2+\sqrt3\) and \(\alpha^m=U_m+\sqrt3 V_m\).
For integers \(m\) put
\[
\begin{array}{ll}
 S_{2m}=V_m, & C_{2m}=U_m,\\
 S_{2m+1}=A_m=U_{m+1}-U_m, &
 C_{2m+1}=B_m=(U_{m+1}+U_m)/3 .
\end{array}
\]
Then \(S_{-r}=-S_r,\ C_{-r}=C_r\). With
\(\lambda=\sqrt\alpha\), the respective numerators are
\(\lambda^r-\lambda^{-r}\) and
\(\lambda^r+\lambda^{-r}\). For even \(r\) their
divisors are \(2\sqrt3,2\), respectively, and for odd
\(r\) they are \(\sqrt2,\sqrt6\). In particular
\[
 S_{2r}=2^{[r\ {\rm even}]}S_r C_r,\qquad
 A_m^2-3B_m^2=-2.                                      \tag{1}
\]

## Sharing work inside a moving window

For \(0\le s<r\le h\) put \(t=r+s,\ u=r-s\).
The addition laws give
\[
\begin{aligned}
 U_{j+r}+U_{j+s}&=
   \begin{cases}2C_{2j+t}C_u& u\text{ even},\\
                 3C_{2j+t}C_u& u\text{ odd},\end{cases}\\
 U_{j+r}-U_{j+s}&=
   \begin{cases}6S_{2j+t}S_u& u\text{ even},\\
                   S_{2j+t}S_u& u\text{ odd}.\end{cases}
\end{aligned}
\]
Consequently the \(h(h+1)\) signed comparisons need at
most \(4h-2\) moving symbols per label, plus the signs
of the fixed factors for the \(h\) distances. For \(h=12\)
the latter are all known on the grid. Through \(u=11\)
the largest factor is \(A_5=989\), and at 12 the pair
is \(780,1351=7\cdot193\). The wheel through 1129 and
the known residue modulo 24 give all their signs by
reciprocity. Thus 156 comparisons require at most 46
Jacobi evaluations per slot, or \(46\cdot 2^{24}\)
over the grid. Multiplication also preserves zeros.
The label moduli differ across slots even when a
numerator repeats. This count charges one evaluation
per slot and omits generation and subsequent products.
With \(h=1\) the two comparisons still need both
moving factors \(A_j,B_j\) in this representation.

## Which products reduce to squares?

Allow any finite product and ratio of the \(S_r,C_r\)
with affine integer indices \(r=a j+b\). This includes
signed comparisons between different levels once the
binary suffixes are fixed, by the same addition laws
with indices \(i+k,i-k\) for \(U_i\pm U_k\).
Remove constant indices and overall signs, handle
identically zero expressions separately, and change
negative slopes to positive ones by reflection.
Whenever both coefficients of an \(S\) index are even,
use (1) in the forward direction. Keep the constant
factors. Collect equal factors with their signed
multiplicities.

**Criterion.** Up to a nonzero constant, the resulting
expression is a square in \(\mathbb C(z)\), for
\(z=\lambda^j\) treated as an indeterminate, exactly
when every remaining multiplicity is even.

For necessity, the nonzero roots of a factor with
index \(a j+b\) satisfy
\[
                 z^{2a}=\pm\alpha^{-b},
\]
with the positive sign for \(S\). They are simple.
Distinct \(b/a\) give distinct radii. At one radius
write \(a j+b=d(a_0 j+b_0)\) with \(d>0\) and
\(\gcd(a_0,b_0)=1\). Put \(w=\alpha^{b_0}z^{2a_0}\).
The remaining \(S\) factors have \(w^d=1\) with \(d\)
odd. The \(C\) factors have \(w^d=-1\).

If an \(S\) has odd multiplicity, choose the largest
such \(d\) at this radius and take \(w\) of order
exactly \(d\). No smaller \(S\) and no \(C\) has this
root. If a \(C\) has odd multiplicity, take the largest
such \(d\) and choose \(w\) of order \(2d\). No smaller
\(C\) and no remaining \(S\) has this root. In either
case every lift to \(z\) has odd valuation, impossible
for a square. Conversely even multiplicities exhibit
the square directly.

For the window above the \(2h-1\) different values
of \(t\) have distinct radii. At each, the original
\(S_{2j+t},C_{2j+t}\) have disjoint roots. Thus the
\(4h-2\) moving factors are independent modulo squares
and constants in this rational-function model.
For \(i=2^k j+b\), each raw neighbor \(A_i,B_i\)
has index \(2^{k+1}j+2b+1\), already primitive.
Any two traces from strictly earlier levels have
sum and difference indices of slope at most \(2^k\);
none can have this radius. Multiplying by earlier
comparisons cannot remove either raw sign by an
algebraic square. The conclusion also holds if an
index is further restricted to a nonconstant affine
subprogression, since each nonzero simple root lifts
to simple roots under a monomial substitution.

## A control that would give a spurious prime rule

Write \(i=2j+\epsilon,\ \epsilon\in\{0,1\}\) and
\(l=j+\epsilon\). Directly from addition,
\[
\begin{aligned}
 A_i+(-1)^\epsilon&=2U_l A_j,&
 A_i-(-1)^\epsilon&=6V_l B_j,\\
 B_i+1&=2U_l B_j,& B_i-1&=2V_l A_j .
\end{aligned}
\]
Their product is \(3(B_i^2-1)^2\) by (1). On units
the Jacobi sign is always \(-1\) for \(N=7\bmod24\),
including composites. For instance at \(i=1\) the
four factors are \(4,6,4,2\), all units modulo both
7 and \(55=5\cdot11\). When a factor is a nonunit
the product symbol is zero. Ratios are used only for
units. In general a successful symbolic cancellation
leaves just the signs of its explicit constant factors,
which may themselves vary with the label if they lie
outside the wheel. No prime-specific enrichment or
reduction in full proof cost follows from these identities.
