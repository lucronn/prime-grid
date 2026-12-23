# The supersingular trace by finite weights on cyclic subgroups

## Question and result · 2026-12-19

Can the [cyclic trace](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycartier.md)
at \(j^2\) be evaluated just at exceptional subgroups fixed
by extra automorphisms or by Frobenius? Use \(N=7\bmod24\)
and the [supersingular family](quadratic_line_radius_strip_singular_grid_cmfixed.md)
\[
       E_t:y^2+txy+y=x^3,\qquad
       \Delta=1+t^3,\qquad j=t^{12}/(1+t^3).
\]
At \(t=0\) the fourth-power Frobenius is \([-2]\), by the
trace zero over \(\mathbb F_2\). Every cyclic subgroup
\(G\subset E_0\) of order \(N\) is thus defined over
\(\mathbb F_4\). In sums over \(G^+\) use one point from
each nonzero pair modulo sign. Define
\[
 P_k=\sum_{Q\in G^+}x_Q^k,\quad
 F_G(V)=\prod_{Q\in G^+}(V+x_Q^3),\quad
 w(G)=[F'_G(1)\ne0]\operatorname{Tr}_{4/2}(P_9+P_3).
\]
All coordinates here are on the special fiber and the
symmetric data take values in \(\mathbb F_4\).

**Exact formula.** Take one \(G\) in each orbit under
automorphisms of the source and second-power Frobenius.
Then
\[
              [j^2]W_{1,N}=\sum_{\rm orbits} w(G)
                        =2^{\omega(N)-1}\pmod2.             \tag{1}
\]
The left term is the base-line Hasse coefficient with the
full ramified multiplicities. The last term is the prime bit
on the [present signed grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Formula (1) requires no reciprocals, isogeny series or torsion
lifts once the indicated finite weights have been obtained.
Taking only exceptional orbits fails already at 31.

## Normalizing the cube root

The cyclic groups lift uniquely to \(E_t\) over the complete
local ring with algebraically closed residue field, since
the torsion of odd order is étale. On the generic fiber
they give all the terms of the trace. Use the normalized
Vélu quotient with the same \(a_1,a_2,a_3\) and with
discriminant \(\Delta'_G\). The branch of
\(R_N=X/X_N\) has cube \(j'/j=\Delta/\Delta'_G\).
It is important to determine the cube root, not merely
its cube.

On any Weierstrass curve in characteristic two the four
\(x\) coordinates of the nonzero three-torsion lines are
the roots of
\[
           x^4+b_2x^3+b_4x^2+b_6x+b_8.
\]
For any partition of these four into pairs use
\(M=(x_1+x_2)(x_3+x_4)\). The three such values have
sum zero, pairwise product sum \(b_4^2+b_2b_6=0\), and
product \(b_6^2+b_2b_4b_6+b_2^2b_8=\Delta\), by expansion.
Hence \(M^3=\Delta\). A change of coordinates scaling
\(x\) by \(c\) scales \(M\) by \(c^2\).

Use the same partition transported by the isogeny on
three-torsion. The ratio \(M/M'\) is intrinsic for the
normalized isogeny, as the same scale change on invariant
differentials cancels between source and target. This gives
the desired \(R_N\): at the distinguished Tate quotient
with parameter \(Q=q^3\) the map is \(z\mapsto z^N\),
whose differential is normalized in characteristic two.
It sends \(\zeta_3,Q^{1/3}\) to
\(\zeta_3,(Q^N)^{1/3}\) because \(N=1\bmod3\).
For any fixed partition on this labeled basis,
\(M(Q)=c\,X(q)\) with \(c^3=1\), by the discriminant
expansion. On the transported partition \(M'(Q)=c\,X(q^N)\)
with the same constant, by substitution. Thus **every**
partition gives the chosen ratio there. This identity holds
on the generic isogeny locus by the Tate expansion and
transport of conjugates, as in the
[base-line construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycartier.md).
Specialization is permitted since both discriminants are
units. It retains the ramified branches by using the series
in \(t\), not just the points at \(t=0\).

At \(t=0\) the source and normalized quotient both have
three-division \(x\) set \(\mathbb F_4\), as follows also
from the coefficients below. The isogeny induces an even
permutation of these four points. In detail, the two
curves are identified by translation of \(y\) by a
constant, preserving \(x\). The determinant on
three-torsion is \(N=1\bmod3\) by the Weil pairing.
The resulting permutation lies in
\({\rm PSL}_2(\mathbb F_3)=A_4\), which on this set
consists of the maps \(x\mapsto a_G x+b_G\) with
\(a_G\ne0\). Therefore the constant of \(M/M'\) equals
\(a_G^{-2}=a_G\).

The normalized Vélu map on \(x\) at zero is
\[
                 f_G(x)=x+\sum_{Q\in G^+}(x+x_Q)^{-2}.
\]
Indeed the two addition slopes for \(Q,-Q\) differ by
\(1/(x+x_Q)\), and the other terms cancel in the pair.
Extracting the affine slope from the four values gives
\[
 a_G=\sum_{\gamma\in\mathbb F_4}\gamma^2 f_G(\gamma)
     =1+\sum_{Q\in G^+}\frac{1}{(1+x_Q^3)^2}
     =1+\left(\frac{F'_G(1)}{F_G(1)}\right)^2.               \tag{2}
\]
Here \(\sum_{\gamma}\gamma/(x+\gamma)=x/(x^4+x)\) and
\(F_G(1)\ne0\) since the kernels have no nontrivial
three-torsion. Thus the test \(a_G\ne1\) can use the
polynomial derivative alone.

## Reducing a degree-24 trace to degree 14

Let \(S=S(t)=\sum_{Q\in G^+}x_Q(t)\) on the lifts, with
\(S_i=[t^i]S\). The number of terms is odd. In the
normalized Vélu formula the sums conventionally denoted
by \(v,w\) for the changes to \(a_4,a_6\) are
\[
 v=\sum (t^2x_Q(t)+t)=t+t^2 S,\qquad
 w=\sum\big((1+t x_Q(t))^2+x_Q(t)(t^2x_Q(t)+t)\big)=1+tS .
\]
This uses the pair formula \(6x_Q^2+b_2x_Q+b_4\) in the
first sum. Consequently \(a'_4=v,\ a'_6=t^2v+w\), since
the changes are \(-5v\) and \(-b_2v-7w\). The special
quotient is \(y^2+y=x^3+1\), as used above.
Substituting into
\(\Delta'=1+t^3+t^4((a'_4)^2+t a'_4+t^2a'_6)\) yields
\[
 \frac{\Delta'_G}{\Delta}=1+V,\qquad
          V=t^6+\frac{t^8(S^2+t^2 S)}{1+t^3}.
\]
The unique branch with constant \(a_G\) is
\(a_G(1+V)^{-1/3}\). Modulo \(t^{25}\) this is
\(a_G(1+V+V^4)\), since \(-1/3=5\bmod8\) and
\(V^5\) starts at degree 30. The trace has support in
\(j^2\mathbb F_2[j^8]\), so its degree-24 coefficient
in \(t\) is precisely its degree-two coefficient in \(j\).
Also \(\sum_G a_G=0\) by its constant coefficient.
Consequently
\[
 [j^2]W_{1,N}
     =\sum_G a_G L_G,\qquad
 L_G=S_{14}+S_{11}+\sum_{i=2,5,8}(S_i+S_i^2).                \tag{3}
\]
The \(V^4\) term is one before summing with \(a_G\).
The contribution of \(V\) follows at degree 16 of
\((S^2+t^2S)/(1+t^3)\).

## Removing the jets entirely

Doubling permutes the representatives up to sign.
The duplication map on \(x\) for \(E_t\) is
\[
                x\longmapsto (x^4+t x^2)/(1+t^2x^2).
\]
Write \(S_{r,d}=[t^d]\sum x_Q(t)^r\), with
\(S_{r,0}=P_r,\ S_{1,d}=S_d\). All coefficients lie
in \(\mathbb F_4\), so \(P_{4r}=P_r\). Even \(r\)
give zero at odd degree and
\(S_{2r,2d}=S_{r,d}^2\). In general expand
\[
 S_{r,d}=\sum_{\substack{0\le i\le r,\ k\ge0\\
                          i+2k\le d,\ d-i\ {\rm even}}}
 \binom ri\binom{-r}k
 S_{2r-i+k,(d-i-2k)/2}^{\,2}.                               \tag{4}
\]
This is finite recursion for every positive \(d\).
The terms needed at \(r=1\) are
\[
 \begin{array}{c|l}
 d&S_d\\ \hline
 2&P_3^2\\
 5&P_3+P_3^2\\
 8&P_9+P_9^2\\
 11&P_3+P_3^2+P_9+P_9^2\\
 14&P_{15}+P_{15}^2+P_9+P_{21}^2.
 \end{array}
\]
For example \(S_{5,1}=P_9^2,\ S_{3,3}=P_9+P_3^2+P_3\).
For degree 14 use
\(S_{7,2}=P_3^2+P_{15}^2,\ S_{3,6}=S_{7,2}^2+P_9\),
\(S_{5,4}=P_9^2+P_{21}+P_3+P_3^2\) and
\(S_{14}=S_{3,6}^2+S_{5,4}^2+S_{7,2}^2+P_9^2\).
Hence
\[
                     L_G=P_{15}+P_{15}^2+P_9^2+P_{21}^2.   \tag{5}
\]
For a second finite implementation one may start with special
\(x_Q\) and iterate the displayed duplication four times
modulo \(t^{15}\). The map doubles precision at each step,
and the lifted set is permuted. This gives all terms of (3)
without choosing lifts.

## Taking the two orbit sums

The automorphisms of \(E_0\) on \(x\) act as all twelve
maps \(x\mapsto\alpha x+\beta\), \(\alpha\in\mathbb F_4^*\),
\(\beta\in\mathbb F_4\). Indeed one may take
\(y\mapsto y+\alpha\beta^2x+\gamma\) with
\(\gamma^2+\gamma=\beta^3\). The two signs act identically
on cyclic groups. Under the displayed affine action
\(f_{\alpha G+\beta}(\alpha x+\beta)=\alpha f_G(x)+\beta\)
by the formula for \(f_G\), so \(a_G\) is invariant.

The translations act freely on the subgroups: every
nonidentity translation lifts to an automorphism squaring to
negation, so a stable cyclic group would give a square root
of \(-1\bmod N\), excluded by \(N=7\bmod8\). In the sum of
\(P_k\) over all four translates, only positive powers of
\(\beta\) divisible by three survive. Thus
\[
 \sum_{\beta}P_{15}(G+\beta)=
   P_{12}+P_9+P_6+P_3+P_0=P_9+P_3^2+1,\qquad
 \sum_{\beta}P_9(G+\beta)=\sum_{\beta}P_{21}(G+\beta)=1 .
\]
Here \(P_0=1\) and the last two sums use the odd binomial
positions of 9 and 21. By (5) each translation orbit
therefore contributes \(a_G\operatorname{Tr}_{4/2}(P_9+P_3)\).
Rotations preserve \(P_9,P_3\) and group the translation
orbits in odd sizes, one or three. The same expression
gives the sum per full automorphism orbit.

Frobenius interchanges these orbits in pairs. Otherwise
a composite of second-power Frobenius with an automorphism
would preserve \(G\). This endomorphism has degree two
and trace \(0,\pm2\): both it and its dual are inseparable
by supersingularity, so the trace is even by the differential,
and the degree bounds its absolute value by \(2\sqrt2\).
Its quadratic polynomial would have a root modulo every
prime dividing \(N\), by restriction to the corresponding
order-prime subgroup. The discriminant is \(-8\) or
\(-4\), whereas both Jacobi symbols \((-2/N)\) and
\((-1/N)\) are \(-1\). This is impossible. Summing the
two conjugate values replaces \(a_G\) by
\(a_G+a_G^2=[a_G\ne1]\), proving (1) by (2).

## Orbit count and an exceptional-orbit control

Let \(r_N=\prod_{p\mid N}(1+(-3/p))\) with Legendre
symbols. Each order-three rotation fixes exactly \(r_N\)
cyclic groups. Indeed choose its lift of order three with
polynomial \(T^2+T+1\), acting on the two-dimensional
Tate module at each \(p\mid N\). Its determinant is one
and the polynomial has distinct roots modulo \(p>3\).
In the split case the two eigenlines lift uniquely at
every prime power. In the nonsplit case there is no line.
There are eight rotations of order three, three nontrivial
translations and the identity. Burnside and the free
Frobenius pairing give exactly
\[
                (\psi(N)+8r_N)/24
\]
orbits in (1). Exactly \(r_N/2\) have size eight, the
others size 24. Indeed a nontrivial stabilizer has order
three by translation freeness and fixes a group for both
its nonidentity elements.

At a prime \(p=7\bmod24\) this leaves one exceptional
orbit and \((p-7)/24\) ordinary orbits. At 31 let
\(\omega\) be the order-three automorphism \(x\mapsto
\omega x\) with primitive scalar \(\omega\). The endomorphism
\(5+6\omega\) has norm 31 and commutes with \(\omega\),
so its kernel belongs to the exceptional orbit. Its
differential is one and its action on the three-torsion
lines is scalar. Its normalized \(x\)-map differs from the
Vélu one by a translation because their differentials are
the same. Hence \(a_G=1\) and that orbit has weight zero.
The ordinary orbit supplies the entire bit by (1).
Thus an exceptional-only rule fails. The orbit count
prices a literal scan, not the number of weight-one
orbits or the cost of an implicit sum.

## Finite replay specification

For odd \(N\) on \(E_0\), the division polynomials start
at \(0,1,1,x^4+x,1\). Use the usual recurrences
\[
 \begin{aligned}
 \psi_{2k+1}&=\psi_{k+2}\psi_k^3+\psi_{k-1}\psi_{k+1}^3,\\
 \psi_{2k}&=\psi_k(\psi_{k+2}\psi_{k-1}^2+
                         \psi_{k-2}\psi_{k+1}^2).
 \end{aligned}
\]
Factor the part with roots of exact order \(N\) over
\(\mathbb F_2\). For a root \(x\) of each irreducible
factor use \(x_i=x+\psi_{i-1}\psi_{i+1}/\psi_i^2\)
for \(1\le i\le(N-1)/2\) as the full list for \(G^+\).
The binary weight \(w\) is invariant under Frobenius.
Sum the degree of each factor times its weight over the
integers, divide by \(\varphi(N)/2\) for distinct kernels,
then by eight for the orbit weight. The size-24 orbits
then count three times, giving exactly (1) after parity.
This avoids division by an even number inside the binary
field. Compare (3), (4), (5), the full orbit rule and
the positive primitive count. Omit the slope test and
keep only exceptional orbits as controls. A mismatch
rejects the corresponding exact identity.

This is a paper derivation without arithmetic jobs. The
remaining problem is to obtain the weighted sum over
ordinary orbits cheaply. Formula (1) changes neither
the cost of deterministic proof and independent replay
nor the need for a timed acquisition method.
