# The trace factor is constant and the active count has level 36

## Result · 2026-12-19

Use the [supersingular orbit formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfiber.md)
on \(E:y^2+y=x^3\) with \(N=7\bmod24\). For **every**
cyclic kernel \(G\) of order \(N\),
\[
        \operatorname{Tr}_{4/2}(P_9+P_3)=1.
\]
Thus the orbit weight is exactly \([a_G\ne1]\). Write
\[
   \eta(6z)^4=\sum_{n\ge1}c_n q^n,\qquad
   C_N=\sum_{d^2\mid N}\mu(d)c_{N/d^2},\qquad
   \psi(N)=N\prod_{p\mid N}(1+1/p).
\]
The **integer** count of active cyclic kernels is
\[
      B_N=\#\{G:a_G\ne1\}=\frac23\big(\psi(N)-C_N\big).       \tag{1}
\]
The prime-power bit is \(B_N/8\bmod2=C_N/4\bmod2\).
The ordinary orbits contribute to the answer even for primes,
and \(\tfrac23(p+1)+O(\sqrt p)\) kernels are active at a prime.
The proof below gives a second route to the parity via a CM
coefficient and prices the explicit orbit scan.

## From kernels to a finite congruence

Write \(\mathcal O=\operatorname{End}(E)\), with composition
as product. This is the Hurwitz order. Here are the particular
coordinates used in the proof. Choose a primitive cube root
\(\omega\in\mathbb F_4\) and use the same letter for the
automorphism \((x,y)\mapsto(\omega x,y)\). Take
\[
    i(x,y)=(x+1,y+x+\omega),\qquad j=\omega i\omega^{-1}.
\]
These elements square to negation and anticommute, by direct
composition. Conjugation by \(\omega\) cycles the three axes
\(i,j,\pm ij\). Thus \(\omega\) has real part \(-1/2\) and
its other three coordinates are each \(\pm1/2\) in the
Hamilton basis. Equivalently conjugation is a rotation by
\(120\) or \(240\) degrees around a diagonal. The order
spanned by \(1,i,j,\omega\) is the maximal Hurwitz order of
reduced discriminant two. These endomorphisms already span
the full rank four and maximality gives the assertion.
The reduced norm \(n\) equals degree and the 24 units are
the automorphisms. These are the usual norm and endomorphism
identifications for a supersingular elliptic curve.

The scalar \(d\alpha\) on the tangent line is a ring map to
\(\mathbb F_4\). On the indicated basis it takes values
\(1,1,1,\omega\), respectively. In particular
\[
        \operatorname{trd}\alpha\bmod2
          =\operatorname{Tr}_{4/2}(d\alpha).                 \tag{2}
\]
Every odd-degree isogeny is separable. Its quotient has
supersingular target, hence isomorphic to \(E\) over the
algebraic closure. Its possible identifications with \(E\)
differ by a left unit. The normalized Vélu map on \(x\) is
\[
 f_\alpha(x)=x+\sum_{k\ge1}a_k x^{-2k},\qquad
 a_k=P_{k-1}^2,\qquad a_1=(n(\alpha)-1)/2\bmod2,\quad a_3=a_2^2.
\]
This follows by expanding \(\sum_{Q\in G^+}(x+x_Q)^{-2}\)
for \(G=\ker\alpha\). The expression also holds for odd
noncyclic kernels. The normalized quotient at \(t=0\) differs
from \(E\) by a constant in \(a_6\), removed by translating
\(y\). Thus a left unit can make the actual \(x\)-map equal
to \(f_\alpha\). For an arbitrary representative the actual
map differs by an affine output with slope
\((d\alpha)^{-2}=d\alpha\).

Put \(T(\alpha)=\operatorname{Tr}_{4/2}(a_4+a_{10})\), so
\(T=\operatorname{Tr}_{4/2}(P_3+P_9)\). All \(P_k\) belong
to \(\mathbb F_4\) since fourth-power Frobenius is \([-2]\).
Left units preserve \(T\) by normalization. Right units
preserve it too. Rotations fix both powers, and under a
translation by \(b\in\mathbb F_4\) the two changes are
\(bP_8+b^8P_1+b^9P_0\) and \(bP_2+b^2P_1+b^3P_0\).
These coincide because \(P_8=P_2\).

**Finite precision.** If \(\alpha'=\alpha+[8]\gamma\), use
the formal parameter \(u=-x/y\) at infinity. Since
\([-2]\) is fourth-power Frobenius, the added point has
parameter \(O(u^{64})\). The formal group law changes the
parameter of \(\alpha\) by \(O(u^{64})\). Both parameters
have valuation one for odd norm. Substitution into the
Laurent expansion of \(x\), with pole two, changes its
value by \(O(u^{61})\) or smaller. This preserves the
affine normalization and every coefficient through
\(x^{-20}\), whose valuation is 40. In particular \(T\)
depends only on \(\alpha\bmod8\mathcal O\).

## Generators for the norm-one action

Use normalized representatives for the following calculation.
Write the outer map of \(\beta\) with coefficients \(b_k\)
and the inner one of \(\alpha\) with \(a_k\). Their
composition is again normalized. Expanding gives
\[
 T(\beta\alpha)-T(\alpha)
 =T(\beta)+\operatorname{Tr}_{4/2}
      (b_1a_4^2+b_3a_3^2+b_5a_2^2+b_7a_1).                \tag{3}
\]
In \(f_\alpha^{-2}\) the two additional coefficients at
\(x^{-8},x^{-20}\) are \(a_1^2,a_4^2+a_1^6\). The first
and last powers of \(a_1\) cancel. In
\(f_\alpha^{-6}, f_\alpha^{-10}, f_\alpha^{-14}\) the
additional coefficients at \(x^{-20}\) are
\(a_3^2,a_2^2,a_1^2\), respectively. All remaining terms
have zero corrections at the two positions.

For \(\beta=1+2i\), addition on \(E\) gives its actual map
\[
             x+\frac{x^4+x^2+\omega^2}{x^8+x^2+1}.
\]
Indeed \([2]i\) sends \((x,y)\) to
\((x^4+1,y^4+x^4+\omega+1)\). Expansion gives
\(b_1=0,\ b_3=b_5=1,\ b_4=\omega^2,\ b_7=b_{10}=\omega\).
Thus \(T(\beta)=0\) and (3) changes \(T\) by \(a_1\),
using \(a_3=a_2^2\). Conjugation by \(\omega\) gives the
same rule for \(1+2j\), by the unit invariance of \(T\)
and preservation of normalization under rotation conjugacy.

For \(\beta=1+4\gamma\), write \(\gamma(x,y)=(g,h)\)
with \(\gamma\ne0\). Since \([4]\) is sixteenth-power
Frobenius, the actual map minus \(x\) is
\[
    \frac{x^3+x^2g^{16}+y+h^{16}}{(x+g^{16})^2}.
\]
Use \(h^{16}=g^{24}+g^{12}+g^6+g^3+h\).
Through \(x^{-20}\) the expression reduces to
\(g^{-8}+x^2g^{-16}+g^{-20}\). For separable \(\gamma\)
the leading term of \(g\) is \(c x\) with \(c=d\gamma\).
The exponents in \(g^{-8}\) are multiples of eight. Hence
\[
        b_1=b_3=b_5=0,\qquad b_4=c,\quad b_7=c^2,\quad
        b_{10}=c.
\]
For inseparable \(\gamma\) the pole order of \(g\) as a
function of \(x\) is at least two, so these same entries
are all zero, in agreement with \(c=0\). The zero map
also satisfies the rule. Equation (3) therefore changes
\(T\) by \(a_1\operatorname{Tr}_{4/2}(c)\). The norm is
\(1+4\operatorname{trd}\gamma\bmod8\).

It follows that
\[
       (1+4\omega)(1+2i),\qquad (1+4\omega)(1+2j)
\]
preserve \(T\). Each factor has norm five modulo eight,
so each preserves \(a_1\) and changes \(T\) by the same
amount. Both products have norm one modulo eight.
The maps \(1+4\gamma\) of even reduced trace in \(\gamma\)
also preserve \(T\) by (2).

To check that this suffices, take any multiplier of norm one
modulo eight. First strip a unit on the **left** to make it
one modulo two. Indeed \(\mathcal O/2\mathcal O\) has
16 elements, of which 12 are units. The four nonunits
are the kernel of the differential, since even-degree maps
on \(E\) are inseparable and odd norms invert modulo two.
The 24 automorphisms reduce in pairs modulo two. Only
\(\pm1\) reduce to one, since a nonzero unit difference
divisible by two has norm at least four, forcing antipodes.
Write the remaining multiplier as \(1+2\gamma\). Its norm
condition implies \(\operatorname{trd}\gamma\) even, hence
\(\gamma\bmod2\) belongs to the span of \(1,i,j\). Modulo
four these three directions are supplied by \(-1\) and the
two displayed products, using multiplication. Removing them
leaves \(1+4\gamma'\) with even reduced trace in \(\gamma'\).
All factors after the initial left unit are normalized, so
(3) applies to them in succession on a normalized input.

Now compare any two odd norms congruent modulo eight,
normalizing the inner endomorphism by a left unit first.
Their ratio exists modulo eight and has norm one. The
factorization just proved and the finite precision argument
give equal \(T\). For norm seven use \(3+\omega\). Its
kernel is rotation-stable and the three \(x\) coordinates
are one rotation orbit. Their common cube \(v\) belongs
to \(\mathbb F_4\) and is neither zero nor one, as those
values would give three-torsion. Thus \(P_3=v,\ P_9=1\)
and \(T=1\). This proves the trace identity for every odd
norm seven modulo eight.

## An exact count by a small theta series

For \(n(\alpha)=1\bmod6\), the induced permutation on
the four three-torsion lines is even, of the form
\(x\mapsto s(\alpha)x+b\) on \(\mathbb F_4\). Hence
\[
          a_{\ker\alpha}=s(\alpha)/d\alpha.
\]
This quotient is unchanged by left units and by rational
scalars prime to six. Put \(\mathfrak P=\ker d\), the
index-four ideal \((1+i)\mathcal O\), by inclusion and
the determinant of multiplication. The slope uses only
\(\alpha\bmod3\mathcal O\) and the differential uses only
\(\alpha\bmod\mathfrak P\). On the residues \(r\bmod L\),
\(L=3\mathfrak P\), of norm one modulo six define
\[
        h(r)=1-\tfrac32[s(r)/dr\ne1].
\]
Give all other residues weight zero. This is well-defined
since the norm modulo two is determined by \(d\).
By the Chinese remainder theorem these residues range over
\(\mathbb F_4^*\times\mathrm{SL}_2(\mathbb F_3)\).
Indeed restriction to \(E[3]\) identifies
\(\mathcal O/3\mathcal O\) with \(M_2(\mathbb F_3)\),
by divisibility of maps annihilating \(E[3]\) and equal
sizes. The determinant is the norm by the Weil pairing.
For each second coordinate the three first coordinates
give \(1,-1/2,-1/2\) in some order, with sum zero.

Consider the series
\[
   H(z)=\frac1{24}\sum_{\alpha\in\mathcal O}
                         h(\alpha)q^{n(\alpha)} .
\]
Here are details giving its exact level bound and cuspidality.

* The Hurwitz norm lattice has Gram determinant four and
  level two, directly from the basis \(1,i,j,\omega\) and
  the bilinear form \(n(x+y)-n(x)-n(y)\). Multiplication
  by \(3(1+i)\) scales the norm by 18, so \(L\) has
  level 36. For each allowed pair \(\pm r\bmod L\) its
  theta series equals
  \[
       \Theta_{\mathbb Zr+L}-\Theta_{2\mathbb Zr+L}
       -\Theta_{3\mathbb Zr+L}+\Theta_L .
  \]
  Indeed \(r\) has additive order six modulo \(L\) and
  the two generators are \(r,-r\). Each integral
  overlattice has level dividing 36, by inclusion of
  duals, and square Gram determinant by its index.
  The integral theta transformation theorem therefore
  gives weight two and trivial character on \(\Gamma_0(36)\).
  The weights agree on signs.
* For fixed \(m=1,2,3,6\) the lattices \(m\mathbb Z r+L\)
  for the allowed \(r\) are locally isometric. At two
  use a power of \(\omega\) on the left to match the
  differential. At three use a determinant-one matrix
  carrying the residue to the other by left multiplication
  and lift it to \(\mathrm{SL}_2(\mathbb Z_3)\) by elementary
  matrices. This uses the split maximal order at three,
  also obtained on the Tate module by lifting the preceding
  mod-three identification. Away from six the lattices
  all coincide locally with \(\mathcal O\).
  Thus their theta series have equal constants at all
  cusps. At a rational cusp \(a/c\), splitting modulo
  \(c\) gives a common Gaussian integral times the sum
  of \(\exp(2\pi i a n(x)/c)\) over the lattice modulo
  \(c\), divided by \(c^4\), in the limit after multiplying
  by \((\operatorname{Im}z)^2\). Local isometry gives
  equality of the sums and the determinants. At infinity
  the constants are one. This is the
  [lattice argument](quadratic_line_radius_strip_singular_grid_cmspinwalk.md)
  applied separately to each \(m\).
* Since the weights sum to zero, \(H\) is cuspidal.
  Its coefficient at one is one, by the 24 units and
  their matching slope and differential. The genus
  formula gives \(\dim S_2(\Gamma_0(36))=1\), using
  index 72, twelve cusps and no elliptic points.
  The eta product \(\eta(6z)^4\) lies in this space by
  the eta quotient criterion. Both congruence sums are
  24, the character is trivial and all cusp orders
  are positive. Its leading coefficient is one.

Consequently \(H=\eta(6z)^4\). An odd kernel is cyclic
exactly when the endomorphism is primitive, meaning
indivisible by every rational prime. Indeed failure of
cyclicity is equivalent to containing some full \(E[p]\).
Dividing a common rational factor out preserves \(h\) at
norms prime to six. Möbius inversion thus gives
\(C_N=\psi(N)-3B_N/2\), because each cyclic kernel has
24 representatives. This proves (1). On the signed class
the orbit sizes are eight and 24, both eight times an odd
integer. Hence \(B_N/8\) counts active orbits modulo two
and \(8\mid\psi(N)\), giving the stated \(C_N/4\) parity.

## What summation has bought

The coefficient at a split prime \(p>3\) is \(c_p=2x\)
where \(p=x^2+3y^2,\ x=1\bmod3\). For a direct check,
Euler's pentagonal identity and Jacobi's triple product
give terms of weight \((-1)^{r+s}(2s+1)\) at
\[
       4p=(6r-1)^2+3(2s+1)^2,\qquad r\in\mathbb Z,\ s\ge0.
\]
The Eisenstein integers are Euclidean. A generator of
each prime above \(p=1\bmod3\) can be rotated to be one
modulo two, since the units map onto \(\mathbb F_4^*\).
This gives \(x\pm y\sqrt{-3}\) with \(x,y\) of opposite
parity, choosing the overall sign by \(x=1\bmod3\).
The other unit rotations and conjugation give exactly
the two admissible pairs
\((-x+3y,x+y),(-x-3y,x-y)\), allowing the second
coordinate to be signed. Its sign reversal replaces
\(s\) by \(-s-1\), preserving the weight. The signed
exponents \(r+s=(x-1)/3\pm y\) are even, giving
\(2x\). At inert primes the coefficient vanishes by
the support modulo six.

In particular for a prime \(p=7\bmod24\),
\[
      \left|B_p-\frac23(p+1)\right|\le\frac43\sqrt p.
\]
At most eight active kernels are exceptional. The number
of active ordinary orbits is at least
\((2(p+1-2\sqrt p)/3-8)/24\). This rules out a sparse
explicit sum even after removing every zero weight.
It leaves implicit summation open.

One can recover the whole parity rule directly here.
The one-dimensional form is a normalized Hecke eigenform,
so \(C_N\) is multiplicative and
\(c_{p^k}=c_pc_{p^{k-1}}-p c_{p^{k-2}}\) away from six.
All \(C_{p^k}\) for \(k>0\) are even by the recurrence.
For odd \(k\) with \(p=3\bmod4\) they are divisible by
four, since \(c_p\) vanishes or \(x\) is even. Every
\(N=7\bmod24\) has such a prime to an odd power, so a
second distinct prime gives \(8\mid C_N\). For
\(N=p^k=7\bmod24\), \(k\) is odd and \(p=7\bmod24\).
Then \(x=2\bmod4\), hence \(c_p=4\bmod8\).
The recurrence gives \(c_{p^{2j}}=1\bmod8\) and
\(C_{p^{2j+1}}=4\bmod8\) for all \(j\ge0\).
This independently recovers the prime-power parity at
the level of the integer counts.

This derivation uses no arithmetic jobs. Evaluating the
primitive coefficient on an unknown input remains the
acquisition problem. Factoring the input to use the
prime-power recurrence would already determine the bit.
There is no measured search gain or change to proof and
independent replay costs.
